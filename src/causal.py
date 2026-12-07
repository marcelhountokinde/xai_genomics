"""
causal.py -- stage B: erase the reading frame (or the amino acid) from one layer and measure whether the model
predicts masked letters worse (DECISIONS 19).

    python causal.py --data xai_corpus_v1.tsv --runs runs --out causal
    python causal.py ... --models natural_s1                    # a quick trial on one model

Default: layer 5 only, the dose-response design of the post hoc amendment of DECISIONS 19.
For every model (best checkpoint):
 1. one pass over the validation genes gives the states of the sampled letters of the 11 training species at every
    layer (folds 0-2 of the validation families: the "find" set);
 2. at each layer, iterative nullspace projection finds the subspace where the codon position (then, separately, the
    amino acid) is linearly readable, one probe for visible and one for masked letters per round: probes trained
    on folds 0-1, stop rule tested on fold 2;
 3. masked-letter accuracy on the fixed validation windows of folds 3-4 (the "measure" set): intact, then after
    erasing the first 8, 16, 32, 64, 96, 128 (and all) directions found, each against 20 draws of as many random
    directions perpendicular to the erased subspace;
 4. at the main layer, the probes are trained again at the later layers of the erased model (is it rebuilt?).

Writes into --out: inlp.csv, mlm.csv, rebuild.csv, done.txt.
"""
from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from torch.utils.data import DataLoader

from data import Corpus, FixedWindows
from extract import (AMINO, Plan, build_tables, conditions, fit_logreg, input_genes, load_model, run_model,
                     standardise)
from model import MASK, PAD
from train import evaluate

FIND_FOLDS, PROBE_TEST_FOLD, MEASURE_FOLDS = (0, 1, 2), 2, (3, 4)
LAM = 1e-4
MAX_ROUNDS, MAX_DIMS, TOL = 64, 128, 0.01
DOSES = [8, 16, 32, 64, 96, 128]
EVAL_SEED = 12345                                     # the same windows and masks as the validation set of training


# ---------------------------------------------------------------- erasing a subspace
class Erased(nn.Module):
    """The model with the states after block `layer` (0 = embedding) set to their mean value inside span(q)."""

    def __init__(self, model, layer: int, q: torch.Tensor | None, mu: torch.Tensor | None):
        super().__init__()
        self.inner, self.layer, self.cfg = model, layer, model.cfg
        self.register_buffer("q", q if q is not None else torch.zeros(model.cfg.d_model, 0))
        self.register_buffer("mu", mu if mu is not None else torch.zeros(model.cfg.d_model))

    def erase(self, h):
        if self.q.shape[1] == 0:
            return h
        hf = h.float()
        return (hf - ((hf - self.mu) @ self.q) @ self.q.T).to(h.dtype)

    def forward(self, input_ids, return_hidden: bool = False):
        m = self.inner
        t = input_ids.shape[1]
        mask = (input_ids != PAD)[:, None, None, :]
        cos, sin = m.cos[:t], m.sin[:t]
        h = m.embed(input_ids)
        if self.layer == 0:
            h = self.erase(h)
        hidden = [h]
        for i, blk in enumerate(m.blocks, 1):
            h = blk(h, cos, sin, mask)
            if i == self.layer:
                h = self.erase(h)
            hidden.append(h)
        logits = m.head(m.ln_f(h))
        return (logits, hidden) if return_hidden else logits


def orthonormal(d: torch.Tensor) -> torch.Tensor:
    if d.shape[1] == 0:
        return d
    u, s, _ = torch.linalg.svd(d, full_matrices=False)
    return u[:, s > 1e-6 * s.max()]


def ordered_basis(d: torch.Tensor) -> torch.Tensor:
    """Gram-Schmidt in the order the directions were found, dropping dependent ones: the first k columns span the
    first erased dimensions, so a dose of k means k dimensions."""
    cols = []
    for j in range(d.shape[1]):
        v = d[:, j].clone()
        for c in cols:
            v -= (c @ v) * c
        for c in cols:                                # second pass for numerical stability
            v -= (c @ v) * c
        n = v.norm()
        if n > 1e-6 * d[:, j].norm().clamp(min=1e-12):
            cols.append(v / n)
    return torch.stack(cols, 1) if cols else d[:, :0]


def erase_states(x, q, mu):
    return x - ((x - mu) @ q) @ q.T


def probe_fit(x_tr, y_tr, x_te, y_te, n_cls):
    """Probe on standardised states: test accuracy, and its directions mapped back to the raw space, centred over
    classes (the directions a linear reader uses)."""
    mu, sd = x_tr.mean(0), x_tr.std(0).clamp(min=1e-6)
    w, b = fit_logreg((x_tr - mu) / sd, y_tr, n_cls, LAM)
    acc = float(((((x_te - mu) / sd) @ w + b).argmax(1) == y_te).float().mean())
    w = w / sd[:, None]
    return acc, w - w.mean(1, keepdim=True)


def probe_acc(x_tr, y_tr, x_te, y_te, n_cls) -> float:
    a, b = standardise(x_tr, x_te)
    wb = fit_logreg(a, y_tr, n_cls, LAM)
    return float(((b @ wb[0] + wb[1]).argmax(1) == y_te).float().mean())


def letter_floor(letters_tr: pd.DataFrame, letters_te: pd.DataFrame, col: str) -> float:
    rule = letters_tr.groupby("letter")[col].agg(lambda v: v.value_counts().idxmax())
    return float((letters_te["letter"].map(rule) == letters_te[col]).mean())


def inlp(x, y, tr, te, n_cls, versions):
    """Iterative nullspace projection. Each round trains one probe per version (letter visible / letter masked)
    on the erased states and adds the directions of both. Stops when every version's probe is within TOL of its
    floor on the probe-test rows, or at the limits. Returns the directions in the order found, the orthonormal
    erased basis, the mean, the per-round log and completeness."""
    mu = x.mean(0)
    dirs = torch.zeros(x.shape[1], 0, device=x.device)
    q = dirs
    log = []
    complete = False
    for r in range(MAX_ROUNDS + 1):
        xe = erase_states(x, q, mu) if q.shape[1] else x
        row = dict(round=r, dims=int(q.shape[1]))
        ok, new = True, []
        for name, (vmask, floor) in versions.items():
            a = torch.from_numpy(tr & vmask).to(x.device)
            b = torch.from_numpy(te & vmask).to(x.device)
            acc, w = probe_fit(xe[a], y[a], xe[b], y[b], n_cls)
            row.update({f"probe_acc_{name}": acc, f"floor_{name}": floor})
            ok &= acc <= floor + TOL
            new.append(w)
        log.append(row)
        if ok:
            complete = True
            break
        if r == MAX_ROUNDS or q.shape[1] + len(versions) * (n_cls - 1) > MAX_DIMS:
            break
        dirs = torch.cat([dirs, *new], 1)
        q = orthonormal(dirs)
    return dirs, q, mu, log, complete


def random_basis(avoid: torch.Tensor, k: int, rng: torch.Generator) -> torch.Tensor:
    """k random orthonormal directions, perpendicular to `avoid` when there is room for it."""
    d = avoid.shape[0]
    g = torch.randn(d, k, generator=rng).to(avoid.device)
    if avoid.shape[1] + k <= d:
        g = g - avoid @ (avoid.T @ g)
    return orthonormal(g)[:, :k]


# ---------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--data", required=True)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--models", nargs="*")
    ap.add_argument("--layers", nargs="*", type=int, default=[5])
    ap.add_argument("--main-layer", type=int, default=5)
    ap.add_argument("--n-random-main", type=int, default=20)
    ap.add_argument("--n-random-other", type=int, default=5)      # layers other than the main one
    ap.add_argument("--letters-per-species", type=int, default=13334)
    ap.add_argument("--batch", type=int, default=64)
    ap.add_argument("--targets", nargs="*", default=["codon_pos", "amino_acid"])
    ap.add_argument("--random-perp", choices=["all", "first", "none"], default="all",
                    help="random control perpendicular to the whole erased subspace or only to the dose's dimensions")
    ap.add_argument("--no-rebuild", action="store_true")
    args = ap.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    corpus = Corpus.load(args.data)
    genes, letters = build_tables(corpus, args.letters_per_species)     # same sample as extract.py
    find = letters[(letters.role == "train") & letters.fold.isin(FIND_FOLDS)].reset_index(drop=True)
    plan = Plan(genes, find)
    tr = (find.fold != PROBE_TEST_FOLD).to_numpy()
    te = (find.fold == PROBE_TEST_FOLD).to_numpy()
    labels = {"codon_pos": (find.codon_pos.to_numpy() - 1, 3, "codon_pos"),
              "amino_acid": (find.aa.map({a: i for i, a in enumerate(AMINO)}).to_numpy(), len(AMINO), "aa")}
    floors = {t: letter_floor(find[tr], find[te], col) for t, (_, _, col) in labels.items()}
    floors_masked = {t: float((find[te][col] == find[tr][col].value_counts().idxmax()).mean())
                     for t, (_, _, col) in labels.items()}          # letter hidden: the most frequent answer
    seqs = {k: input_genes(corpus, genes, k) for k in ["natural", "harmonised"]}
    masked = {}
    for k, v in seqs.items():                                       # the same genes, sampled find letters masked
        mv = [a.copy() for a in v]
        for g, pos in zip(find.gene, find.pos):
            mv[g][pos] = MASK
        masked[k] = mv
    # rows of the stacked states: visible copy, then masked copy
    tr2, te2 = np.concatenate([tr, tr]), np.concatenate([te, te])
    vis = np.r_[np.ones(len(find), bool), np.zeros(len(find), bool)]
    measure = genes[genes.fold.isin(MEASURE_FOLDS)]
    loaders = {}
    for kind in ["natural", "harmonised"]:
        for role in ["train", "heldout"]:
            rows = np.array(sorted(measure.loc[measure.role == role, "row"]))
            ds = FixedWindows(corpus, rows, kind == "harmonised", seed=EVAL_SEED)
            loaders[kind, role] = DataLoader(ds, batch_size=args.batch, shuffle=False)
    print(f"find set: {len(find)} letters ({tr.sum()} probe-train, {te.sum()} probe-test); measure set: "
          f"{len(measure)} genes; floors visible {floors}, masked {floors_masked}; on {device}", flush=True)

    done_path = out / "done.txt"
    done = set(done_path.read_text().split()) if done_path.exists() else set()
    for run_dir, ckpt, kind, _ in conditions(Path(args.runs), args.models, ["best"]):
        if kind != run_dir.name.split("_")[0]:
            continue                                   # each model reads its own kind of DNA
        name = run_dir.name
        if name in done:
            continue
        t0 = time.time()
        model = load_model(run_dir / "best.pt", device)
        _, _, _, st_u = run_model(model, plan, seqs[kind], device, args.batch, True)
        _, _, _, st_m = run_model(model, plan, masked[kind], device, args.batch, True)
        states = torch.cat([st_u, st_m])                 # rows: find letters visible, then the same letters masked
        del st_u, st_m
        base = dict(model=name, arm=kind, seed=int(name.split("_s")[1]))

        def measure_mlm(net, **tags):
            rows = []
            for role in ["train", "heldout"]:
                r = evaluate(net, loaders[kind, role], device)
                net.eval()
                rows.append(dict(base, species=role, **tags, **r))
            return rows

        inlp_rows, mlm_rows, rebuild_rows = [], [], []
        mlm_rows += measure_mlm(model, layer=-1, target="none", condition="intact", dose=0, draw=-1, dims=0,
                                complete=True)
        for layer in args.layers:
            x = states[:, layer].float()
            subspaces = {}
            for target in args.targets:
                y_np, n_cls, _ = labels[target]
                y = torch.from_numpy(np.array(np.r_[y_np, y_np], dtype=np.int64)).to(device)
                versions = {"visible": (vis, floors[target]), "masked": (~vis, floors_masked[target])}
                dirs, q, mu, log, complete = inlp(x, y, tr2, te2, n_cls, versions)
                subspaces[target] = (q, mu)
                inlp_rows += [dict(base, layer=layer, target=target, complete=complete, **r) for r in log]
                gen = torch.Generator().manual_seed(1000 * layer + (0 if target == "codon_pos" else 1))
                n_rand = args.n_random_main if layer == args.main_layer else args.n_random_other
                qo = ordered_basis(dirs)                   # erased dimensions in the order found
                doses = sorted({k for k in DOSES if k <= qo.shape[1]} | {int(qo.shape[1])})
                for dose in doses:
                    if dose == 0:
                        continue
                    qk = qo[:, :dose]
                    k = dose
                    mlm_rows += measure_mlm(Erased(model, layer, qk, mu), layer=layer, target=target,
                                            condition="targeted", dose=dose, draw=-1, dims=k, complete=complete)
                    for d in range(n_rand):
                        # "all": perpendicular to the whole erased subspace (first run); "first": only to the
                        # dimensions erased at this dose (post hoc amendment 2 of DECISIONS 19)
                        # "none": uniformly random directions (post hoc amendment 2, corrected before running)
                        avoid = {"all": q, "first": qk, "none": q[:, :0]}[args.random_perp]
                        qr = random_basis(avoid, k, gen)
                        mlm_rows += measure_mlm(Erased(model, layer, qr, mu), layer=layer, target=target,
                                                condition="random", dose=dose, draw=d, dims=int(qr.shape[1]),
                                                complete=complete)
            # cross checks at this layer: each target's probe after erasing the other, on both versions
            def probe_rows(xs, erased, probe_layer):
                rows = []
                for target, (y_np, n_cls, _) in labels.items():
                    y = torch.from_numpy(np.array(np.r_[y_np, y_np], dtype=np.int64)).to(device)
                    for vname, vm in [("visible", vis), ("masked", ~vis)]:
                        a = torch.from_numpy(tr2 & vm).to(device)
                        b = torch.from_numpy(te2 & vm).to(device)
                        rows.append(dict(base, erased_layer=layer, erased=erased, probe_layer=probe_layer,
                                         version=vname, target=target,
                                         acc=probe_acc(xs[a], y[a], xs[b], y[b], n_cls)))
                return rows

            for erased, (q, mu) in subspaces.items():
                rebuild_rows += probe_rows(erase_states(x, q, mu), erased, layer)
            if layer == args.main_layer and not args.no_rebuild:   # is the erased information rebuilt later?
                for erased, (q, mu) in subspaces.items():
                    net = Erased(model, layer, q, mu)
                    _, _, _, su = run_model(net, plan, seqs[kind], device, args.batch, True)
                    _, _, _, sm = run_model(net, plan, masked[kind], device, args.batch, True)
                    st = torch.cat([su, sm])
                    del su, sm
                    for pl in range(layer + 1, st.shape[1]):
                        rebuild_rows += probe_rows(st[:, pl].float(), erased, pl)
                    del st
            print(f"  {name} layer {layer}: dims " + ", ".join(f"{t} {q.shape[1]}" for t, (q, _) in subspaces.items())
                  + f" ({time.time() - t0:.0f}s)", flush=True)
        for fname, rows in [("inlp.csv", inlp_rows), ("mlm.csv", mlm_rows), ("rebuild.csv", rebuild_rows)]:
            pd.DataFrame(rows).to_csv(out / fname, mode="a", header=not (out / fname).exists(), index=False)
        with open(done_path, "a") as f:
            f.write(name + "\n")
        print(f"{name}: {time.time() - t0:.0f}s", flush=True)
        del states
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
