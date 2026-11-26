"""
extract.py -- block 3c: open every model layer by layer (DECISIONS 16).

    python extract.py --data xai_corpus_v1.tsv --runs runs --out results
    python extract.py ... --models natural_s1 --ckpts 0 best      # a subset (quick check)

For every model (arm x seed), checkpoint and input DNA:
 1. every validation gene (all 15 species) is read whole, in 512-nt windows overlapping by half; each nucleotide
    keeps its state from the window where it is farthest from an edge (most context on both sides);
 2. per-gene means of the residual stream at layers 0 (embedding) to 8, over all letters; for checkpoints 0 and
    best also one mean per codon position (secondary variant);
 3. the states of a fixed sample of letters (same letters for every model, checkpoint and input) feed linear probes
    (codon position, amino acid), 5-fold cross-validation by family; only the scores are kept;
 4. masked-letter accuracy per codon position on the fixed validation windows of that input (how unfamiliar the
    input is to the model: needed for case 3).

Inputs (DECISIONS 16, "which DNA each model reads"):
    own input (natural for natural models, harmonised for harmonised models) at every checkpoint: cases 1 and 2;
    the other input at the best checkpoint only: cases 3 and 4;
    a second harmonised draw at the best checkpoint, means only: check that the draw does not matter.

Writes into --out:
    genes.csv                         validation genes, in the row order of the mean arrays
    letters.csv                       the sampled letters and their labels
    means/<model>__<ckpt>__<input>.npz   mean (G, L, 256) float16; codon_mean (G, L, 3, 256) for ckpt 0 and best;
                                      counts (G, 3) = letters per codon position
    probes.csv                        model, ckpt, input, layer, task, fold, test_set, acc, n_test, lam
    mlm.csv                           masked-letter loss and accuracy (overall and per codon position)
    done.txt                          finished conditions (a rerun skips them)
"""
from __future__ import annotations

import argparse
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from torch.utils.data import DataLoader

from data import CODE, Corpus, FixedWindows, harmonise_window
from model import PAD, ModelConfig, NucleotideTransformer
from train import evaluate

WINDOW, STRIDE = 512, 256
DRAW_SEEDS = {"harmonised": 20261126, "harmonised2": 20261127}       # fixed draws of the recoded validation genes
SAMPLE_SEED, FOLD_SEED, N_FOLDS = 20261126, 20261128, 5
LAMBDAS = [1e-5, 1e-4, 1e-3, 1e-2]                                   # L2 grid, chosen inside the training folds
CLADE = {**dict.fromkeys(["human", "mouse", "chicken", "zebrafish", "ciona", "drosophila", "honeybee",
                          "nematostella"], "animal"),
         **dict.fromkeys(["arabidopsis", "tomato", "soybean", "maize", "moss"], "plant"),
         **dict.fromkeys(["yeast", "pombe"], "fungus")}                # DECISIONS 6.1
AMINO = sorted(set(CODE.values()))                                    # 20 amino acids + stop ('*')
CKPT_NAMES = ["ckpt_step0", "ckpt_step250", "ckpt_step500", "ckpt_step1000", "ckpt_step2000", "ckpt_step4000",
              "ckpt_step8000", "ckpt_step16000", "best"]
CODON_MEAN_CKPTS = {"ckpt_step0", "best"}


# ---------------------------------------------------------------- windows and ownership of each nucleotide
def window_starts(length: int) -> list[int]:
    if length <= WINDOW:
        return [0]
    starts = list(range(0, length - WINDOW + 1, STRIDE))
    if starts[-1] + WINDOW < length:
        starts.append(length - WINDOW)
    return starts


def owners(length: int, starts: list[int]) -> np.ndarray:
    """For each position, the index of the window where it is farthest from an edge (ties: the earlier window)."""
    pos = np.arange(length)
    margin = np.full((len(starts), length), -1, dtype=np.int64)
    for w, s in enumerate(starts):
        n = min(WINDOW, length - s)
        inside = (pos >= s) & (pos < s + n)
        margin[w, inside] = np.minimum(pos - s, s + n - 1 - pos)[inside]
    return margin.argmax(0)


# ---------------------------------------------------------------- the validation set, labels and folds
def build_tables(corpus: Corpus, letters_per_species: int):
    t = corpus.table
    rows = np.flatnonzero((t["split"] == "validation").to_numpy())
    genes = t.loc[rows, ["HOG", "key", "id", "role"]].reset_index(drop=True)
    genes.insert(0, "row", rows)
    genes["length"] = [len(corpus.seqs[r]) for r in rows]
    genes["clade"] = genes["key"].map(CLADE)
    hogs = sorted(genes["HOG"].unique())
    order = np.random.default_rng(FOLD_SEED).permutation(len(hogs))
    fold_of = {hogs[i]: int(k % N_FOLDS) for k, i in enumerate(order)}
    genes["fold"] = genes["HOG"].map(fold_of)

    rng = np.random.default_rng(SAMPLE_SEED)
    parts = []
    for key in sorted(genes["key"].unique()):
        g_idx = np.flatnonzero((genes["key"] == key).to_numpy())
        lengths = genes.loc[g_idx, "length"].to_numpy()
        flat = rng.choice(lengths.sum(), size=min(letters_per_species, lengths.sum()), replace=False)
        flat.sort()
        gi = np.searchsorted(np.cumsum(lengths), flat, side="right")
        pos = flat - np.concatenate([[0], np.cumsum(lengths)[:-1]])[gi]
        parts.append(pd.DataFrame({"gene": g_idx[gi], "pos": pos}))
    letters = pd.concat(parts, ignore_index=True)
    seqs = [corpus.seqs[r] for r in genes["row"]]
    letters["letter"] = ["ACGT"[seqs[g][p]] for g, p in zip(letters["gene"], letters["pos"])]
    letters["codon_pos"] = letters["pos"] % 3 + 1          # CDS start at the first codon: position 0 is codon pos 1
    letters["aa"] = [CODE["".join("ACGT"[b] for b in seqs[g][p - p % 3:p - p % 3 + 3])]
                     for g, p in zip(letters["gene"], letters["pos"])]
    for col in ["key", "HOG", "role", "clade", "fold"]:
        letters[col] = genes.loc[letters["gene"], col].to_numpy()
    return genes, letters


def input_genes(corpus: Corpus, genes: pd.DataFrame, kind: str) -> list[np.ndarray]:
    seqs = [corpus.seqs[r] for r in genes["row"]]
    if kind == "natural":
        return seqs
    return [harmonise_window(s, 0, len(s), np.random.default_rng([DRAW_SEEDS[kind], int(r)]))
            for s, r in zip(seqs, genes["row"])]


# ---------------------------------------------------------------- one pass of a model over all validation genes
class Plan:
    """All windows of all genes, with, for each window, the positions it owns and the sampled letters among them."""

    def __init__(self, genes: pd.DataFrame, letters: pd.DataFrame):
        sample_id = [np.full(L, -1, dtype=np.int64) for L in genes["length"]]
        for i, (g, p) in enumerate(zip(letters["gene"], letters["pos"])):
            sample_id[g][p] = i
        self.windows = []                                      # (gene, start, owned window positions, sample ids)
        for g, L in enumerate(genes["length"]):
            starts = window_starts(int(L))
            own = owners(int(L), starts)
            for w, s in enumerate(starts):
                gpos = np.flatnonzero(own == w)
                self.windows.append((g, s, gpos - s, sample_id[g][gpos]))
        self.n_genes, self.n_letters = len(genes), len(letters)


@torch.no_grad()
def run_model(model, plan: Plan, seqs: list[np.ndarray], device, batch: int, keep_letters: bool):
    n_layers, d = model.cfg.n_layers + 1, model.cfg.d_model
    sums = torch.zeros(n_layers, plan.n_genes * 3, d, device=device)
    counts = torch.zeros(plan.n_genes * 3, device=device)
    states = torch.zeros(plan.n_letters, n_layers, d, device=device) if keep_letters else None
    for i in range(0, len(plan.windows), batch):
        chunk = plan.windows[i:i + batch]
        x = torch.full((len(chunk), WINDOW), PAD, dtype=torch.long)
        for b, (g, s, _, _) in enumerate(chunk):
            w = seqs[g][s:s + WINDOW]
            x[b, :len(w)] = torch.from_numpy(w.astype(np.int64))
        _, hidden = model(x.to(device), return_hidden=True)
        h = torch.stack(hidden)                                # (layers, B, T, d)
        bi = np.concatenate([np.full(len(t), b) for b, (_, _, t, _) in enumerate(chunk)])
        ti = np.concatenate([t for _, _, t, _ in chunk])
        key = np.concatenate([3 * g + (s + t) % 3 for g, s, t, _ in chunk])
        sid = np.concatenate([sd for _, _, _, sd in chunk])
        vals = h[:, torch.from_numpy(bi).to(device), torch.from_numpy(ti).to(device)]     # (layers, N, d)
        key_t = torch.from_numpy(key).to(device)
        sums.index_add_(1, key_t, vals)
        counts.index_add_(0, key_t, torch.ones(len(key), device=device))
        if keep_letters:
            m = sid >= 0
            states[torch.from_numpy(sid[m]).to(device)] = vals[:, torch.from_numpy(m).to(device)].transpose(0, 1)
    sums = sums.view(n_layers, plan.n_genes, 3, d).permute(1, 0, 2, 3)                   # (G, layers, 3, d)
    counts = counts.view(plan.n_genes, 3)
    mean = sums.sum(2) / counts.sum(1)[:, None, None]
    codon_mean = sums / counts.clamp(min=1)[:, None, :, None]
    return mean, codon_mean, counts, states


# ---------------------------------------------------------------- linear probes
def fit_logreg(x: torch.Tensor, y: torch.Tensor, n_cls: int, lam: float, iters: int = 100):
    w = torch.zeros(x.shape[1], n_cls, device=x.device, requires_grad=True)
    b = torch.zeros(n_cls, device=x.device, requires_grad=True)
    opt = torch.optim.LBFGS([w, b], lr=1.0, max_iter=iters, history_size=20, line_search_fn="strong_wolfe",
                            tolerance_grad=1e-6, tolerance_change=1e-9)

    def closure():
        opt.zero_grad()
        loss = F.cross_entropy(x @ w + b, y) + lam * (w * w).sum()
        loss.backward()
        return loss

    opt.step(closure)
    return w.detach(), b.detach()


def accuracy(x, y, wb) -> float:
    return float(((x @ wb[0] + wb[1]).argmax(1) == y).float().mean()) if len(y) else float("nan")


def standardise(x_train, *others):
    mu, sd = x_train.mean(0), x_train.std(0).clamp(min=1e-6)
    return [(a - mu) / sd for a in (x_train, *others)]


def probe_layer(x: torch.Tensor, y: torch.Tensor, n_cls: int, fold: np.ndarray, train_role: np.ndarray):
    """5-fold CV by family; the penalty is chosen on an inner split of the training folds. Yields result rows."""
    for k in range(N_FOLDS):
        tr = (fold != k) & train_role
        inner_val_fold = min(f for f in range(N_FOLDS) if f != k)
        itr, iva = tr & (fold != inner_val_fold), tr & (fold == inner_val_fold)
        a_tr, a_va = standardise(x[torch.from_numpy(itr)], x[torch.from_numpy(iva)])
        scores = [accuracy(a_va, y[torch.from_numpy(iva)],
                           fit_logreg(a_tr, y[torch.from_numpy(itr)], n_cls, lam)) for lam in LAMBDAS]
        lam = LAMBDAS[int(np.argmax(scores))]
        test_sets = {"train_species": (fold == k) & train_role, "heldout_species": (fold == k) & ~train_role}
        a_tr, *a_te = standardise(x[torch.from_numpy(tr)], *[x[torch.from_numpy(m)] for m in test_sets.values()])
        wb = fit_logreg(a_tr, y[torch.from_numpy(tr)], n_cls, lam)
        for (name, m), a in zip(test_sets.items(), a_te):
            yield dict(fold=k, test_set=name, acc=accuracy(a, y[torch.from_numpy(m)], wb), n_test=int(m.sum()),
                       lam=lam)


def run_probes(states: torch.Tensor, letters: pd.DataFrame, device):
    fold = letters["fold"].to_numpy()
    train_role = (letters["role"] == "train").to_numpy()
    tasks = {"codon_pos": (letters["codon_pos"].to_numpy() - 1, 3),
             "amino_acid": (letters["aa"].map({a: i for i, a in enumerate(AMINO)}).to_numpy(), len(AMINO))}
    for layer in range(states.shape[1]):
        x = states[:, layer].float()
        for task, (labels, n_cls) in tasks.items():
            y = torch.from_numpy(np.array(labels, dtype=np.int64)).to(device)
            for r in probe_layer(x, y, n_cls, fold, train_role):
                yield dict(layer=layer, task=task, **r)


# ---------------------------------------------------------------- conditions and main loop
def conditions(runs: Path, models: list[str] | None, ckpts: list[str] | None):
    found = sorted(p for p in runs.rglob("*") if p.is_dir() and re.fullmatch(r"(natural|harmonised)_s\d+", p.name))
    for d in found:                                     # searched recursively: Kaggle may add folder levels
        if models and d.name not in models:
            continue
        own = d.name.split("_")[0]
        other = "harmonised" if own == "natural" else "natural"
        for c in CKPT_NAMES:
            if ckpts and c not in ckpts:
                continue
            if not (d / f"{c}.pt").exists():
                print(f"missing {d.name}/{c}.pt, skipped")
                continue
            yield d, c, own, True
            if c == "best":
                yield d, c, other, True                     # cases 3 and 4
                yield d, c, "harmonised2", False            # second draw: means only


def load_model(path: Path, device):
    ck = torch.load(path, map_location=device, weights_only=False)
    model = NucleotideTransformer(ModelConfig(**ck["config"])).to(device)
    model.load_state_dict(ck["model"])
    return model.eval()


def append_csv(path: Path, rows: list[dict]):
    pd.DataFrame(rows).to_csv(path, mode="a", header=not path.exists(), index=False)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--data", required=True)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--models", nargs="*")
    ap.add_argument("--ckpts", nargs="*", help="e.g. 0 250 best")
    ap.add_argument("--letters-per-species", type=int, default=13334)
    ap.add_argument("--batch", type=int, default=64)
    args = ap.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    out = Path(args.out)
    (out / "means").mkdir(parents=True, exist_ok=True)
    corpus = Corpus.load(args.data)
    genes, letters = build_tables(corpus, args.letters_per_species)
    genes.to_csv(out / "genes.csv", index=False)
    letters.to_csv(out / "letters.csv", index=False)
    plan = Plan(genes, letters)
    print(f"{len(genes)} validation genes, {len(plan.windows)} windows, {len(letters)} sampled letters, on {device}")

    inputs = {k: input_genes(corpus, genes, k) for k in ["natural", "harmonised", "harmonised2"]}
    eval_loaders = {}
    for k in ["natural", "harmonised"]:
        for role in ["train", "heldout"]:
            ds = FixedWindows(corpus, corpus.rows(role, "validation"), k == "harmonised", seed=12345)
            eval_loaders[k, role] = DataLoader(ds, batch_size=args.batch, shuffle=False)

    done_path = out / "done.txt"
    done = set(done_path.read_text().split()) if done_path.exists() else set()
    ckpts = [c if c == "best" else f"ckpt_step{c}" for c in args.ckpts] if args.ckpts else None
    for run_dir, ckpt, kind, with_probes in conditions(Path(args.runs), args.models, ckpts):
        tag = f"{run_dir.name}__{ckpt}__{kind}"
        if tag in done:
            continue
        t0 = time.time()
        model = load_model(run_dir / f"{ckpt}.pt", device)
        mean, codon_mean, counts, states = run_model(model, plan, inputs[kind], device, args.batch, with_probes)
        arrays = dict(mean=mean.cpu().numpy().astype(np.float16), counts=counts.cpu().numpy().astype(np.int32))
        if ckpt in CODON_MEAN_CKPTS:
            arrays["codon_mean"] = codon_mean.cpu().numpy().astype(np.float16)
        np.savez_compressed(out / "means" / f"{tag}.npz", **arrays)
        base = dict(model=run_dir.name, ckpt=ckpt, input=kind)
        if with_probes:
            append_csv(out / "probes.csv", [dict(base, **r) for r in run_probes(states, letters, device)])
            # evaluate() leaves the model in training mode; the model is not used after this line
            mlm = [dict(base, species=role, **evaluate(model, eval_loaders[kind, role], device))
                   for role in ["train", "heldout"]]
            append_csv(out / "mlm.csv", mlm)
        del states
        with open(done_path, "a") as f:
            f.write(tag + "\n")
        print(f"{tag}: {time.time() - t0:.0f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
