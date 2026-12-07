"""
chimeras.py -- block 5: animal-plant chimeras of cytochrome c, read layer by layer (DECISIONS 20). Runs on a CPU.

    python src/chimeras.py                     # defaults: results/ and runs/ of the project

Builds the chimeras (both orientations, plant share 0 to 1 by 0.1), feeds them to every model at the best and the
untrained checkpoint (each model reads its own kind of DNA), and measures, per layer: the position on the route
between the two parents, the detour, the nearest real gene (empty zone) and the lineage probe's answer.

Writes into results/chimeras/: sequences.csv, points.csv, shapes.csv, summary.txt.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from Bio import Align
from Bio.Align import substitution_matrices

sys.path.insert(0, str(Path(__file__).resolve().parent))
from data import CODE, encode, harmonise_window                        # noqa: E402
from extract import LAMBDAS, N_FOLDS, load_model, standardise           # noqa: E402
from model import PAD                                                   # noqa: E402
from posthoc import balanced_acc, fit_balanced                          # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PAIRS = [("human", "arabidopsis", "animal_x_plant"), ("drosophila", "maize", "animal_x_plant"),
         ("zebrafish", "soybean", "animal_x_plant"), ("ciona", "nematostella", "control_main"),
         ("human", "drosophila", "control_secondary")]
SHARES = [round(0.1 * i, 1) for i in range(11)]
ORIENTATIONS = ["plant_first", "animal_first"]
HARMONISE_SEED = 20261207
SWITCH, GLIDE = 0.5, 0.2


# ---------------------------------------------------------------- parents and chimeras
def read_fasta(path: Path) -> dict[str, str]:
    out, name = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]                                   # "key|accession"
            out[name] = ""
        elif name:
            out[name] += line.strip().upper()
    return out


def load_parents(root: Path) -> dict[str, str]:
    bands = pd.read_csv(root / "data" / "processed" / "orthology_bands.csv")
    main = bands[bands["main_pick"]].set_index("key")["accession"].to_dict()
    pool = {}
    for p in [root / "data" / "raw" / "cytochrome_c_cds.fasta", root / "data" / "raw" / "pool" / "cytochrome_c_cds.fasta"]:
        pool.update(read_fasta(p))
    species = sorted({s for a, b, _ in PAIRS for s in (a, b)})
    parents = {}
    for s in species:
        rec = f"{s}|{main[s]}"
        if rec not in pool:
            raise SystemExit(f"main-pick record {rec} not found in the cytochrome c files")
        parents[s] = pool[rec]
    return parents


def translate(cds: str) -> str:
    return "".join(CODE[cds[i:i + 3]] for i in range(0, len(cds) - len(cds) % 3, 3))


def codons_without_stop(cds: str) -> list[str]:
    cod = [cds[i:i + 3] for i in range(0, len(cds), 3)]
    assert CODE[cod[-1]] == "*", "a parent CDS must end with a stop codon"
    return cod[:-1]


def alignment_columns(prot_a: str, prot_b: str) -> list[tuple[int | None, int | None]]:
    al = Align.PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score, al.extend_gap_score, al.mode = -10, -0.5, "global"
    aln = al.align(prot_a, prot_b)[0]
    cols, ia, ib = [], 0, 0
    for x, y in zip(aln[0], aln[1]):
        cols.append((ia if x != "-" else None, ib if y != "-" else None))
        ia += x != "-"
        ib += y != "-"
    return cols


def build(seq_a: str, seq_b: str, cols, share: float, orientation: str) -> str:
    """Chimera with a share `share` of the alignment columns from parent B (the 'plant'); B first or A first."""
    ca, cb = codons_without_stop(seq_a), codons_without_stop(seq_b)
    n = len(cols)
    if orientation == "plant_first":
        cut = round(share * n)
        src = ["B" if j < cut else "A" for j in range(n)]
    else:
        cut = round((1 - share) * n)
        src = ["A" if j < cut else "B" for j in range(n)]
    out = []
    for (ia, ib), s in zip(cols, src):
        if s == "A" and ia is not None:
            out.append(ca[ia])
        if s == "B" and ib is not None:
            out.append(cb[ib])
    stop = (seq_b if src[-1] == "B" else seq_a)[-3:]
    return "".join(out) + stop


# ---------------------------------------------------------------- reading sequences with a model
@torch.no_grad()
def gene_means(model, seqs: list[np.ndarray]) -> np.ndarray:
    """(n, layers, d): mean of the states over the real positions; every chimera fits in one window."""
    n_max = max(len(s) for s in seqs)
    assert n_max <= model.cfg.max_len
    x = torch.full((len(seqs), n_max), PAD, dtype=torch.long)
    for i, s in enumerate(seqs):
        x[i, :len(s)] = torch.from_numpy(s.astype(np.int64))
    _, hidden = model(x, return_hidden=True)
    h = torch.stack(hidden, 1)                                          # (n, layers, T, d)
    keep = (x != PAD).float()[:, None, :, None]
    return ((h * keep).sum(2) / keep.sum(2)).numpy()


def nn_distances(ref: np.ndarray) -> np.ndarray:
    """Distance of every reference vector to its nearest other reference vector."""
    sq = (ref ** 2).sum(1)
    d2 = sq[:, None] + sq[None, :] - 2 * ref @ ref.T
    np.fill_diagonal(d2, np.inf)
    return np.sqrt(np.clip(d2.min(1), 0, None))


def nn_to_ref(x: np.ndarray, ref: np.ndarray) -> np.ndarray:
    d2 = (x ** 2).sum(1)[:, None] + (ref ** 2).sum(1)[None, :] - 2 * x @ ref.T
    return np.sqrt(np.clip(d2.min(1), 0, None))


def lineage_probe(v: np.ndarray, genes: pd.DataFrame):
    """Balanced animal-vs-plant probe on the training species' validation genes; penalty by 5-fold CV by family."""
    train = (genes["role"] == "train").to_numpy()
    x = torch.from_numpy(v[train].astype(np.float32))
    y = torch.from_numpy((genes["clade"].to_numpy()[train] == "plant").astype(np.int64))
    fold = genes["fold"].to_numpy()[train]
    scores = []
    for lam in LAMBDAS:
        acc = []
        for k in range(N_FOLDS):
            a, b = standardise(x[fold != k], x[fold == k])
            acc.append(balanced_acc(b, y[fold == k], fit_balanced(a, y[fold != k], lam)))
        scores.append(np.mean(acc))
    lam = LAMBDAS[int(np.argmax(scores))]
    mu, sd = x.mean(0), x.std(0).clamp(min=1e-6)
    w, b = fit_balanced((x - mu) / sd, y, lam)

    def predict(z: np.ndarray) -> np.ndarray:
        t = (torch.from_numpy(z.astype(np.float32)) - mu) / sd
        return torch.softmax(t @ w + b, 1)[:, 1].numpy()                # P(plant)
    return predict, float(max(scores))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--results", default=str(ROOT / "results"))
    ap.add_argument("--runs", default=str(ROOT / "runs"))
    ap.add_argument("--ckpts", nargs="*", default=["best", "ckpt_step0"])
    args = ap.parse_args()
    root, res = Path(args.root), Path(args.results)
    out = res / "chimeras"
    out.mkdir(parents=True, exist_ok=True)
    torch.set_grad_enabled(False)

    # ---- chimeras
    parents = load_parents(root)
    prot = {}
    for s, cds in parents.items():
        p = translate(cds)
        assert p.endswith("*") and "*" not in p[:-1], f"{s}: parent CDS translates with an internal stop"
        prot[s] = p[:-1]
    harm = {s: "".join("ACGT"[b] for b in harmonise_window(encode(c), 0, len(c),
                                                             np.random.default_rng([HARMONISE_SEED, i])))
            for i, (s, c) in enumerate(sorted(parents.items()))}
    rows = []
    for a, b, kind in PAIRS:
        cols = alignment_columns(prot[a], prot[b])
        ident = np.mean([prot[a][i] == prot[b][j] for i, j in cols if i is not None and j is not None])
        for orient in ORIENTATIONS:
            for share in SHARES:
                for dna, src in [("natural", parents), ("harmonised", harm)]:
                    seq = build(src[a], src[b], cols, share, orient)
                    p = translate(seq)
                    assert p.endswith("*") and "*" not in p[:-1], f"internal stop in {a}x{b} {orient} {share}"
                    nat = build(parents[a], parents[b], cols, share, orient)
                    assert dna == "natural" or translate(seq) == translate(nat), "recoding changed the protein"
                    rows.append(dict(pair=f"{a}_x_{b}", kind=kind, parent_a=a, parent_b=b, orientation=orient,
                                     share=share, dna=dna, length=len(seq), protein_identity_ab=ident,
                                     identical_to_a=seq == src[a], identical_to_b=seq == src[b], sequence=seq))
    seqs = pd.DataFrame(rows)
    seqs.to_csv(out / "sequences.csv", index=False)
    ends = seqs[seqs.share.isin([0.0, 1.0])]
    assert ends[ends.share == 0.0].identical_to_a.all() and ends[ends.share == 1.0].identical_to_b.all()
    print(f"{len(seqs)} sequences built; shares 0 and 1 equal the parents; no internal stop", flush=True)

    # ---- models
    genes = pd.read_csv(res / "genes.csv")
    tag = re.compile(r"(natural|harmonised)_s\d+")
    model_dirs = sorted(p for p in Path(args.runs).rglob("*") if p.is_dir() and tag.fullmatch(p.name))
    points = []
    for d in model_dirs:
        arm = d.name.split("_")[0]
        sub = seqs[seqs.dna == arm].reset_index(drop=True)
        enc = [encode(s) for s in sub.sequence]
        for ckpt in args.ckpts:
            if not (d / f"{ckpt}.pt").exists():
                continue
            ref_all = np.load(res / "means" / f"{d.name}__{ckpt}__{arm}.npz")["mean"].astype(np.float32)
            v_all = gene_means(load_model(d / f"{ckpt}.pt", torch.device("cpu")), enc)
            for layer in range(v_all.shape[1]):
                ref = ref_all[:, layer]
                mu, sd = ref.mean(0), np.maximum(ref.std(0), 1e-6)
                zr, zv = (ref - mu) / sd, (v_all[:, layer] - mu) / sd
                nn_ref = nn_distances(zr)
                p95, p50 = float(np.percentile(nn_ref, 95)), float(np.median(nn_ref))
                nn_chim = nn_to_ref(zv, zr)
                predict, probe_bacc = lineage_probe(ref, genes)
                p_plant = predict(v_all[:, layer])
                for (pair, orient), g in sub.groupby(["pair", "orientation"]):
                    idx = g.sort_values("share").index.to_numpy()
                    za, zb = zv[idx[0]], zv[idx[-1]]
                    route = zb - za
                    length = float(np.linalg.norm(route))
                    for i in idx:
                        t = float((zv[i] - za) @ route / max(length ** 2, 1e-12))
                        detour = float(np.linalg.norm(zv[i] - (za + t * route)) / max(length, 1e-12))
                        points.append(dict(model=d.name, arm=arm, seed=int(d.name.split("_s")[1]), ckpt=ckpt,
                                           layer=layer, pair=pair, kind=sub.kind[i], orientation=orient,
                                           share=sub.share[i], route_length=length, t=t, detour=detour,
                                           nn_dist=float(nn_chim[i]), nn_parent_a=float(nn_chim[idx[0]]),
                                           nn_parent_b=float(nn_chim[idx[-1]]), nn_p95=p95, nn_p50=p50,
                                           p_plant=float(p_plant[i]),
                                           confidence=float(max(p_plant[i], 1 - p_plant[i])),
                                           probe_balanced_acc=probe_bacc))
            print(f"{d.name} {ckpt} done", flush=True)
    pts = pd.DataFrame(points)
    pts["empty_zone"] = (pts.nn_dist > pts[["nn_parent_a", "nn_parent_b"]].max(axis=1)) & (pts.nn_dist > pts.nn_p95)
    pts.to_csv(out / "points.csv", index=False)

    # ---- shapes
    shapes = []
    for key, g in pts.groupby(["model", "arm", "seed", "ckpt", "layer", "pair", "kind", "orientation"]):
        t = g.sort_values("share").t.to_numpy()
        steps = np.abs(np.diff(t))
        share_max = float(steps.max() / max(steps.sum(), 1e-12))
        readable = bool(g.route_length.iloc[0] > g.nn_p50.iloc[0])
        shape = ("route too short" if not readable else "switch" if share_max > SWITCH
                 else "glide" if share_max < GLIDE else "intermediate")
        mid = g[g.share.between(0.3, 0.7)]
        shapes.append(dict(zip(["model", "arm", "seed", "ckpt", "layer", "pair", "kind", "orientation"], key),
                           largest_step_share=share_max, route_length=g.route_length.iloc[0], readable=readable,
                           shape=shape, max_detour=float(g.detour.max()), empty_zone_any=bool(g.empty_zone.any()),
                           mid_confidence=float(mid.confidence.mean())))
    shp = pd.DataFrame(shapes)
    keys = ["model", "ckpt", "pair", "orientation"]
    layer0 = shp[shp.layer == 0].set_index(keys)["shape"].rename("shape_layer0")
    shp = shp.join(layer0, on=keys)
    shp["switch_made_by_model"] = (shp["shape"] == "switch") & (shp["shape_layer0"] != "switch")   # DECISIONS 20
    shp.to_csv(out / "shapes.csv", index=False)

    # ---- summary
    lines = []
    best = shp[shp.ckpt == "best"]
    for (arm, pair), g in best.groupby(["arm", "pair"]):
        lines.append(f"\n{arm} models, {pair} ({g.kind.iloc[0]})")
        for layer, gl in g.groupby("layer"):
            s = gl["shape"].value_counts().to_dict()
            agree = gl["shape"].nunique() == 1
            made = int(gl.switch_made_by_model.sum())
            lines.append(f"  layer {layer}: shapes {s}{' (all agree)' if agree else ''}; switch made by model {made}; "
                         f"route {gl.route_length.mean():.2f}; "
                         f"max detour {gl.max_detour.mean():.2f}; empty zone in {int(gl.empty_zone_any.sum())}/{len(gl)}; "
                         f"probe confidence at 30-70% plant {gl.mid_confidence.mean():.2f}")
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
