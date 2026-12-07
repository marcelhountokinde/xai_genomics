"""
posthoc.py -- POST HOC checks of block 3c (DECISIONS 18), decided after reading the results of src/analyze.py.

    python src/posthoc.py

Check 1: held-out placement (tomato, honeybee, fungi) computed on every model-free baseline, to compare with the
model placement in results/analysis/heldout.csv.
Check 2: lineage probe (animal vs plant) with both classes weighted equally; best checkpoint and step 0.

Writes results/analysis/posthoc_heldout_baselines.csv and posthoc_lineage_balanced.csv, and prints a summary.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F

sys.path.insert(0, str(Path(__file__).resolve().parent))
from analyze import (FAMSETS, GROUPS, MAIN_METRIC, TAG, Geometry, baseline_features, baseline_metric,  # noqa: E402
                     heldout_placement)
from data import Corpus                                                                         # noqa: E402
from extract import LAMBDAS, N_FOLDS, input_genes, standardise                                  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CLADE_SHORT = {"animal": "A", "plant": "P"}


# ---------------------------------------------------------------- check 2: class-balanced logistic regression
def fit_balanced(x, y, lam, iters=100):
    counts = torch.bincount(y, minlength=2).float()
    weight = counts.sum() / (2 * counts.clamp(min=1))             # each class weighs half of the loss
    w = torch.zeros(x.shape[1], 2, requires_grad=True)
    b = torch.zeros(2, requires_grad=True)
    opt = torch.optim.LBFGS([w, b], lr=1.0, max_iter=iters, history_size=20, line_search_fn="strong_wolfe",
                            tolerance_grad=1e-6, tolerance_change=1e-9)

    def closure():
        opt.zero_grad()
        loss = F.cross_entropy(x @ w + b, y, weight=weight) + lam * (w * w).sum()
        loss.backward()
        return loss

    opt.step(closure)
    return w.detach(), b.detach()


def balanced_acc(x, y, wb) -> float:
    pred = (x @ wb[0] + wb[1]).argmax(1)
    return float(np.mean([(pred[y == c] == c).float().mean() for c in (0, 1) if (y == c).any()]))


def lineage_balanced(v: np.ndarray, genes: pd.DataFrame) -> dict:
    fold = genes["fold"].to_numpy()
    train_sp = (genes["role"] == "train").to_numpy()
    keys = genes["key"].to_numpy()
    y_all = torch.from_numpy((genes["clade"].to_numpy() == "animal").astype(np.int64))
    x_all = torch.from_numpy(v.astype(np.float32))
    acc = {"train_species": [], "honeybee": [], "tomato": []}
    bal, fp, fc = [], [], []
    for k in range(N_FOLDS):
        tr = (fold != k) & train_sp
        inner = min(f for f in range(N_FOLDS) if f != k)
        itr, iva = tr & (fold != inner), tr & (fold == inner)
        a, b = standardise(x_all[itr], x_all[iva])
        scores = [balanced_acc(b, y_all[iva], fit_balanced(a, y_all[itr], lam)) for lam in LAMBDAS]
        lam = LAMBDAS[int(np.argmax(scores))]
        test = fold == k
        a, t = standardise(x_all[tr], x_all[test])
        wb = fit_balanced(a, y_all[tr], lam)
        prob = torch.softmax(t @ wb[0] + wb[1], 1)[:, 1].numpy()
        yt = y_all[test].numpy()
        ok = (prob > 0.5).astype(int) == yt
        kt = keys[test]
        acc["train_species"].append(ok[train_sp[test]])
        acc["honeybee"].append(ok[kt == "honeybee"])
        acc["tomato"].append(ok[kt == "tomato"])
        m = train_sp[test]
        bal.append(np.mean([ok[m & (yt == c)].mean() for c in (0, 1)]))
        f = np.isin(kt, ["yeast", "pombe"])
        fp.append(prob[f])
        fc.append(np.maximum(prob[f], 1 - prob[f]))
    p = np.concatenate(fp)
    out = {f"acc_{k}": float(np.concatenate(v).mean()) for k, v in acc.items()}
    out.update(balanced_acc_train_species=float(np.mean(bal)), fungi_p_animal=float(p.mean()),
               fungi_frac_animal=float((p > 0.5).mean()), fungi_confidence=float(np.concatenate(fc).mean()))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--results", default=str(ROOT / "results"))
    ap.add_argument("--data", default=str(ROOT / "data" / "interim" / "kaggle" / "xai_corpus_v1.tsv.gz"))
    args = ap.parse_args()
    res = Path(args.results)
    out = res / "analysis"
    genes = pd.read_csv(res / "genes.csv")
    geo = Geometry(genes)
    sp = GROUPS["all15"]

    # ---- check 1
    corpus = Corpus.load(args.data)
    rows = []
    for inp in ["natural", "harmonised"]:
        feats = baseline_features(input_genes(corpus, genes, inp))
        for fs in FAMSETS:
            gc3 = geo.matrix(feats["gc3"], sp, fs, "absdiff")
            for name, x in feats.items():
                m = geo.matrix(x, sp, fs, baseline_metric(name, MAIN_METRIC))
                rows.append(dict(input=inp, famset=fs, baseline=name, **heldout_placement(m, sp, gc3)))
    c1 = pd.DataFrame(rows)
    c1.to_csv(out / "posthoc_heldout_baselines.csv", index=False)

    # ---- check 2
    rows = []
    for f in sorted((res / "means").glob("*.npz")):
        t = TAG.fullmatch(f.stem)
        if t["input"] == "harmonised2" or t["ckpt"] not in ("best", "ckpt_step0"):
            continue
        v_all = np.load(f)["mean"].astype(np.float32)
        for layer in range(v_all.shape[1]):
            rows.append(dict(model=f"{t['arm']}_s{t['seed']}", arm=t["arm"], seed=int(t["seed"]), ckpt=t["ckpt"],
                             input=t["input"], layer=layer, **lineage_balanced(v_all[:, layer], genes)))
        print(f"{f.stem} done", flush=True)
    c2 = pd.DataFrame(rows)
    c2.to_csv(out / "posthoc_lineage_balanced.csv", index=False)

    # ---- summary
    pd.set_option("display.width", 200)
    print("\nCheck 1. Held-out placement given by each baseline (main family set). Honeybee: rank of drosophila"
          " among the 11 training species (1 = nearest). Fungi: mean distance to training animals minus to"
          " training plants (< 0: nearer the animals).")
    s = c1[c1.famset == "complete"][["input", "baseline", "tomato_nearest", "honeybee_rank_drosophila",
                                      "yeast_animals_minus_plants", "pombe_animals_minus_plants",
                                      "yeast_nearest", "pombe_nearest"]]
    print(s.round(3).to_string(index=False))
    print("\nCheck 2. Balanced lineage probe, mean over seeds.")
    g = c2.groupby(["arm", "input", "ckpt", "layer"])[["balanced_acc_train_species", "acc_honeybee", "acc_tomato",
                                                        "fungi_frac_animal", "fungi_confidence"]].mean().round(3)
    print(g.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
