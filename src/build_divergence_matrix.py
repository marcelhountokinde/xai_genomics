"""
build_divergence_matrix.py -- block 2c, part 2.

Turns the TimeTree Newick export into a species-by-species table of divergence
times, in millions of years ago (Mya). The reference matrix for every later
correlation (Mantel tests) comes from here.

How to read the Newick file: TimeTree exports a time-scaled tree, so every
tip is at the same distance from the root (we check that). Two species diverged
at their most recent common ancestor, i.e. half of the tip-to-tip distance
ago. That is why the matrix is distance / 2.

Usage:
    python src/build_divergence_matrix.py

Reads : data/external/timetree_species.nwk, config/timetree_tips.csv
Writes: data/processed/divergence_mya.csv

Rounding: the matrix is rounded to 6 decimals. TimeTree gives 5 decimals, so a
half-sum has at most 6, and rounding there removes float noise exactly. Without
it, pairs that are mathematically tied (same node of the tree) differ in the
13th decimal, and the size of that noise depends on the Python version (sum()
became compensated in 3.12). A rank correlation then breaks the ties
differently on two machines and gives different numbers.

Known limits, printed at the end of every run:
  * the Newick file carries one number per node (a median estimate), no
    confidence interval; those are on the TimeTree website only;
  * when TimeTree has no study that separates several lineages, they sit on
    one node, so many pairs share EXACTLY the same time (a "polytomy"). The
    matrix is then blocky, which limits what a rank correlation can resolve.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo

ROOT = Path(__file__).resolve().parents[1]


def divergence_matrix(tree, tips: dict) -> pd.DataFrame:
    keys = list(tips)
    m = np.zeros((len(keys), len(keys)))
    for i, a in enumerate(keys):
        for j in range(i + 1, len(keys)):
            m[i, j] = m[j, i] = tree.distance(tips[a], tips[keys[j]]) / 2
    return pd.DataFrame(m, index=keys, columns=keys).round(6)   # see "Rounding" above


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--nwk", type=Path, default=ROOT / "data" / "external" / "timetree_species.nwk")
    ap.add_argument("--tips", type=Path, default=ROOT / "config" / "timetree_tips.csv")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "processed" / "divergence_mya.csv")
    args = ap.parse_args()

    tree = Phylo.read(str(args.nwk), "newick")
    tips = pd.read_csv(args.tips, dtype=str).fillna("").set_index("key")["tip_name"].to_dict()

    # 1) every species we expect must be a tip of the tree
    present = {t.name for t in tree.get_terminals()}
    missing = {k: v for k, v in tips.items() if v not in present}
    if missing:
        raise SystemExit(f"Tips not found in the Newick file: {missing}")

    # 2) a time-scaled tree must be ultrametric
    depth = np.array([tree.distance(t) for t in tree.get_terminals()])
    spread = depth.max() - depth.min()
    print(f"tips: {len(depth)} | root-to-tip distance: {depth.min():.2f} to {depth.max():.2f} "
          f"(spread {spread:.4f}) -> {'ultrametric' if spread < 1e-3 else 'NOT ULTRAMETRIC: stop and check'}")
    if spread >= 1e-3:
        return 1

    d = divergence_matrix(tree, tips)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(args.out)

    # 3) look at the numbers: sanity anchors and ties
    if "human" in d.index:
        print("\ndivergence from human (Mya):")
        print(d.loc["human"].drop("human").sort_values().round(1).to_string())
    iu = np.triu_indices(len(d), 1)
    vals = np.round(d.values[iu], 2)
    counts = pd.Series(vals).value_counts()
    print(f"\n{len(vals)} species pairs, {len(counts)} distinct divergence values.")
    print("most shared values (Mya: number of pairs):",
          ", ".join(f"{v:.1f}: {n}" for v, n in counts.head(4).items()))
    print("Pairs sharing one value come from one node of the tree (no study splits them),"
          " not from equal evolutionary times.")
    print(f"\nwritten: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
