"""
composition_screen.py -- block 2c, part 3.

Question: in our pool of species, does the difference in codon composition
(GC3 of cytochrome c) already track the divergence time? If it does, a model
could "find" the phylogeny from composition alone, and our species choice would
need to change. This is a SCREEN FOR CHOOSING SPECIES, not a result about any
model.

Method: Mantel test. Build two species-by-species matrices (|difference of GC3|
and divergence time), take the Spearman rank correlation of their upper
triangles, and compare it with the correlations obtained when the species labels
of one matrix are shuffled. One-sided p-value, looking for rho > 0.

Why shuffle labels and not the 210 pair values: each species appears in many
pairs, so pairs are not independent; shuffling labels keeps that dependence.

Co-ortholog ambiguity: for species with several equally good genes, we also
redraw one gene per species many times and report how much rho moves.

Usage:
    python src/composition_screen.py [--perm 10000] [--draws 2000] [--seed 0]

Reads : data/processed/divergence_mya.csv, species_composition.csv, orthology_bands.csv
Writes: data/processed/composition_screen.csv

Ties: both matrices are rounded before ranking (divergence to 6 decimals, |dGC3|
to 9), so that values which are equal in theory are equal in the computer.
Otherwise float noise breaks ties arbitrarily and rho depends on the Python
version (on this data, animals ranged from +0.14 to +0.51 with random
tie-breaking).

Limits to keep in mind: GC3 comes from one gene of ~105 codons (sampling noise
about +-0.05 per species); the divergence matrix is blocky (many exact ties);
overall rho is driven by the big between-kingdom blocks, hence the per-group lines.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"


def mantel(gc3: np.ndarray, div: np.ndarray, n_perm: int, rng) -> tuple[float, float]:
    """Spearman rho between |dGC3| and divergence, one-sided permutation p (rho > 0)."""
    n = len(gc3)
    iu = np.triu_indices(n, 1)
    a = np.round(np.abs(gc3[:, None] - gc3[None, :]), 9)
    rho = spearmanr(a[iu], div[iu])[0]
    hits = 0
    for _ in range(n_perm):
        p = rng.permutation(n)                       # shuffle species labels
        if spearmanr(a[np.ix_(p, p)][iu], div[iu])[0] >= rho - 1e-12:
            hits += 1
    return rho, (hits + 1) / (n_perm + 1)            # +1: the observed labelling counts


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--perm", type=int, default=10000)
    ap.add_argument("--draws", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--min-group", type=int, default=5, help="smallest group tested on its own")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    div = pd.read_csv(PROC / "divergence_mya.csv", index_col=0).round(6)   # also cleans older files
    comp = pd.read_csv(PROC / "species_composition.csv").set_index("key")
    bands = pd.read_csv(PROC / "orthology_bands.csv")

    keys = [k for k in comp.index if k in div.index]
    skipped = [k for k in div.index if k not in comp.index]
    print(f"{len(keys)} species with both composition and divergence; "
          f"no sequence for: {', '.join(skipped) or 'none'}\n")

    dmat = div.loc[keys, keys].values
    gc3 = comp.loc[keys, "gc3_mean"].values
    rows = []

    def run(label, idx):
        sub = [keys[i] for i in idx]
        rho, p = mantel(gc3[idx], dmat[np.ix_(idx, idx)], args.perm, rng)
        rows.append(dict(subset=label, n_species=len(idx), rho=rho, p_one_sided=p))
        print(f"{label:16s} n={len(idx):2d}  rho = {rho:+.3f}   p = {p:.4f}")

    run("all species", list(range(len(keys))))
    groups = comp.loc[keys, "group"].replace({"human": "animal"})   # human belongs with animals
    for g in sorted(groups.unique()):
        idx = [i for i, k in enumerate(keys) if groups[k] == g]
        if len(idx) >= args.min_group:
            run(g, idx)

    # propagate the co-ortholog ambiguity: one random counted gene per species
    pools = bands[bands["counted"]].groupby("key")["gc3"].apply(list).to_dict()
    iu = np.triu_indices(len(keys), 1)
    d_up = dmat[iu]
    rhos = np.empty(args.draws)
    for r in range(args.draws):
        g = np.array([rng.choice(pools[k]) for k in keys])
        rhos[r] = spearmanr(np.round(np.abs(g[:, None] - g[None, :]), 9)[iu], d_up)[0]
    lo, hi = np.percentile(rhos, [2.5, 97.5])
    print(f"\nco-ortholog draws ({args.draws}): rho mean {rhos.mean():+.3f}, "
          f"95% of draws in [{lo:+.3f}, {hi:+.3f}], extremes [{rhos.min():+.3f}, {rhos.max():+.3f}]")
    rows.append(dict(subset="all, co-ortholog draws", n_species=len(keys), rho=rhos.mean(),
                     p_one_sided=np.nan))

    pd.DataFrame(rows).to_csv(PROC / "composition_screen.csv", index=False)
    print(f"\nwritten: {PROC / 'composition_screen.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
