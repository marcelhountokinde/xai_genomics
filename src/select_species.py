"""
select_species.py -- block 2c, part 4: choose the species of the study.

Rule, written before looking at any model result:

  1. Candidates: species for which we have a cytochrome c sequence.
  2. Mandatory: the original core (human, mouse, zebrafish, drosophila, arabidopsis).
  3. Quotas: total size, minimum plants / animals (human counts as an animal) /
     fungi. Every feasible subset is enumerated; no heuristic, nothing sampled.
     Two optional hard limits, added after the first run showed the need:
     --max-fungi (the fungi sit in one polytomy at the same time, so each extra
     fungus adds a ~500 My branch and inflates PD) and --min-levels (minimum number
     of DISTINCT pairwise divergence values among the chosen species; the first
     winner had only 11, the lowest possible, which blurs any rank correlation).
  4. Coverage first: keep subsets whose Faith phylogenetic diversity (PD) is at
     least --pd-frac of the best PD found. PD is the total length (in million
     years) of the tree branches that connect the chosen species: larger means
     more evolutionary history is covered.
  5. Composition second: among those, take the subset with the lowest
     objective = mean of rho_all and rho_animal, where rho is the Spearman
     correlation between |difference in GC3| and divergence time, averaged
     over random draws of co-ortholog genes (so the copy ambiguity is
     propagated, not hidden).

The objective is a screen to keep codon composition from tracking phylogeny; it
is NOT a result about any model. Optimising a noisy statistic over thousands of
subsets can pick noise, so the script also reports where the winner sits in the
distribution of all eligible subsets. Declare that in the paper.

Sensitivity run (TimeTree marks two species as substituted taxa):
    python src/select_species.py --exclude urchin nematostella

Usage:
    python src/select_species.py [--size 15] [--pd-frac 0.95] [--draws 300] [--seed 0]

Reads : data/processed/{species_composition,orthology_bands,divergence_mya}.csv,
        data/external/timetree_species.nwk, config/timetree_tips.csv
Writes: data/processed/species_selection.csv, selection_top_subsets.csv
"""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"


def faith_membership(tree_path: Path, tips_path: Path, keys: list):
    """membership[i, c] = True if branch c lies on the root-to-tip path of species i."""
    tree = Phylo.read(str(tree_path), "newick")
    tips = pd.read_csv(tips_path, dtype=str).fillna("").set_index("key")["tip_name"].to_dict()
    clade_index: dict[int, int] = {}
    lengths: list[float] = []
    paths = []
    for k in keys:
        path = tree.get_path(tips[k])            # branches from the root down to the tip
        ids = []
        for clade in path:
            if id(clade) not in clade_index:
                clade_index[id(clade)] = len(lengths)
                lengths.append(clade.branch_length or 0.0)
            ids.append(clade_index[id(clade)])
        paths.append(ids)
    member = np.zeros((len(keys), len(lengths)), dtype=bool)
    for i, ids in enumerate(paths):
        member[i, ids] = True
    return member, np.round(np.array(lengths), 6)


def rho_over_draws(g_draws: np.ndarray, div: np.ndarray, idx) -> np.ndarray:
    """Spearman rho (|dGC3| vs divergence) for each draw, restricted to species idx."""
    idx = np.asarray(idx)
    iu = np.triu_indices(len(idx), 1)
    g = g_draws[:, idx]
    a = np.round(np.abs(g[:, :, None] - g[:, None, :]), 9)[:, iu[0], iu[1]]   # (draws, pairs)
    b = div[np.ix_(idx, idx)][iu]
    ra = rankdata(a, axis=1)                      # average ranks for ties
    rb = rankdata(b)
    ra = ra - ra.mean(axis=1, keepdims=True)
    rb = rb - rb.mean()
    return (ra @ rb) / np.sqrt((ra ** 2).sum(axis=1) * (rb ** 2).sum())


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--size", type=int, default=15)
    ap.add_argument("--mandatory", nargs="+", default=["human", "mouse", "zebrafish", "drosophila", "arabidopsis"])
    ap.add_argument("--min-plants", type=int, default=4)
    ap.add_argument("--min-animals", type=int, default=8)
    ap.add_argument("--min-fungi", type=int, default=1)
    ap.add_argument("--max-fungi", type=int, default=99)
    ap.add_argument("--min-levels", type=int, default=0)
    ap.add_argument("--pd-frac", type=float, default=0.95)
    ap.add_argument("--draws", type=int, default=300)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--exclude", nargs="*", default=[])
    ap.add_argument("--tag", default="", help="suffix for output file names, e.g. _no_substitutes")
    args = ap.parse_args()

    comp = pd.read_csv(PROC / "species_composition.csv").set_index("key")
    bands = pd.read_csv(PROC / "orthology_bands.csv")
    div_df = pd.read_csv(PROC / "divergence_mya.csv", index_col=0).round(6)

    keys = [k for k in comp.index if k in div_df.index and k not in args.exclude]
    n = len(keys)
    kind = comp.loc[keys, "group"].replace({"human": "animal"}).values
    pos = {k: i for i, k in enumerate(keys)}
    div = div_df.loc[keys, keys].values

    for m in args.mandatory:
        if m not in pos:
            raise SystemExit(f"mandatory species not available: {m}")
    free = [i for i in range(n) if keys[i] not in args.mandatory]
    mand = [pos[m] for m in args.mandatory]
    k_free = args.size - len(mand)
    print(f"{n} candidates ({', '.join(args.exclude) or 'nothing'} excluded); "
          f"{len(mand)} mandatory; choosing {k_free} of {len(free)} -> "
          f"{len(list(itertools.combinations(range(len(free)), k_free)))} subsets before quotas")

    # coverage: Faith PD
    member, lengths = faith_membership(ROOT / "data" / "external" / "timetree_species.nwk",
                                       ROOT / "config" / "timetree_tips.csv", keys)

    # composition: draws of one co-ortholog gene per species
    rng = np.random.default_rng(args.seed)
    pools = bands[bands["counted"]].groupby("key")["gc3"].apply(list).to_dict()
    g_draws = np.array([[rng.choice(pools[k]) for k in keys] for _ in range(args.draws)])

    rows = []
    for extra in itertools.combinations(free, k_free):
        idx = np.array(sorted(mand + list(extra)))
        g = kind[idx]
        if ((g == "plant").sum() < args.min_plants or (g == "animal").sum() < args.min_animals
                or (g == "fungus").sum() < args.min_fungi or (g == "fungus").sum() > args.max_fungi):
            continue
        iu = np.triu_indices(len(idx), 1)
        levels = len(np.unique(div[np.ix_(idx, idx)][iu]))     # distinct pairwise divergence values
        if levels < args.min_levels:
            continue
        pd_len = lengths[member[idx].any(axis=0)].sum()
        rows.append((idx, pd_len, levels))
    if not rows:
        raise SystemExit("No subset satisfies the quotas.")
    pd_max = max(r[1] for r in rows)
    print(f"{len(rows)} subsets satisfy the quotas; best Faith PD = {pd_max:.0f} My")

    eligible = [(idx, pdl, lv) for idx, pdl, lv in rows if pdl >= args.pd_frac * pd_max]
    print(f"{len(eligible)} keep at least {args.pd_frac:.0%} of the best PD")

    recs = []
    for idx, pdl, lv in eligible:
        r_all = rho_over_draws(g_draws, div, idx).mean()
        r_ani = rho_over_draws(g_draws, div, idx[kind[idx] == "animal"]).mean()
        recs.append(dict(members=",".join(keys[i] for i in idx), pd_fraction=pdl / pd_max,
                         divergence_levels=lv, rho_all=r_all, rho_animal=r_ani,
                         objective=(r_all + r_ani) / 2))
    res = pd.DataFrame(recs).sort_values(["objective", "members"]).reset_index(drop=True)
    best = res.iloc[0]
    members = best["members"].split(",")

    print("\ndistribution over eligible subsets (the baseline the winner must be judged against):")
    print(res[["pd_fraction", "rho_all", "rho_animal", "objective"]].describe().loc[["min", "50%", "max"]].round(3).to_string())
    pct = (res["objective"] <= best["objective"]).mean() * 100
    print(f"\nwinner: objective {best['objective']:+.3f} (rho_all {best['rho_all']:+.3f}, "
          f"rho_animal {best['rho_animal']:+.3f}, PD {best['pd_fraction']:.1%}, "
          f"{int(best['divergence_levels'])} distinct divergence values); "
          f"it beats {100 - pct:.1f}% of eligible subsets")
    print("runner-up objectives:", ", ".join(f"{v:+.3f}" for v in res["objective"].iloc[1:6]))

    out = comp.loc[members, ["group", "gc3_mean", "gc3_range"]].copy()
    out["role"] = ["mandatory" if m in args.mandatory else "selected" for m in out.index]
    out["divergence_from_human_mya"] = div_df.loc[members, "human"].values
    out = out.sort_values(["group", "divergence_from_human_mya"])
    print("\nselected species:")
    print(out.round(3).to_string())
    left_out = [k for k in keys if k not in members]
    print("\nnot selected:", ", ".join(left_out))

    out.to_csv(PROC / f"species_selection{args.tag}.csv")
    res.head(50).to_csv(PROC / f"selection_top_subsets{args.tag}.csv", index=False)
    print(f"\nwritten: species_selection{args.tag}.csv, selection_top_subsets{args.tag}.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
