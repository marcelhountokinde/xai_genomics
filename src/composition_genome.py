"""
composition_genome.py -- block 3a-4: species composition measured on the corpus instead of one gene, and the
composition-vs-divergence test redone with it.

Why: the 15 species were chosen (block 2c-4) with GC3 measured on cytochrome c alone (~105 codons, noise about
+-0.05 per species), and each variant winner beat >99% of eligible subsets, a sign that part of the gain was
noise. With GC3 over ~1,000 genes the sampling noise almost vanishes, so this tells us what the composition
confound really looks like for the species we kept.

GC3 per species, four ways (stop codon excluded except in the block 2 value, DECISIONS 8):
  - single_gene: block 2 value on cytochrome c (stop codon included then; mean over co-ortholog copies);
  - corpus_mean: mean over the species' corpus genes (each gene weighs the same);
  - corpus_pooled: all corpus codons pooled (long genes weigh more);
  - all_genes_mean: mean over every gene kept in block 3a-1 (the whole proteome, for comparison).
Test: Spearman Mantel between |dGC3| (corpus_mean) and TimeTree divergence, on all 15, the 8 animals and the 5
plants; p by shuffling species labels (src/mantel.py). Main analysis keeps TimeTree ties; the epsilon variant
of DECISIONS 4.1 breaks the nematostella tie by branching order. Uncertainty: bootstrap over families (resample
families with replacement, recompute every species' GC3, recompute rho).

Reads : data/interim/corpus_genes.csv, data/interim/gene_table.csv, data/processed/species_composition.csv,
        data/processed/divergence_mya.csv, config/species_final.csv
Writes: data/processed/composition_genome.csv, data/processed/composition_screen_genome.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mantel import mantel, mantel_rho  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
INTERIM = ROOT / "data" / "interim"
EPSILON = 0.001


def dgc3(values: np.ndarray) -> np.ndarray:
    return np.round(np.abs(values[:, None] - values[None, :]), 9)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--perms", type=int, default=9999)
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    final = pd.read_csv(ROOT / "config" / "species_final.csv").set_index("key")
    species = list(final.index)
    group = final["group"].replace({"human": "animal"})
    div = pd.read_csv(PROC / "divergence_mya.csv", index_col=0).round(6).loc[species, species]

    corpus = pd.read_csv(INTERIM / "corpus_genes.csv")
    corpus["codons"] = (corpus["cds_len"] - 3) // 3
    allg = pd.read_csv(INTERIM / "gene_table.csv")
    old = pd.read_csv(PROC / "species_composition.csv").set_index("key")

    comp = pd.DataFrame(index=pd.Index(species, name="key"))
    comp["group"] = group
    comp["single_gene"] = old.loc[species, "gc3_mean"]
    g = corpus.groupby("key")
    comp["corpus_mean"] = g["gc3"].mean()
    comp["corpus_pooled"] = (corpus["gc3"] * corpus["codons"]).groupby(corpus["key"]).sum() / g["codons"].sum()
    comp["corpus_genes"] = g.size()
    comp["corpus_gc3_sd"] = g["gc3"].std()
    comp["all_genes_mean"] = allg.groupby("key")["gc3"].mean()
    comp["all_genes"] = allg.groupby("key").size()
    comp.round(4).to_csv(PROC / "composition_genome.csv")
    print("GC3 per species (single_gene = cytochrome c alone, block 2):")
    print(comp.sort_values(["group", "corpus_mean"]).round(3).to_string())
    r = np.corrcoef(comp["single_gene"], comp["corpus_mean"])[0, 1]
    print(f"\ncorrelation single_gene vs corpus_mean across the 15 species: {r:+.2f}; "
          f"median |difference| {np.median(np.abs(comp['single_gene'] - comp['corpus_mean'])):.3f}")

    # epsilon variant of the divergence matrix (DECISIONS 4.1)
    div_eps = div.copy()
    bilat = [s for s in species if group[s] == "animal" and s != "nematostella"]
    for s in bilat:
        div_eps.loc["nematostella", s] += EPSILON
        div_eps.loc[s, "nematostella"] += EPSILON

    subsets = {"all 15": species,
               "animals (8)": [s for s in species if group[s] == "animal"],
               "plants (5)": [s for s in species if group[s] == "plant"]}
    table = corpus.pivot_table(index="HOG", columns="key", values="gc3").reindex(columns=species).values
    rng = np.random.default_rng(args.seed)
    boot_gc3 = np.array([np.nanmean(table[rng.integers(0, len(table), len(table))], axis=0)
                         for _ in range(args.boot)])

    rows = []
    for name, sub in subsets.items():
        idx = [species.index(s) for s in sub]
        v = comp.loc[sub, "corpus_mean"].values
        for variant, d in (("TimeTree ties", div), ("epsilon tie-break", div_eps)):
            if variant == "epsilon tie-break" and "nematostella" not in sub:
                continue
            res = mantel(dgc3(v), d.loc[sub, sub].values, n_perm=args.perms, seed=args.seed)
            boots = [mantel_rho(dgc3(b[idx]), d.loc[sub, sub].values) for b in boot_gc3]
            lo, hi = np.percentile(boots, [2.5, 97.5])
            old_res = mantel(dgc3(comp.loc[sub, "single_gene"].values), d.loc[sub, sub].values,
                             n_perm=args.perms, seed=args.seed)
            rows.append(dict(subset=name, divergence=variant, rho_corpus=res["rho"], p_corpus=res["p"],
                             ci95_low=lo, ci95_high=hi, rho_single_gene=old_res["rho"], p_single_gene=old_res["p"],
                             perms=res["n_perm"], exact=res["exact"]))
    out = pd.DataFrame(rows)
    out.round(4).to_csv(PROC / "composition_screen_genome.csv", index=False)
    print("\nMantel |dGC3| vs divergence (Spearman, one-sided p; CI = bootstrap over families):")
    print(out.round(3).to_string(index=False))
    a = out[(out.subset == "all 15") & (out.divergence == "TimeTree ties")].iloc[0]
    n = out[(out.subset == "animals (8)") & (out.divergence == "TimeTree ties")].iloc[0]
    print(f"\nselection objective on the corpus (mean of rho_all and rho_animal): "
          f"{(a.rho_corpus + n.rho_corpus) / 2:+.3f}  (block 2c-4 value for V4 with cytochrome c: +0.202)")
    print("written: data/processed/composition_genome.csv, composition_screen_genome.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
