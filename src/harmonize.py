"""
harmonize.py -- block 3a-6: the codon-harmonised arm (DECISIONS 13, option A).

Every codon of a CDS is redrawn uniformly among its synonyms in the standard genetic code, with the same table for
every species, so species-specific codon habits disappear and only the protein decides what is written. The first
codon (the start) is kept as it is; the stop codon is redrawn among TAA, TAG, TGA. The training data loader calls
harmonize() with a generator seeded per epoch, so each epoch sees a fresh spelling of each gene.

Run as a script, it checks the arm before any training:
    python src/harmonize.py
  - every harmonised CDS of the corpus translates into exactly its original protein;
  - GC3 per species, natural vs one harmonised draw (the spread across species should collapse);
  - Spearman Mantel of expected harmonised |dGC3| vs divergence. The expected GC3 (average over all possible
    draws) depends on the protein only, so what is left is the part of composition that comes from amino acids.
    Spearman ranks ignore size: a tiny spread can still give a sizeable rho, so read rho with the spread.

Reads (script mode): data/interim/corpus_genes.csv, data/interim/corpus_cds.fna, data/processed/divergence_mya.csv,
                     config/species_final.csv
Writes (script mode): data/processed/harmonize_check.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from Bio.Data.CodonTable import standard_dna_table

sys.path.insert(0, str(Path(__file__).resolve().parent))

_TABLE = standard_dna_table.forward_table                       # codon -> amino acid (stops excluded)
STOPS = tuple(sorted(standard_dna_table.stop_codons))           # TAA, TAG, TGA
SYNONYMS: dict[str, tuple[str, ...]] = {}
for _codon, _aa in sorted(_TABLE.items()):
    SYNONYMS.setdefault(_aa, ())
    SYNONYMS[_aa] += (_codon,)
SYNONYMS["*"] = STOPS
CODON_CLASS = {c: a for a, cs in SYNONYMS.items() for c in cs}  # codon -> its synonym class


GC_END = {a: sum(c[2] in "GC" for c in cs) / len(cs) for a, cs in SYNONYMS.items()}  # share of GC-ending synonyms


def expected_gc3(cds: str) -> float:
    """GC3 a harmonised CDS has on average (no draw noise): a function of the protein only. Stop excluded, as in
    build_proteomes.gc_stats; the kept first codon counts with its own third base."""
    codons = [cds[i:i + 3] for i in range(0, len(cds) - 3, 3)]
    first = 1.0 if codons[0][2] in "GC" else 0.0
    return (first + sum(GC_END[CODON_CLASS[c]] for c in codons[1:])) / len(codons)


def harmonize(cds: str, rng: np.random.Generator) -> str:
    """Same protein, every codon after the first redrawn uniformly among its synonyms (stop among the 3 stops)."""
    codons = [cds[i:i + 3] for i in range(0, len(cds), 3)]
    out = [codons[0]]
    draws = rng.random(len(codons) - 1)
    for c, u in zip(codons[1:], draws):
        choices = SYNONYMS[CODON_CLASS[c]]
        out.append(choices[int(u * len(choices))])
    return "".join(out)


def main() -> int:
    import pandas as pd
    from Bio.Seq import Seq
    from build_proteomes import gc_stats, read_fasta
    from mantel import mantel

    root = Path(__file__).resolve().parents[1]
    final = pd.read_csv(root / "config" / "species_final.csv").set_index("key")
    species = list(final.index)
    group = final["group"].replace({"human": "animal"})
    div = pd.read_csv(root / "data" / "processed" / "divergence_mya.csv", index_col=0).round(6).loc[species, species]

    rng = np.random.default_rng(0)
    rows, bad, non_atg = [], 0, 0
    for header, cds in read_fasta(root / "data" / "interim" / "corpus_cds.fna"):
        _, key, _ = header.split("|")
        h = harmonize(cds, rng)
        if str(Seq(h).translate(cds=True)) != str(Seq(cds).translate(cds=True)):
            bad += 1
        non_atg += cds[:3] != "ATG"
        rows.append(dict(key=key, gc3_natural=gc_stats(cds)[1], gc3_harmonised=gc_stats(h)[1],
                         gc3_expected=expected_gc3(cds)))
    print(f"{len(rows)} corpus CDS harmonised; protein changed in {bad} (must be 0); "
          f"{non_atg} start with a codon other than ATG (kept as is)")
    if bad:
        raise SystemExit("harmonisation changed a protein: stop and fix before training")

    t = pd.DataFrame(rows).groupby("key").mean().loc[species]
    t.insert(0, "group", group)
    t.round(4).to_csv(root / "data" / "processed" / "harmonize_check.csv")
    print("\nGC3 per species (mean over corpus genes), natural vs one harmonised draw:")
    print(t.sort_values(["group", "gc3_natural"]).round(3).to_string())
    for col in ("gc3_natural", "gc3_harmonised", "gc3_expected"):
        print(f"  {col:<15} range across species {t[col].min():.3f} - {t[col].max():.3f}  (sd {t[col].std():.3f})")

    print("\nMantel |dGC3| vs divergence (Spearman, one-sided p):")
    subsets = {"all 15": species, "animals (8)": [s for s in species if group[s] == "animal"],
               "plants (5)": [s for s in species if group[s] == "plant"]}
    for name, sub in subsets.items():
        line = f"  {name:<12}"
        for col in ("gc3_natural", "gc3_expected"):
            v = t.loc[sub, col].values
            r = mantel(np.round(np.abs(v[:, None] - v[None, :]), 9), div.loc[sub, sub].values)
            line += f"  {col.split('_')[1]}: rho {r['rho']:+.3f} (p {r['p']:.3f})"
        print(line)
    print("  (expected = the harmonised GC3 without draw noise, fixed by the protein alone. Spearman looks at ranks\n"
          "   only: read rho together with the spread above, since tiny differences can still be ranked.)")
    print("\nwritten: data/processed/harmonize_check.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
