"""
resolve_orthologs.py -- block 2c, part 1.

Reads every cytochrome c gene found per species (all_genes.csv, written by
data_acquisition.py) and decides which of them count as "the" cytochrome c of
that species, WITHOUT pretending to know more than the data says.

Why this exists: identity to human moves in steps of 1/105 (about 0.0095), so
when two genes of one species differ by less than a few residues, "closest to
human" is a coin toss. Instead of picking one silently, we:

  1. Take the best identity to human in the species.
  2. Put in a "band" every gene within --margin of it (default 0.05). Genes
     outside the band are treated as divergent paralogs and left out.
  3. Inside the band, collapse genes whose CDS are strictly identical (the same
     locus annotated twice); count the rest as co-orthologs.
  4. Report a species composition (GC3) as the MEAN over the counted genes, with
     its min and max, so the choice between copies becomes an error bar.
  5. Still name one 'main_pick' (curated NM_ record first, then lowest accession)
     for the tools that need a single sequence, e.g. building chimeras. That rule
     is arbitrary on purpose: it ignores identity, length and any model output.

The margin is a judgement call: yeast sits at 0.048, just inside 0.05. Rerun
with --margin 0.03 / 0.07 to see which species change status, and say so in the
paper.

Usage:
    python src/resolve_orthologs.py [--margin 0.05]
Outputs (data/processed/): orthology_bands.csv, species_composition.csv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
POOL = ROOT / "data" / "raw" / "pool"
EPS = 1e-9   # identities are floats; do not let rounding decide who is "within margin"


def load_sequences(fasta: Path) -> dict:
    """(species key, accession) -> CDS. Empty if the file is missing."""
    if not fasta.exists():
        return {}
    seqs = {}
    for rec in SeqIO.parse(fasta, "fasta"):
        key, _gene, acc = rec.id.split("|")
        seqs[(key, acc)] = str(rec.seq)
    return seqs


def resolve(genes: pd.DataFrame, seqs: dict, margin: float) -> pd.DataFrame:
    out = []
    for key, d in genes.groupby("key", sort=False):
        d = d.copy()
        d["not_curated"] = d["record_type"] != "NM"
        # best identity first; for equal identity, curated records first
        d = d.sort_values(["identity_ref", "not_curated", "accession"],
                          ascending=[False, True, True])
        top = d["identity_ref"].iloc[0]
        d["in_band"] = d["identity_ref"] >= top - margin - EPS

        d["duplicate_of"] = ""
        first_seen: dict[str, str] = {}
        for i, r in d[d["in_band"]].iterrows():
            s = seqs.get((key, r["accession"]))
            if s is None:
                continue
            if s in first_seen:
                d.at[i, "duplicate_of"] = first_seen[s]
            else:
                first_seen[s] = r["accession"]
        d["counted"] = d["in_band"] & (d["duplicate_of"] == "")

        # main pick: arbitrary but neutral (curated first, then accession order)
        counted = d[d["counted"]].sort_values(["not_curated", "accession"])
        d["main_pick"] = d["accession"] == counted["accession"].iloc[0]
        d["n_counted"] = int(d["counted"].sum())
        d["status"] = "resolved" if d["n_counted"].iloc[0] == 1 else "co-orthologs"
        out.append(d.drop(columns="not_curated"))
    return pd.concat(out, ignore_index=True)


def composition(bands: pd.DataFrame) -> pd.DataFrame:
    c = bands[bands["counted"]]
    agg = c.groupby("key", sort=False).agg(
        group=("group", "first"), n_counted=("accession", "size"),
        gc3_mean=("gc3", "mean"), gc3_min=("gc3", "min"), gc3_max=("gc3", "max"))
    agg["gc3_range"] = agg["gc3_max"] - agg["gc3_min"]
    return agg.reset_index()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--margin", type=float, default=0.05)
    ap.add_argument("--genes", type=Path, default=POOL / "all_genes.csv")
    ap.add_argument("--cds", type=Path, default=POOL / "all_genes_cds.fasta")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "processed")
    args = ap.parse_args()

    genes = pd.read_csv(args.genes)
    seqs = load_sequences(args.cds)
    if not seqs:
        print(f"WARNING: {args.cds} not found; identical-CDS duplicates will NOT be detected.")
    bands = resolve(genes, seqs, args.margin)
    comp = composition(bands)

    args.out.mkdir(parents=True, exist_ok=True)
    bands.to_csv(args.out / "orthology_bands.csv", index=False)
    comp.to_csv(args.out / "species_composition.csv", index=False)

    summary = bands[bands["main_pick"]][["key", "n_counted", "status", "gene", "accession"]]
    summary = summary.rename(columns={"gene": "main_pick_gene"}).merge(
        comp[["key", "gc3_mean", "gc3_range"]], on="key")
    summary.insert(1, "n_genes", bands.groupby("key", sort=False)["accession"].size().values)
    print(f"margin = {args.margin}")
    print(summary.round(3).to_string(index=False))
    amb = summary[summary["status"] == "co-orthologs"]
    print(f"\n{len(amb)} species with unresolved co-orthologs: {', '.join(amb['key'])}")
    dups = bands[bands["duplicate_of"] != ""]
    for _, r in dups.iterrows():
        print(f"identical CDS: {r['key']} {r['accession']} == {r['duplicate_of']} (counted once)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
