"""
check_alternates.py -- are the extra valid records for a species isoforms or paralogs?

Reads the manifest written by data_acquisition.py, refetches every record listed
in alt_accessions, and compares each one to the selected record: protein
identity, whether the CDS nucleotides are identical, and how close each version
is to the human protein. Writes alternates.csv, which block 2 will reuse for the
sensitivity analysis (rerun the correlation with the alternate isoform and
report both results).

Usage:
    python src/check_alternates.py --email you@example.com [--manifest data/raw/manifest.csv]

Reading the output (identity is divided by the SHORTER sequence, so 1.0 alone
does not mean "same protein"; we compare the sequences themselves too):
    same protein, same CDS        -> same product, harmless
    same protein, CDS differs     -> synonymous differences only; this matters
                                     for a nucleotide model
    truncation                    -> identical over the shared region, one is longer
    protein differs               -> isoform of the same gene or a paralog. Check the
                                     product name and the printed alignment.
"""
from __future__ import annotations

import argparse
import sys
from functools import lru_cache
from pathlib import Path

import pandas as pd
from Bio import Entrez
from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import data_acquisition as da  # noqa: E402  (needs the sys.path line above)


@lru_cache(maxsize=None)
def load(acc: str) -> tuple[str, str, str]:
    """(CDS, protein, product) for an accession; cached so each record is fetched once."""
    nt, _, product = da.extract_cds(da.fetch_genbank(acc))
    return nt, str(Seq(nt).translate(table=1)).rstrip("*"), product


def classify(p0: str, p1: str, prot_id: float, cds_same: bool) -> str:
    if p0 == p1:
        return "same protein, same CDS" if cds_same else "same protein, CDS differs (synonymous)"
    if prot_id == 1.0:
        return "truncation: identical over the shared region, lengths differ"
    return "protein differs: isoform or paralog"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--email", required=True, help="NCBI wants a contact address")
    ap.add_argument("--api-key", default=None)
    RAW = Path(__file__).resolve().parents[1] / "data" / "raw"
    ap.add_argument("--manifest", type=Path, default=RAW / "manifest.csv")
    ap.add_argument("--out", type=Path, default=RAW / "alternates.csv")
    args = ap.parse_args()

    Entrez.email, Entrez.api_key = args.email, args.api_key
    if args.api_key:
        da.PAUSE = 0.11

    m = pd.read_csv(args.manifest)
    print(m[["key", "gene", "accession", "n_aa", "alt_accessions", "product"]]
          .to_string(index=False))
    print()

    human_prot = load(m.loc[m["group"] == "human", "accession"].iloc[0])[1]
    rows = []
    for _, r in m.iterrows():
        if pd.isna(r["alt_accessions"]):
            continue
        nt0, p0, _ = load(r["accession"])
        for alt in str(r["alt_accessions"]).split(","):
            nt1, p1, prod1 = load(alt)
            pid = da.protein_identity(p0, p1)
            rows.append(dict(
                key=r["key"], selected=r["accession"], alternate=alt,
                aa_selected=len(p0), aa_alternate=len(p1),
                protein_identity=round(pid, 3), cds_identical=(nt0 == nt1),
                id_human_selected=round(da.protein_identity(p0, human_prot), 3),
                id_human_alternate=round(da.protein_identity(p1, human_prot), 3),
                product_alternate=prod1, verdict=classify(p0, p1, pid, nt0 == nt1)))
            if p0 != p1:   # only worth reading when the proteins really differ
                print(f"--- {r['key']}: {r['accession']} vs {alt}")
                print(da._ALIGNER.align(p0, p1)[0])

    if not rows:
        print("No alternates recorded in the manifest.")
        return 0
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    print(df.drop(columns="product_alternate").to_string(index=False))
    print(f"\nwritten: {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
