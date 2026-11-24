"""
pack_dataset.py -- block 3b: one compact file holding everything training needs, to upload to Kaggle.

Training runs on a cloud GPU (DECISIONS 7), which has none of our intermediate files. This writes a single
gzipped table with one row per corpus sequence: family, species, ID, split (train/validation), species role
(train/heldout) and the CDS itself, plus its md5 so the copy used on Kaggle can be checked.

Reads : data/interim/corpus_genes.csv, data/interim/corpus_cds.fna, data/processed/split.csv,
        config/species_roles.csv
Writes: data/interim/kaggle/xai_corpus_v1.tsv.gz, data/processed/kaggle_corpus_md5.txt (versioned)
"""
from __future__ import annotations

import gzip
import hashlib
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_proteomes import read_fasta  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    genes = pd.read_csv(ROOT / "data" / "interim" / "corpus_genes.csv")[["HOG", "key", "id"]]
    genes = genes.merge(pd.read_csv(ROOT / "data" / "processed" / "split.csv"), on="HOG")
    genes = genes.merge(pd.read_csv(ROOT / "config" / "species_roles.csv"), on="key")
    cds = {h.split("|")[2]: s for h, s in read_fasta(ROOT / "data" / "interim" / "corpus_cds.fna")}
    genes["cds"] = genes["id"].map(cds)
    if genes["cds"].isna().any():
        raise SystemExit("some corpus genes have no CDS")
    out = ROOT / "data" / "interim" / "kaggle" / "xai_corpus_v1.tsv.gz"
    out.parent.mkdir(parents=True, exist_ok=True)
    genes = genes.sort_values(["HOG", "key"])
    with gzip.open(out, "wt", compresslevel=9) as f:   # mtime of the gzip header does not enter the md5 below
        genes.to_csv(f, sep="\t", index=False)
    md5 = hashlib.md5(genes.to_csv(sep="\t", index=False).encode()).hexdigest()
    (ROOT / "data" / "processed" / "kaggle_corpus_md5.txt").write_text(f"{md5}  xai_corpus_v1 (uncompressed table)\n")
    print(genes.groupby(["role", "split"]).size().unstack().to_string())
    print(f"\nwritten: {out.relative_to(ROOT)} ({out.stat().st_size / 1e6:.1f} MB); table md5 {md5}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
