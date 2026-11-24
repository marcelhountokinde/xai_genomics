"""
split_families.py -- block 3a-6: which corpus families train the model and which are kept for validation, and which
species are held out (DECISIONS 12 and 13).

Split by whole family (all species' copies of a family on the same side), 80/20, seed 20261124. Splitting by
sequence would leak: a model that saw gene X in one species is helped on gene X in any other species.

Reads : data/processed/corpus_families.csv, data/interim/corpus_genes.csv, config/species_final.csv
Writes: data/processed/split.csv          (HOG, split)
        config/species_roles.csv          (key, role: train / heldout)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
HELDOUT = ["yeast", "pombe", "honeybee", "tomato"]          # DECISIONS 12


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--val-frac", type=float, default=0.20)
    ap.add_argument("--seed", type=int, default=20261124)
    args = ap.parse_args()

    fams = sorted(pd.read_csv(ROOT / "data" / "processed" / "corpus_families.csv")["HOG"])
    order = np.random.default_rng(args.seed).permutation(len(fams))
    n_val = round(args.val_frac * len(fams))
    split = pd.DataFrame({"HOG": fams, "split": "train"})
    split.loc[order[:n_val], "split"] = "validation"
    split.to_csv(ROOT / "data" / "processed" / "split.csv", index=False)

    species = pd.read_csv(ROOT / "config" / "species_final.csv")["key"].tolist()
    roles = pd.DataFrame({"key": species, "role": ["heldout" if s in HELDOUT else "train" for s in species]})
    roles.to_csv(ROOT / "config" / "species_roles.csv", index=False)

    genes = pd.read_csv(ROOT / "data" / "interim" / "corpus_genes.csv").merge(split, on="HOG")
    genes = genes.merge(roles, on="key")
    table = genes.pivot_table(index=["role", "key"], columns="split", values="id", aggfunc="count").fillna(0)
    table["train_nt"] = genes[genes["split"] == "train"].groupby(["role", "key"])["cds_len"].sum()
    print(f"{len(fams)} families: {len(fams) - n_val} train, {n_val} validation (seed {args.seed})")
    print("\nsequences per species (training uses only role=train rows of the train column):")
    print(table.astype(int).to_string())
    used = genes[(genes["role"] == "train") & (genes["split"] == "train")]
    print(f"\ntraining set: {len(used)} sequences, {used['cds_len'].sum() / 1e6:.2f} Mnt, "
          f"{used['key'].nunique()} species")
    print("written: data/processed/split.csv, config/species_roles.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
