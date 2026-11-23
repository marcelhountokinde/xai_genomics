"""
select_corpus_families.py -- block 3a-3: which gene families enter the training corpus, and with which copy.

Unit: OrthoFinder families at the root of the species tree, i.e. all genes of the 15 species that descend from
one gene of their last common ancestor. OrthoFinder 3 writes them in Orthogroups/Orthogroups.tsv (older versions
called this file N0.tsv). The species tree is our TimeTree tree (config/species_tree_rooted.nwk, plants vs
opisthokonts), given to OrthoFinder with -s. Gene trees are all in Resolved_Gene_Trees/Resolved_Gene_Trees.txt;
their IDs need not match the family IDs (a family before rooting may split into several root families), so the
tree of a family is found from its genes. A "tree group" is all root families that share one gene tree.

Rule (DECISIONS.md section 9, fixed before any model result):
  1. the family is present in at least --min-species of the 15 species;
  2. a species may carry several copies (at most --max-copies) only if they come from a duplication inside
     that species: in the family's gene tree its copies must form a group of their own (a split of the tree
     separates them from every other member). Copies from an older duplication would make us compare paralogs
     across species (e.g. human copy A with mouse copy B), so such families are left out;
  3. one copy per species is kept, with the block 1 rule: curated (NP_/YP_) first, then the longest protein,
     then the lowest accession.
Removed before anything else:
  - the cytochrome c family: every root family in the tree group of one of our block 1-2 cytochrome c proteins
    (found by exact protein sequence, so the zebrafish synonymous difference does not matter);
  - the held-out second gene (DECISIONS.md sections 7 and 9): among root families with exactly one gene in each of
    the 15 species and a protein of 90-170 aa everywhere, one is drawn with a fixed seed; its tree group is
    removed. If fewer than 5 families fit, the upper bound is raised just enough to reach 5, blind to identities.

Reads : <results>/Orthogroups/Orthogroups.tsv, <results>/Resolved_Gene_Trees/Resolved_Gene_Trees.txt,
        data/interim/gene_table.csv, data/interim/proteomes/*.faa, data/interim/cds/*.fna,
        data/raw/pool/cytochrome_c_cds.fasta
Writes: data/processed/corpus_families.csv  (one row per kept family; versioned)
        data/processed/corpus_report.csv    (counts per species: absences, copies resolved; versioned)
        data/processed/heldout_second_gene.csv (versioned)
        data/interim/corpus_genes.csv, data/interim/corpus_cds.fna  (one sequence per species and family)
"""
from __future__ import annotations

import argparse
import re
import sys
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_proteomes import isoform_key, read_fasta, write_fasta  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
INTERIM = ROOT / "data" / "interim"
PROC = ROOT / "data" / "processed"


def parse_root_families(path: Path, species: list[str]) -> pd.DataFrame:
    n0 = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    first = n0.columns[0]
    if first not in ("Orthogroup", "HOG"):
        raise SystemExit(f"unexpected first column {first!r} in {path}")
    n0 = n0.rename(columns={first: "HOG"})
    missing = [s for s in species if s not in n0.columns]
    if missing:
        raise SystemExit(f"{path.name} lacks species columns {missing}; columns are {list(n0.columns)[:6]}...")
    for s in species:
        n0[s] = n0[s].map(lambda x: [g.strip() for g in x.split(",") if g.strip()])
    return n0


def leaf_to_id(name: str, ids: set[str]) -> str | None:
    """OrthoFinder may prefix tree leaves with the species name; strip prefixes until a known ID remains."""
    if name in ids:
        return name
    for i, ch in enumerate(name):
        if ch == "_" and name[i + 1:] in ids:
            return name[i + 1:]
    return None


GENE_ID = re.compile(r"([a-z]+__[A-Z]{2}_\d+\.\d+)")


def tree_groups(path: Path) -> dict[str, str]:
    """gene ID -> ID of the gene tree it sits in (first pass over the single tree file, no parsing)."""
    where = {}
    with open(path) as f:
        for line in f:
            if ":" not in line:
                continue
            og, nwk = line.split(":", 1)
            for g in GENE_ID.findall(nwk):
                where[g] = og.strip()
    return where


def read_trees(path: Path, wanted: set[str]) -> dict[str, str]:
    """Newick strings of the wanted gene trees only."""
    out = {}
    with open(path) as f:
        for line in f:
            og, _, nwk = line.partition(":")
            if og.strip() in wanted:
                out[og.strip()] = nwk.strip()
    return out


class TreeIndex:
    """Clusters (leaf sets below each node) of one gene tree, translated to gene IDs."""

    def __init__(self, newick: str, ids: set[str]):
        tree = Phylo.read(StringIO(newick), "newick")
        self.clusters: list[frozenset] = []
        below: dict[int, frozenset] = {}
        for clade in tree.find_clades(order="postorder"):
            if clade.is_terminal():
                gid = leaf_to_id(clade.name or "", ids)
                below[id(clade)] = frozenset([gid]) if gid else frozenset()
            else:
                below[id(clade)] = frozenset().union(*(below[id(c)] for c in clade.clades))
            self.clusters.append(below[id(clade)])

    def is_split(self, group: set[str], members: set[str]) -> bool:
        """True if some edge of the tree, restricted to `members`, separates `group` from the rest."""
        rest = members - group
        for c in self.clusters:
            r = c & members
            if r == group or r == rest:
                return True
        return False


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--results", default="data/interim/proteomes/OrthoFinder/Results_Nov21")
    ap.add_argument("--min-species", type=int, default=13)
    ap.add_argument("--max-copies", type=int, default=3)
    ap.add_argument("--second-gene-seed", type=int, default=20261121)
    ap.add_argument("--second-gene-min-aa", type=int, default=90)
    ap.add_argument("--second-gene-max-aa", type=int, default=170)
    ap.add_argument("--second-gene-min-candidates", type=int, default=5,
                    help="if fewer families fit the bounds, raise the upper bound just enough (DECISIONS 9)")
    args = ap.parse_args()
    res = ROOT / args.results

    genes = pd.read_csv(INTERIM / "gene_table.csv", dtype={"gene_id": str})
    species = list(dict.fromkeys(genes["key"]))
    info = genes.set_index("id")
    ids = set(info.index)
    n0 = parse_root_families(res / "Orthogroups" / "Orthogroups.tsv", species)
    print(f"{len(n0)} root families in Orthogroups.tsv, {len(species)} species")
    tree_file = res / "Resolved_Gene_Trees" / "Resolved_Gene_Trees.txt"
    gene_tree = tree_groups(tree_file)
    def group_of(row) -> str:
        """Tree group of a family: the gene tree of its genes (its own ID if none of them is in a tree)."""
        found = {gene_tree[g] for s in species for g in row[s] if g in gene_tree}
        return found.pop() if len(found) == 1 else (row["HOG"] if not found else "|".join(sorted(found)))
    n0["OG"] = n0.apply(group_of, axis=1)
    split = n0["OG"].str.contains("|", regex=False).sum()
    print(f"{len(set(gene_tree.values()))} gene trees; {split} families spread over several trees "
          f"(kept only if single-copy everywhere)")

    # --- cytochrome c family, located by exact protein sequence ---
    prot = {}
    for s in species:
        prot.update({h: q for h, q in read_fasta(INTERIM / "proteomes" / f"{s}.faa")})
    by_seq: dict[str, list[str]] = {}
    for gid, q in prot.items():
        by_seq.setdefault(q, []).append(gid)
    cytc_ids = set()
    for h, cds in read_fasta(ROOT / "data" / "raw" / "pool" / "cytochrome_c_cds.fasta"):
        if h.split("|")[0] in species:
            aa = str(Seq(cds.upper()).translate(cds=True))
            hits = [g for g in by_seq.get(aa, []) if g.startswith(h.split("|")[0] + "__")]
            cytc_ids.update(hits)
            if not hits:
                print(f"  warning: cytochrome c protein of {h.split('|')[0]} not found in its proteome")
    member_of = {g: row.OG for row in n0.itertuples() for s in species for g in getattr(row, s)}
    cytc_ogs = sorted({member_of[g] for g in cytc_ids if g in member_of})
    print(f"cytochrome c: {len(cytc_ids)} proteins found, in tree group(s) {', '.join(cytc_ogs)}")

    counts = pd.DataFrame({s: n0[s].map(len) for s in species})
    n0["n_species"] = (counts > 0).sum(axis=1)
    n0["max_copies"] = counts.max(axis=1)

    # --- held-out second gene (rule of DECISIONS section 7) ---
    cytc_trees = {t for g in cytc_ogs for t in g.split("|")}
    single_all = n0[(counts == 1).all(axis=1) & ~n0["OG"].map(lambda g: bool(set(g.split("|")) & cytc_trees))]
    lens = single_all.apply(lambda row: [int(info.loc[row[s][0], "aa_len"]) for s in species], axis=1)
    lo, hi, k = args.second_gene_min_aa, args.second_gene_max_aa, args.second_gene_min_candidates
    shortest, longest = lens.map(min), lens.map(max)
    above_lo = longest[shortest >= lo]
    n_fit = int((above_lo <= hi).sum())
    print(f"second gene: {len(single_all)} root families single-copy in all 15; "
          f"{len(above_lo)} with >= {lo} aa everywhere; {n_fit} also <= {hi} aa everywhere")
    if n_fit < k:
        if len(above_lo) < k:
            raise SystemExit(f"fewer than {k} families pass the lower bound; decide in DECISIONS before going on")
        hi = int(sorted(above_lo)[k - 1])
        print(f"  fewer than {k} candidates: upper bound raised to {hi} aa, the smallest giving {k} "
              f"(longest protein of each eligible family, identities not shown: {sorted(above_lo.tolist())[:12]} ...)")
    cands = sorted(single_all.loc[above_lo.index[above_lo <= hi], "HOG"])
    drawn = cands[int(np.random.default_rng(args.second_gene_seed).integers(len(cands)))]
    held = n0[n0["HOG"] == drawn].iloc[0]
    held_rows = [dict(HOG=drawn, OG=held["OG"], key=s, id=held[s][0], gene=info.loc[held[s][0], "gene"],
                      aa_len=info.loc[held[s][0], "aa_len"]) for s in species]
    pd.DataFrame(held_rows).to_csv(PROC / "heldout_second_gene.csv", index=False)
    print(f"  {len(cands)} candidates between {lo} and {hi} aa; drawn with seed {args.second_gene_seed}: "
          f"{drawn} ({held['OG']}), human gene "
          f"{info.loc[held['human'][0], 'gene'] if held['human'] else '-'}")
    excluded_trees = {t for g in list(cytc_ogs) + [held["OG"]] for t in g.split("|")}
    hits_excluded = n0["OG"].map(lambda g: bool(set(g.split("|")) & excluded_trees))

    # --- the corpus rule ---
    steps = {"root families": len(n0)}
    work = n0[~hits_excluded]
    print(f"removed with them: {int(hits_excluded.sum())} root families sharing their gene trees")
    steps["after removing the cytochrome c and held-out tree groups"] = len(work)
    work = work[work["n_species"] >= args.min_species]
    steps[f"present in >= {args.min_species} species"] = len(work)
    work = work[work["max_copies"] <= args.max_copies]
    steps[f"at most {args.max_copies} copies per species"] = len(work)

    needed = {row.OG for row in work.itertuples()
              if any(len(getattr(row, s)) > 1 for s in species) and "|" not in row.OG}
    newick = read_trees(tree_file, needed)
    trees: dict[str, TreeIndex | None] = {}
    kept, fail_split, fail_tree = [], 0, 0
    resolved = {s: 0 for s in species}
    for row in work.itertuples():
        multi = [s for s in species if len(getattr(row, s)) > 1]
        if multi:
            if row.OG not in trees:
                trees[row.OG] = TreeIndex(newick[row.OG], ids) if row.OG in newick else None
            t = trees[row.OG]
            if t is None:
                fail_tree += 1
                continue
            members = {g for s in species for g in getattr(row, s)}
            if not all(t.is_split(set(getattr(row, s)), members) for s in multi):
                fail_split += 1
                continue
            for s in multi:
                resolved[s] += 1
        pick = {}
        for s in species:
            g = getattr(row, s)
            if g:
                recs = [dict(protein_id=info.loc[x, "protein_id"], aa_len=info.loc[x, "aa_len"], id=x) for x in g]
                pick[s] = sorted(recs, key=isoform_key)[0]["id"]
        kept.append(dict(HOG=row.HOG, OG=row.OG, n_species=row.n_species, max_copies=row.max_copies, **pick))
    steps["copies inside a species form their own group (or single copy)"] = len(kept)
    print("\nfiltering steps:")
    for k, v in steps.items():
        print(f"  {v:6d}  {k}")
    print(f"  (left out: {fail_split} with copies from an older duplication, {fail_tree} with no gene tree)")

    fam = pd.DataFrame(kept)
    fam.to_csv(PROC / "corpus_families.csv", index=False)
    report = pd.DataFrame(dict(
        absent=[int(fam[s].isna().sum()) for s in species],
        copies_resolved=[resolved[s] for s in species],
        sequences=[int(fam[s].notna().sum()) for s in species]), index=species)
    report["absent_pct"] = (100 * report["absent"] / len(fam)).round(1)
    report.index.name = "key"
    report.to_csv(PROC / "corpus_report.csv")
    print("\nper species (absent = families without this species):")
    print(report.to_string())

    long = fam.melt(id_vars=["HOG", "OG"], value_vars=species, var_name="key", value_name="id").dropna()
    long = long.merge(genes.drop(columns="key"), on="id", how="left").sort_values(["HOG", "key"])
    long.to_csv(INTERIM / "corpus_genes.csv", index=False)
    cds = {}
    for s in species:
        cds.update({h: q for h, q in read_fasta(INTERIM / "cds" / f"{s}.fna")})
    write_fasta(INTERIM / "corpus_cds.fna", [(f"{r.HOG}|{r.key}|{r.id}", cds[r.id]) for r in long.itertuples()])
    print(f"\n{len(fam)} families, {len(long)} sequences, {long['cds_len'].sum() / 1e6:.2f} Mnt of CDS")
    print("written: data/processed/corpus_families.csv, corpus_report.csv, heldout_second_gene.csv; "
          "data/interim/corpus_genes.csv, corpus_cds.fna")
    return 0


if __name__ == "__main__":
    sys.exit(main())
