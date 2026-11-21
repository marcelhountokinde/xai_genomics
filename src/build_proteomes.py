"""
build_proteomes.py -- block 3a-1b: one clean protein (and its exact CDS) per nuclear gene, per species.

For each species downloaded by download_genomes.py:
  1. Placement filter (from sequence_report.jsonl). A CDS is kept only if it sits on the nuclear genome proper:
     - not on an organelle (mitochondrion, chloroplast/plastid...): organelles use other genetic codes and, in
       plants, their RNA is edited after transcription, so their DNA does not spell their protein;
     - not on an alternative locus or patch (role alt-scaffold, fix-patch, novel-patch): those repeat a region
       of a chromosome and would make one gene look like two copies.
  2. Annotation filter: CDS flagged partial, pseudo, with a translation exception (ribosomal slippage, RNA
     editing, discrepancy...) or a transl_except (e.g. selenocysteine) are dropped. They do not follow the plain
     DNA -> protein rule the model is supposed to see.
  3. Sequence QC (same spirit as block 1): only A/C/G/T, length a multiple of 3, valid start codon, one final
     stop, no internal stop, and the standard-code translation must equal the RefSeq protein exactly.
  4. One isoform per gene (GeneID), with the block 1 rule: curated (NP_) before predicted (XP_), then the
     longest protein, then the lowest accession. Same protein annotated twice on the primary assembly counts once.

It also checks that each cytochrome c CDS of blocks 1-2 occurs verbatim among the species' CDS, since several
annotations are newer than the records we used then.

Reads : data/raw/genomes/assemblies.csv, data/raw/genomes/<key>/{cds_from_genomic.fna, protein.faa,
        sequence_report.jsonl}, data/raw/pool/cytochrome_c_cds.fasta
Writes: data/interim/proteomes/<key>.faa  (OrthoFinder input; IDs "<key>__<protein_id>")
        data/interim/cds/<key>.fna        (the matching CDS, same IDs)
        data/interim/gene_table.csv       (one row per kept gene)
        data/processed/proteome_summary.csv (what was kept and why the rest was dropped; versioned)
"""
from __future__ import annotations

import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "genomes"
INTERIM = ROOT / "data" / "interim"
ORGANELLES = {"mitochondrion", "chloroplast", "plastid", "apicoplast", "chromatophore", "kinetoplast", "cyanelle"}
BAD_ROLES = {"alt-scaffold", "fix-patch", "novel-patch"}
ATTR = re.compile(r"\[(\w+)=([^\]]*)\]")


def read_fasta(path: Path):
    """Yield (header without '>', sequence) pairs."""
    header, chunks = None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:], []
            elif line:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def write_fasta(path: Path, records, width: int = 60) -> None:
    with open(path, "w") as f:
        for rid, seq in records:
            f.write(f">{rid}\n")
            for i in range(0, len(seq), width):
                f.write(seq[i:i + width] + "\n")


def nuclear_sequences(report: Path) -> tuple[set[str], Counter]:
    """Accessions of the sequences that belong to the nuclear primary genome, and why others were left out."""
    keep, why = set(), Counter()
    with open(report) as f:
        for line in f:
            if not line.strip():
                continue
            r = json.loads(line)
            loc = str(r.get("assignedMoleculeLocationType", "")).lower()
            role = str(r.get("role", "")).lower()
            unit = str(r.get("assemblyUnit", "")).lower()
            if loc in ORGANELLES or unit == "non-nuclear":
                why["sequence_organelle"] += 1
            elif role in BAD_ROLES:
                why["sequence_alt_or_patch"] += 1
            else:
                for acc in (r.get("refseqAccession"), r.get("genbankAccession")):
                    if acc:
                        keep.add(acc)
    return keep, why


def qc(cds: str, protein: str | None) -> str:
    """Empty string if the CDS passes, otherwise the reason it fails."""
    if protein is None:
        return "no_protein_record"
    if set(cds) - set("ACGT"):
        return "ambiguous_base"
    if len(cds) % 3:
        return "length_not_multiple_of_3"
    try:
        aa = str(Seq(cds).translate(table=1, cds=True))
    except Exception:  # Biopython raises on bad start, missing stop or internal stop
        return "bad_start_or_stop"
    return "" if aa == protein else "translation_differs"


def isoform_key(rec: dict):
    curated = 0 if rec["protein_id"].startswith(("NP_", "YP_")) else 1
    return (curated, -rec["aa_len"], rec["protein_id"])


def gc_stats(cds: str) -> tuple[float, float]:
    body = cds[:-3]                                          # the stop codon is not part of the protein
    third = body[2::3]
    return ((body.count("G") + body.count("C")) / len(body),
            (third.count("G") + third.count("C")) / len(third))


def build_species(key: str, cytc: dict[str, str]):
    d = RAW / key
    nuclear, why = nuclear_sequences(d / "sequence_report.jsonl")
    proteins = {h.split()[0]: s for h, s in read_fasta(d / "protein.faa")}

    seen_pid: dict[str, str] = {}
    by_gene: dict[str, list[dict]] = defaultdict(list)
    all_cds = set()
    n_cds = 0
    for header, cds in read_fasta(d / "cds_from_genomic.fna"):
        n_cds += 1
        cds = cds.upper()
        all_cds.add(cds)
        seqid = header.split()[0].removeprefix("lcl|").split("_cds_")[0]
        if seqid not in nuclear:
            why["cds_not_nuclear_primary"] += 1
            continue
        attrs = dict(ATTR.findall(header))
        if any(k in attrs for k in ("partial", "pseudo", "exception", "transl_except")):
            why["cds_flagged_" + next(k for k in ("partial", "pseudo", "exception", "transl_except") if k in attrs)] += 1
            continue
        pid = attrs.get("protein_id", "")
        if pid in seen_pid:                                   # same protein placed twice on the primary genome
            why["cds_duplicate_placement" if seen_pid[pid] == cds else "cds_duplicate_conflicting"] += 1
            continue
        seen_pid[pid] = cds
        reason = qc(cds, proteins.get(pid))
        if reason:
            why["qc_" + reason] += 1
            continue
        xref = attrs.get("db_xref", "")
        m = re.search(r"GeneID:(\d+)", xref)
        gene_id = m.group(1) if m else "sym:" + attrs.get("gene", attrs.get("locus_tag", pid))
        why["gene_without_GeneID"] += 0 if m else 1
        by_gene[gene_id].append(dict(protein_id=pid, gene=attrs.get("gene", ""), aa_len=len(proteins[pid]),
                                     cds=cds, protein=proteins[pid]))

    rows, faa, fna = [], [], []
    for gene_id, recs in by_gene.items():
        best = sorted(recs, key=isoform_key)[0]
        rid = f"{key}__{best['protein_id']}"
        gc, gc3 = gc_stats(best["cds"])
        rows.append(dict(key=key, gene_id=gene_id, gene=best["gene"], protein_id=best["protein_id"], id=rid,
                         n_isoforms=len(recs), aa_len=best["aa_len"], cds_len=len(best["cds"]), gc=gc, gc3=gc3))
        faa.append((rid, best["protein"]))
        fna.append((rid, best["cds"]))
    order = sorted(range(len(rows)), key=lambda i: rows[i]["id"])
    write_fasta(INTERIM / "proteomes" / f"{key}.faa", [faa[i] for i in order])
    write_fasta(INTERIM / "cds" / f"{key}.fna", [fna[i] for i in order])

    summary = dict(key=key, cds_records=n_cds, genes_kept=len(rows), **why)
    if key in cytc:
        summary["cytc_cds_found_verbatim"] = cytc[key] in all_cds
    return pd.DataFrame(rows), summary


def main() -> int:
    asm = pd.read_csv(RAW / "assemblies.csv", dtype=str)
    (INTERIM / "proteomes").mkdir(parents=True, exist_ok=True)
    (INTERIM / "cds").mkdir(parents=True, exist_ok=True)
    cytc_path = ROOT / "data" / "raw" / "pool" / "cytochrome_c_cds.fasta"
    cytc = {h.split("|")[0]: s.upper() for h, s in read_fasta(cytc_path)} if cytc_path.exists() else {}

    tables, summaries = [], []
    for key in asm["key"]:
        table, summary = build_species(key, cytc)
        tables.append(table)
        summaries.append(summary)
        print(f"{key:<13} {summary['genes_kept']:>6} genes kept from {summary['cds_records']:>6} CDS", flush=True)

    pd.concat(tables).to_csv(INTERIM / "gene_table.csv", index=False)
    summ = pd.DataFrame(summaries).fillna(0)
    count_cols = [c for c in summ.columns if c not in ("key", "cytc_cds_found_verbatim")]
    summ[count_cols] = summ[count_cols].astype(int)
    out = ROOT / "data" / "processed" / "proteome_summary.csv"
    summ.to_csv(out, index=False)
    print(f"\nwritten: data/interim/proteomes/, data/interim/cds/, data/interim/gene_table.csv, "
          f"{out.relative_to(ROOT)}")
    print("\ndropped, by reason (columns with any count):")
    shown = summ.loc[:, (summ != 0).any() | summ.columns.isin(["key"])].set_index("key")
    print(shown.drop(columns=[c for c in ("cds_records", "genes_kept") if c in shown]).T.to_string())
    if "cytc_cds_found_verbatim" in summ:
        missing = summ.loc[summ["cytc_cds_found_verbatim"] == False, "key"].tolist()  # noqa: E712
        print("\ncytochrome c CDS of blocks 1-2 found verbatim:",
              "all" if not missing else f"NOT for {', '.join(missing)} (check before excluding it from training)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
