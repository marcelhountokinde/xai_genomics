"""
download_genomes.py -- block 3a-1: fetch the RefSeq annotation (proteins and CDS) of the final species.

Two passes, so the assembly choice can be checked before anything large is downloaded:
    python src/download_genomes.py --summary     # one assembly per species -> data/raw/genomes/assemblies.csv
    python src/download_genomes.py --download    # fetch and unpack what assemblies.csv lists (resumable)

Assembly rule: the NCBI reference genome of the species, restricted to RefSeq (GCF_ accessions). Our cytochrome c
records came from RefSeq, and RefSeq annotation pairs every protein with the exact CDS that encodes it, which we
need because the model reads nucleotides. A species with zero or several candidates is not guessed: it is
flagged, and the accession can be forced with --accession key=GCF_xxx (write the reason in DECISIONS.md).

Only annotation products are fetched (protein.faa, cds_from_genomic.fna) plus the reports that trace them.
The genome sequence itself is never downloaded: for maize or human it would be gigabytes we do not use.

Reads : config/species_final.csv, config/species_pool.csv
Writes: data/raw/genomes/assemblies.csv, data/raw/genomes/<key>/*, data/raw/genomes/files.csv
The per-species folders are large and fully reproducible from assemblies.csv, so they are not versioned;
assemblies.csv and files.csv (md5 of every file) are, since they record exactly which data were used.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "genomes"
WANTED = ("protein.faa", "cds_from_genomic.fna", "sequence_report.jsonl", "assembly_data_report.jsonl")


def _norm(key: str) -> str:
    return key.replace("_", "").lower()


def field(d, *path, default=""):
    """Read a nested field whatever its spelling (the CLI and the zip reports use snake_case vs camelCase)."""
    for p in path:
        if not isinstance(d, dict):
            return default
        d = {_norm(k): v for k, v in d.items()}.get(_norm(p))
        if d is None:
            return default
    return d


def run(cmd: list[str]) -> str:
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"command failed: {' '.join(cmd)}\n{res.stderr.strip()}")
    return res.stdout


def species_table() -> pd.DataFrame:
    final = pd.read_csv(ROOT / "config" / "species_final.csv")["key"]
    pool = pd.read_csv(ROOT / "config" / "species_pool.csv").set_index("key")
    return pool.loc[final, ["group", "organism"]].reset_index()


def summarise(organism: str | None = None, accession: str | None = None) -> list[dict]:
    if accession:
        cmd = ["datasets", "summary", "genome", "accession", accession, "--as-json-lines"]
    else:
        cmd = ["datasets", "summary", "genome", "taxon", organism,
               "--reference", "--assembly-source", "RefSeq", "--as-json-lines"]
    out = run(cmd)
    reports = [json.loads(line) for line in out.splitlines() if line.strip()]
    rows = []
    for r in reports:
        rows.append(dict(
            accession=field(r, "accession"),
            organism_reported=field(r, "organism", "organism_name"),
            tax_id=field(r, "organism", "tax_id"),
            assembly_name=field(r, "assembly_info", "assembly_name"),
            assembly_level=field(r, "assembly_info", "assembly_level"),
            refseq_category=field(r, "assembly_info", "refseq_category"),
            annotation_name=field(r, "annotation_info", "name"),
            annotation_date=field(r, "annotation_info", "release_date"),
            annotation_provider=field(r, "annotation_info", "provider"),
            protein_coding_genes=field(r, "annotation_info", "stats", "gene_counts", "protein_coding"),
        ))
    return rows


def do_summary(forced: dict[str, str]) -> int:
    sp = species_table()
    rows, problems = [], []
    for _, s in sp.iterrows():
        cands = summarise(s["organism"])
        if s["key"] in forced:
            listed = [c for c in cands if c["accession"] == forced[s["key"]]]
            cands = listed or [dict(c, note="forced; not in the reference RefSeq listing")
                               for c in summarise(accession=forced[s["key"]])]
        status = "ok" if len(cands) == 1 else ("none" if not cands else f"{len(cands)} candidates")
        if status != "ok":
            problems.append(f"{s['key']} ({s['organism']}): {status}")
        for c in cands or [{}]:
            rows.append({"key": s["key"], "group": s["group"], "organism": s["organism"], "status": status, **c})
        print(f"{s['key']:<13} {status:<13} {(cands[0].get('accession', '-') if cands else '-')}")
    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    if "protein_coding_genes" in df:
        df["protein_coding_genes"] = pd.to_numeric(df["protein_coding_genes"], errors="coerce").astype("Int64")
    df.to_csv(OUT / "assemblies.csv", index=False)
    print(f"\nwritten: {OUT.relative_to(ROOT)}/assemblies.csv")
    cols = ["key", "accession", "assembly_name", "annotation_name", "annotation_date", "protein_coding_genes"]
    print(df[[c for c in cols if c in df.columns]].to_string(index=False))
    if problems:
        print("\nNEEDS A DECISION (not guessed):\n  " + "\n  ".join(problems))
        return 1
    return 0


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def do_download() -> int:
    table = OUT / "assemblies.csv"
    if not table.exists():
        raise SystemExit("run --summary first")
    asm = pd.read_csv(table, dtype=str)
    if (asm["status"] != "ok").any() or asm["key"].duplicated().any():
        raise SystemExit("assemblies.csv still has unresolved species; rerun --summary with --accession")
    records = []
    for _, a in asm.iterrows():
        dest = OUT / a["key"]
        if all((dest / w).exists() for w in WANTED):
            print(f"{a['key']:<13} already there, skipped")
        else:
            print(f"{a['key']:<13} downloading {a['accession']} ...", flush=True)
            dest.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory() as tmp:
                z = Path(tmp) / "pkg.zip"
                run(["datasets", "download", "genome", "accession", a["accession"],
                     "--include", "protein,cds,seq-report", "--filename", str(z), "--no-progressbar"])
                with zipfile.ZipFile(z) as zf:
                    for name in zf.namelist():
                        base = Path(name).name
                        if base in WANTED:
                            with zf.open(name) as src, open(dest / base, "wb") as dst:
                                shutil.copyfileobj(src, dst)
            missing = [w for w in WANTED if not (dest / w).exists()]
            if missing:
                raise SystemExit(f"{a['key']}: package lacks {missing}; the assembly may have no annotation")
        for w in WANTED:
            p = dest / w
            n = sum(1 for line in open(p, "rb") if line.startswith(b">")) if p.suffix in (".faa", ".fna") else ""
            records.append(dict(key=a["key"], accession=a["accession"], file=w,
                                bytes=p.stat().st_size, n_sequences=n, md5=md5(p)))
    files = pd.DataFrame(records)
    files.to_csv(OUT / "files.csv", index=False)
    print(f"\nwritten: {OUT.relative_to(ROOT)}/files.csv")
    print(files[files["file"] != "assembly_data_report.jsonl"]
          .pivot(index="key", columns="file", values="n_sequences").drop(columns="sequence_report.jsonl")
          .to_string())
    print(f"total size: {files['bytes'].sum() / 1e9:.2f} GB")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Block 3a-1: download RefSeq proteins and CDS.")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--summary", action="store_true")
    mode.add_argument("--download", action="store_true")
    ap.add_argument("--accession", nargs="*", default=[], metavar="KEY=GCF_ACC",
                    help="force the assembly of a species when the rule finds zero or several")
    args = ap.parse_args()
    if shutil.which("datasets") is None:
        raise SystemExit("the NCBI 'datasets' command is not on PATH (activate the xai_genomics environment)")
    forced = dict(kv.split("=", 1) for kv in args.accession)
    return do_summary(forced) if args.summary else do_download()


if __name__ == "__main__":
    sys.exit(main())
