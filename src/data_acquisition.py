"""
data_acquisition.py (v2) -- block 2b of the cytochrome c layer-probing project.

Reads a pool of candidate species from config/species_pool.csv, pulls every
valid cytochrome c CDS NCBI RefSeq has for each of them, and picks one record
per species with a written rule. Outputs under data/raw/pool/:
  manifest.csv, cytochrome_c_{cds,protein}.fasta   the selected record per species
  all_genes.csv, all_genes_{cds,protein}.fasta     one representative per GENE, for
                                                   every species, selected or not
                                                   (needed for sensitivity analyses)
  acquisition_failures.csv                         only if something failed

Usage (from anywhere; paths are anchored to the project root):
    python src/data_acquisition.py --email you@example.com
    python src/data_acquisition.py --email you@example.com --only mouse zebrafish

Selection rule (fixed before any downstream analysis):
  1. Within a gene: prefer a curated record (NM_) over a predicted model (XM_),
     then the longest protein isoform, then the lowest accession.
  2. Across genes of the same species (paralogs): keep the gene whose protein is
     most identical to the human CYCS protein. This is a one-sided best-hit call,
     NOT a proof of orthology: it can favour a paralog that happens to be closer
     to human. So whenever a species has more than one valid gene, it is flagged
     in qc_flags and must be checked by hand (Ensembl Compara / OrthoDB).
  3. Human is processed first; its own pick is the gene named CYCS.

Exit codes: 0 = all good, 1 = QC flags to review, 2 = some species failed
(outputs for the others are still written; a human failure aborts everything).

Requires biopython >= 1.80 (for gc_fraction).
"""
from __future__ import annotations

import argparse
import logging
import sys
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from io import StringIO
from pathlib import Path
from statistics import median

import Bio
import pandas as pd
from Bio import Entrez, SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction

log = logging.getLogger("acq")

ROOT = Path(__file__).resolve().parents[1]   # so paths do not depend on the cwd

# NCBI allows 3 requests/s without an API key and 10/s with one. We stay a bit
# under both limits: a temporary IP ban costs more time than the sleeps do.
PAUSE = 0.34

SELECTION_RULE = ("per gene: curated NM_ over predicted XM_, then longest isoform; "
                  "across genes: highest identity to human CYCS (flagged if >1 gene)")

# Searched for every species on top of the symbols in the pool file: vertebrate
# annotations usually reuse the human symbol, so it is a cheap extra net.
DEFAULT_SYMBOLS = ("CYCS",)


# ---------------------------------------------------------------- configuration
@dataclass(frozen=True)
class Target:
    key: str
    group: str       # plant | animal | human | fungus
    organism: str
    genes: tuple     # optional symbols to search for, in addition to the title search


def load_pool(path: Path, only: list[str] | None = None) -> list[Target]:
    df = pd.read_csv(path, dtype=str).fillna("")
    targets = [Target(r.key, r.group, r.organism,
                      tuple(s.strip() for s in r.symbols.split(";") if s.strip()))
               for r in df.itertuples()]
    if only:
        targets = [t for t in targets if t.key in only or t.group == "human"]
    if not any(t.group == "human" for t in targets):
        raise SystemExit("The pool needs a human row: it is the reference for the orthology call.")
    targets.sort(key=lambda t: t.group != "human")   # human first
    return targets


# Words that mean "this is a cytochrome c *something*, not cytochrome c itself".
# Without this, a plain substring match on "cytochrome c" happily accepts
# the oxidase subunits, complex III protein c1, and algal/bacterial c6 types.
BAD_PRODUCT_WORDS = ("oxidase", "reductase", "peroxidase", "cytochrome c1",
                     "biogenesis", "heme lyase", "cytochrome c6", "cytochrome c5",
                     "cytochrome c2", "c-type", "cytochrome c family")


@dataclass(frozen=True)
class QCConfig:
    # Mature cyt c is ~104 aa in animals and a few residues longer in plants.
    # 90-130 leaves room for both and still excludes unrelated proteins.
    min_aa: int = 90
    max_aa: int = 130
    # CDS lengths should sit close together; 15% around the median is generous.
    max_len_dev: float = 0.15
    # Below this identity to the human protein we suspect a paralog or a
    # mis-annotation rather than a true ortholog. First guess; with a pool that
    # includes yeast and algae it may need revisiting once we see real numbers.
    min_identity: float = 0.45


# ---------------------------------------------------------------- Entrez access
def _entrez_call(fn, *args, retries: int = 3, **kw):
    """Run an Entrez call with retries. NCBI times out more often than you'd hope."""
    for attempt in range(1, retries + 1):
        try:
            with fn(*args, **kw) as handle:
                # GenBank flat files come back as plain text; esearch as XML.
                out = handle.read() if kw.get("rettype") == "gb" else Entrez.read(handle)
            time.sleep(PAUSE)
            return out
        except Exception as exc:  # network errors, HTTP 429, truncated XML...
            log.warning("Entrez failed (%d/%d): %s", attempt, retries, exc)
            time.sleep(2 * attempt)
    raise RuntimeError("Entrez unreachable after several attempts")


def search_refseq(organism: str, gene: str, retmax: int = 5) -> list[str]:
    # refseq[filter] returns BOTH curated records (NM_) and predicted models
    # (XM_); the first live run showed XM_ records coming through. We keep both
    # (many non-model species only have XM_), record the type in the manifest,
    # and prefer NM_ when both exist. local_qc() still checks start/stop/frame.
    term = (f'"{organism}"[Organism] AND "{gene}"[Gene] '
            f'AND refseq[filter] AND biomol_mrna[prop]')
    return _entrez_call(Entrez.esearch, db="nuccore", term=term, retmax=retmax)["IdList"]


def search_by_title(organism: str, retmax: int = 40) -> list[str]:
    # The first live run showed that a plain "cytochrome c" title query is
    # swamped by oxidase subunits and assembly factors: 19 of 20 hits were
    # junk, and for human and zebrafish the real gene was not even in the top
    # 20. Hence the NOT clauses and the larger retmax. (Untested query syntax:
    # if mouse no longer finds Cycs by title, revert the NOT clauses.)
    # local_qc() remains the real filter; this only keeps junk off the list.
    # Paralogs (testis-specific copies...) should still come through: we
    # would rather see and flag them than never know they exist.
    term = (f'"{organism}"[Organism] AND "cytochrome c"[Title] '
            f'NOT oxidase[Title] NOT assembly[Title] NOT biogenesis[Title] '
            f'NOT "cytochrome c1"[Title] NOT "heme lyase"[Title] '
            f'AND refseq[filter] AND biomol_mrna[prop]')
    return _entrez_call(Entrez.esearch, db="nuccore", term=term, retmax=retmax)["IdList"]


def fetch_genbank(uid: str) -> SeqRecord:
    txt = _entrez_call(Entrez.efetch, db="nuccore", id=uid, rettype="gb", retmode="text")
    return SeqIO.read(StringIO(txt), "genbank")


# ---------------------------------------------------------------- per-sequence QC
def extract_cds(rec: SeqRecord) -> tuple[str, str, str]:
    """Return (CDS nucleotides, GenBank's own translation, product name).

    We take the CDS feature rather than the whole mRNA so UTRs, which differ
    wildly in length between kingdoms, never leak into the length comparison.
    """
    cds = [f for f in rec.features if f.type == "CDS"]
    if len(cds) != 1:
        # Cyt c should have exactly one. If not, skip rather than guess.
        raise ValueError(f"{len(cds)} CDS features (expected 1)")
    f = cds[0]
    nt = str(f.extract(rec.seq)).upper()
    return nt, f.qualifiers.get("translation", [""])[0], f.qualifiers.get("product", [""])[0]


def gene_symbol(rec: SeqRecord) -> str:
    """Gene symbol as annotated on the record, '' if absent."""
    for ftype in ("CDS", "gene"):
        for f in rec.features:
            if f.type == ftype and f.qualifiers.get("gene"):
                return f.qualifiers["gene"][0]
    return ""


def local_qc(nt: str, prot_annot: str, product: str, cfg: QCConfig) -> list[str]:
    issues = []
    prod = product.lower()
    if "cytochrome c" not in prod or any(w in prod for w in BAD_PRODUCT_WORDS):
        issues.append(f"unexpected product: '{product}'")
    if set(nt) - set("ACGT"):
        issues.append("ambiguous bases")
    if len(nt) % 3:
        issues.append("length not a multiple of 3")
    if not nt.startswith("ATG"):
        issues.append("no ATG start")
    prot = str(Seq(nt).translate(table=1))   # nuclear gene: standard code
    if not prot.endswith("*"):
        issues.append("no terminal stop")
    prot = prot.rstrip("*")
    if "*" in prot:
        issues.append("internal stop codon")
    # Our own translation must agree with the curators' one; if not, the
    # reading frame or the feature boundaries are not what we think.
    if prot_annot and prot != prot_annot:
        issues.append("translation differs from GenBank /translation")
    if not cfg.min_aa <= len(prot) <= cfg.max_aa:
        issues.append(f"protein length out of range ({len(prot)} aa)")
    return issues


def gc3(nt: str) -> float:
    # GC at third codon positions. Mostly synonymous, so it tracks codon usage
    # rather than the protein. This is the confound we will have to control for.
    return gc_fraction(nt[2::3])


# ---------------------------------------------------------------- identity helper
_ALIGNER = PairwiseAligner(mode="global",
                           substitution_matrix=substitution_matrices.load("BLOSUM62"),
                           open_gap_score=-10.0, extend_gap_score=-0.5)


def protein_identity(a: str, b: str) -> float:
    """Identity over a global alignment, divided by the shorter sequence.

    Careful: 1.0 only means the shorter sequence is contained in the longer
    one, not that the two proteins are the same. Only a sanity check, not a
    distance for the analysis.
    """
    aln = _ALIGNER.align(a, b)[0]
    matches = sum(a[i] == b[j]
                  for (s1, e1), (s2, e2) in zip(*aln.aligned)
                  for i, j in zip(range(s1, e1), range(s2, e2)))
    return matches / min(len(a), len(b))


# ---------------------------------------------------------------- acquisition
def gather(t: Target, cfg: QCConfig) -> list[dict]:
    """All records that pass local QC, from every search (symbols + title)."""
    symbols = list(t.genes) + [g for g in DEFAULT_SYMBOLS
                               if g.lower() not in {x.lower() for x in t.genes}]
    searches = [(f"gene {g}", lambda g=g: search_refseq(t.organism, g)) for g in symbols]
    searches.append(("title", lambda: search_by_title(t.organism)))

    seen: set[str] = set()
    valid = []
    for label, run in searches:
        uids = run()
        log.info("%s / %s: candidates %s", t.organism, label, uids)
        for uid in uids:
            if uid in seen:
                continue
            seen.add(uid)
            rec = fetch_genbank(uid)
            try:
                nt, prot_annot, product = extract_cds(rec)
            except ValueError as exc:
                log.info("  %s skipped: %s", rec.id, exc)
                continue
            issues = local_qc(nt, prot_annot, product, cfg)
            if issues:
                log.info("  %s rejected: %s", rec.id, "; ".join(issues))
                continue
            protein = str(Seq(nt).translate(table=1)).rstrip("*")
            gene = gene_symbol(rec)
            log.info("  %s accepted (%s | gene %s | %d aa)", rec.id, product, gene or "?", len(protein))
            valid.append(dict(key=t.key, group=t.group, organism=t.organism, gene=gene,
                              found_by=label, accession=rec.id,
                              record_type=rec.id.split("_")[0],   # NM (curated) / XM (predicted)
                              product=product,
                              cds=nt, protein=protein, n_nt=len(nt), n_aa=len(protein),
                              gc=gc_fraction(nt), gc3=gc3(nt)))
    return valid


def choose(t: Target, valid: list[dict], human_protein: str | None) -> dict:
    """Apply SELECTION_RULE to the valid records of one species."""
    by_gene: dict[str, list[dict]] = {}
    for v in valid:
        # a record with no gene symbol is never merged with another one
        by_gene.setdefault(v["gene"] or f"unnamed:{v['accession']}", []).append(v)

    reps = []
    for recs in by_gene.values():
        recs.sort(key=lambda v: (v["record_type"] != "NM", -v["n_aa"], v["accession"]))  # rule 1
        rep = dict(recs[0])
        rep["alt_accessions"] = ",".join(r["accession"] for r in recs[1:])
        reps.append(rep)

    if t.group == "human":                                        # rule 3
        reps.sort(key=lambda r: (r["gene"].upper() != "CYCS", -r["n_aa"], r["accession"]))
        human_protein = reps[0]["protein"]
        for r in reps:
            r["identity_ref"] = protein_identity(r["protein"], human_protein)
    else:                                                         # rule 2
        for r in reps:
            r["identity_ref"] = protein_identity(r["protein"], human_protein)
        reps.sort(key=lambda r: (-r["identity_ref"], -r["n_aa"], r["accession"]))

    all_genes = [dict(r) for r in reps]    # copies: taken before best gets extra fields
    best = reps[0]
    best["_all_genes"] = all_genes
    best["n_valid_candidates"] = len(valid)
    best["n_genes"] = len(reps)
    best["other_genes"] = ";".join(f"{r['gene'] or '?'}:{r['accession']}:{r['identity_ref']:.2f}"
                                   for r in reps[1:])
    best["selection_rule"] = SELECTION_RULE
    if len(reps) > 1:
        log.warning("%s: %d genes pass QC; kept %s (%s). Others: %s. CHECK ORTHOLOGY.",
                    t.key, len(reps), best["gene"] or "?", best["accession"], best["other_genes"])
    return best


def acquire(t: Target, cfg: QCConfig, human_protein: str | None) -> dict:
    valid = gather(t, cfg)
    if not valid:
        raise RuntimeError(f"No valid sequence found for {t.organism}")
    return choose(t, valid, human_protein)


# ---------------------------------------------------------------- cross-sequence QC
def cross_qc(rows: list[dict], cfg: QCConfig) -> list[dict]:
    med = median(r["n_nt"] for r in rows)
    human_prot = next(r for r in rows if r["group"] == "human")["protein"]
    seen: dict[str, str] = {}
    for r in rows:
        flags = []
        if abs(r["n_nt"] / med - 1) > cfg.max_len_dev:
            flags.append(f"CDS length >{cfg.max_len_dev:.0%} from median")
        r["identity_vs_human"] = (1.0 if r["group"] == "human"
                                  else protein_identity(r["protein"], human_prot))
        if r["identity_vs_human"] < cfg.min_identity:
            flags.append("low identity to human: possible paralog or wrong gene")
        if r["n_genes"] > 1:
            flags.append(f"{r['n_genes']} genes pass QC (others: {r['other_genes']}); check orthology")
        if r["cds"] in seen:   # same CDS twice would make a distance of exactly 0
            flags.append(f"CDS identical to {seen[r['cds']]}")
        seen[r["cds"]] = r["key"]
        r["qc_flags"] = "; ".join(flags)
        r["qc_passed"] = not flags
    return rows


# ---------------------------------------------------------------- outputs
def write_outputs(rows: list[dict], failed: list[tuple], out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    for kind in ("cds", "protein"):
        recs = [SeqRecord(Seq(r[kind]), id=f"{r['key']}|{r['accession']}",
                          description=f"{r['organism']} {r['gene']} group={r['group']}")
                for r in rows]
        SeqIO.write(recs, out / f"cytochrome_c_{kind}.fasta", "fasta")

    # One line per gene per species, selected or not. Without this, any later
    # change of selection rule would mean downloading everything again.
    cand = []
    for r in rows:
        for g in r["_all_genes"]:
            cand.append(dict(g, selected=(g["accession"] == r["accession"])))
    for kind in ("cds", "protein"):
        recs = [SeqRecord(Seq(g[kind]), id=f"{g['key']}|{g['gene'] or 'unnamed'}|{g['accession']}",
                          description=f"{g['organism']} selected={g['selected']}")
                for g in cand]
        SeqIO.write(recs, out / f"all_genes_{kind}.fasta", "fasta")
    keep = ["key", "group", "organism", "gene", "accession", "record_type", "n_aa", "n_nt",
            "gc", "gc3", "identity_ref", "alt_accessions", "selected"]
    pd.DataFrame(cand)[keep].to_csv(out / "all_genes.csv", index=False)

    df = pd.DataFrame([{k: v for k, v in r.items() if k not in ("cds", "protein", "_all_genes")}
                       for r in rows])
    # Provenance: enough to rerun and explain any difference later.
    df["retrieved_utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    df["biopython"] = Bio.__version__
    df.to_csv(out / "manifest.csv", index=False)
    if failed:
        pd.DataFrame(failed, columns=["key", "reason"]).to_csv(
            out / "acquisition_failures.csv", index=False)
    print(df[["key", "gene", "accession", "record_type", "n_aa", "gc3",
              "identity_vs_human", "n_genes", "qc_passed"]].round(3).to_string(index=False))
    for _, r in df[df["qc_flags"] != ""].iterrows():
        print(f"  [{r['key']}] {r['qc_flags']}")


def main() -> int:
    global PAUSE
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--email", required=True, help="NCBI wants a contact address")
    ap.add_argument("--api-key", default=None)
    ap.add_argument("--pool", type=Path, default=ROOT / "config" / "species_pool.csv")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "raw" / "pool")
    ap.add_argument("--only", nargs="+", default=None, help="restrict to these species keys")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    Entrez.email, Entrez.api_key = args.email, args.api_key
    if args.api_key:
        PAUSE = 0.11

    cfg = QCConfig()
    rows, failed, human_protein = [], [], None
    for t in load_pool(args.pool, args.only):
        try:
            row = acquire(t, cfg, human_protein)
        except RuntimeError as exc:
            log.error("%s", exc)
            if t.group == "human":
                print("Human reference failed: cannot continue.")
                return 2
            failed.append((t.key, str(exc)))
            continue
        if t.group == "human":
            human_protein = row["protein"]
        rows.append(row)

    rows = cross_qc(rows, cfg)
    write_outputs(rows, failed, args.out)
    if failed:
        print("Failed:", ", ".join(k for k, _ in failed))
        return 2
    return 0 if all(r["qc_passed"] for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
