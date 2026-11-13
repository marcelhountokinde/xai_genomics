"""
data_acquisition.py -- block 1 of the cytochrome c layer-probing project.

Pulls the annotated CDS of cytochrome c for our five species from NCBI RefSeq,
checks that the sequences are comparable, and writes FASTA files plus a
manifest.csv recording what we got and when. We deliberately do not align
anything here; we only check that nothing is obviously wrong.

Usage:
    python data_acquisition.py --email you@example.com [--api-key KEY]

Exit codes: 0 = all good, 1 = cross-sequence QC flagged something,
2 = at least one species could not be acquired (nothing is written).

Selection rule (fixed before any downstream analysis, see acquire()):
when several valid records exist for the same gene symbol, keep the longest
protein isoform, ties broken by lowest accession. The others are kept in the
manifest (alt_accessions) so we can rerun the analysis as a sensitivity check.

Status: first live run showed that "first valid record wins" picked the
102 aa Arabidopsis isoform over the 114 aa one purely because of the order
esearch returned them. Hence the explicit rule above.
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

# NCBI allows 3 requests/s without an API key and 10/s with one. We stay a bit
# under both limits: a temporary IP ban costs more time than the sleeps do.
PAUSE = 0.34

SELECTION_RULE = "longest protein isoform per gene; ties -> lowest accession"


# ---------------------------------------------------------------- configuration
@dataclass(frozen=True)
class Target:
    key: str
    group: str       # plant | animal | human
    organism: str
    genes: tuple     # candidate symbols, tried in order


# Symbols are from memory of the annotations: check each one on NCBI Gene
# before trusting the output. Drosophila has two cyt c genes, Cyt-c-p
# (somatic, the one we want) and Cyt-c-d (testis-biased). Arabidopsis also has
# two (CYTC-1, CYTC-2); which paralog we end up with is a real scientific
# choice, settled properly in block 2 (orthology), not here.
# Teleosts went through an extra whole-genome duplication, so zebrafish
# may carry two cyt c copies (cycsa/cycsb). The live run only validated cycsb.
TARGETS = (
    Target("arabidopsis", "plant",  "Arabidopsis thaliana",    ("CYTC-1", "CYTC-2")),
    Target("drosophila",  "animal", "Drosophila melanogaster", ("Cyt-c-p",)),
    Target("zebrafish",   "animal", "Danio rerio",             ("cycs", "cycsa", "cycsb")),
    Target("mouse",       "animal", "Mus musculus",            ("Cycs",)),
    Target("human",       "human",  "Homo sapiens",            ("CYCS",)),
)

# Words that mean "this is a cytochrome c *something*, not cytochrome c itself".
# Without this, a plain substring match on "cytochrome c" happily accepts
# the oxidase subunits and the complex III protein c1.
BAD_PRODUCT_WORDS = ("oxidase", "reductase", "peroxidase", "cytochrome c1",
                     "biogenesis", "heme lyase")


@dataclass(frozen=True)
class QCConfig:
    # Mature cyt c is ~104 aa in animals and a few residues longer in plants.
    # 90-130 leaves room for both and still excludes unrelated proteins.
    min_aa: int = 90
    max_aa: int = 130
    # CDS lengths should sit close together; 15% around the median is generous.
    max_len_dev: float = 0.15
    # Below this identity to the human protein we suspect a paralog or a
    # mis-annotation rather than a true ortholog. Threshold is a first guess;
    # revisit once we have the real numbers.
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
    # refseq[filter] keeps curated NM_ records. We skip predicted XM_ models on
    # purpose: a gene-finder's guess at the start codon would silently shift
    # every k-mer downstream.
    term = (f'"{organism}"[Organism] AND "{gene}"[Gene] '
            f'AND refseq[filter] AND biomol_mrna[prop]')
    return _entrez_call(Entrez.esearch, db="nuccore", term=term, retmax=retmax)["IdList"]


def search_by_title(organism: str, retmax: int = 10) -> list[str]:
    # Fallback when the gene symbol is wrong or the [Gene] field misbehaves.
    # Looser on purpose: local_qc() throws out oxidases, c1, lyases, etc.
    # Caveat: results can belong to different genes, so the isoform rule in
    # acquire() is only meaningful for the symbol searches.
    term = (f'"{organism}"[Organism] AND cytochrome c[Title] '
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


def acquire(t: Target, cfg: QCConfig) -> dict:
    """Return the selected record of the first search that yields a valid one.

    Every rejection is logged so the choice is auditable. When several
    records pass QC in the same search, SELECTION_RULE decides, and the rest
    are recorded in alt_accessions with a warning.
    """
    # Symbol searches first (precise), title search last (loose).
    searches = [(f"gene {g}", lambda g=g: search_refseq(t.organism, g)) for g in t.genes]
    searches.append(("title fallback", lambda: search_by_title(t.organism)))

    for label, run in searches:
        uids = run()
        log.info("%s / %s: candidates %s", t.organism, label, uids)
        valid = []
        for uid in uids:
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
            log.info("  %s accepted (%s, %d aa)", rec.id, product, len(protein))
            valid.append(dict(key=t.key, group=t.group, organism=t.organism, gene=label,
                              accession=rec.id, product=product, cds=nt, protein=protein,
                              n_nt=len(nt), n_aa=len(protein),
                              gc=gc_fraction(nt), gc3=gc3(nt)))
        if valid:
            # Selection rule, fixed before looking at any downstream result.
            # It must not depend on the phylogeny we are about to test against,
            # otherwise picking the isoform that "works" would bias the correlation.
            valid.sort(key=lambda v: (-v["n_aa"], v["accession"]))
            best = valid[0]
            best["n_valid_candidates"] = len(valid)
            best["alt_accessions"] = ",".join(v["accession"] for v in valid[1:])
            best["selection_rule"] = SELECTION_RULE
            if len(valid) > 1:
                log.warning("%s: %d valid records (%s); kept %s (%d aa). Alternates: %s",
                            t.key, len(valid), label, best["accession"], best["n_aa"],
                            best["alt_accessions"])
            return best
    raise RuntimeError(f"No valid sequence found for {t.organism}")


# ---------------------------------------------------------------- cross-sequence QC
_ALIGNER = PairwiseAligner(mode="global",
                           substitution_matrix=substitution_matrices.load("BLOSUM62"),
                           open_gap_score=-10.0, extend_gap_score=-0.5)


def protein_identity(a: str, b: str) -> float:
    """Identity over a global alignment, divided by the shorter sequence.

    Only used as a sanity check against paralogs, not as a distance for the
    analysis. The real distance matrices come in block 2.
    """
    aln = _ALIGNER.align(a, b)[0]
    matches = sum(a[i] == b[j]
                  for (s1, e1), (s2, e2) in zip(*aln.aligned)
                  for i, j in zip(range(s1, e1), range(s2, e2)))
    return matches / min(len(a), len(b))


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
            flags.append("low identity to human: possible paralog")
        if r["cds"] in seen:   # same CDS twice would make a distance of exactly 0
            flags.append(f"CDS identical to {seen[r['cds']]}")
        seen[r["cds"]] = r["key"]
        r["qc_flags"] = "; ".join(flags)
        r["qc_passed"] = not flags
    return rows


# ---------------------------------------------------------------- outputs
def write_outputs(rows: list[dict], out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    for kind in ("cds", "protein"):
        recs = [SeqRecord(Seq(r[kind]), id=f"{r['key']}|{r['accession']}",
                          description=f"{r['organism']} {r['gene']} group={r['group']}")
                for r in rows]
        SeqIO.write(recs, out / f"cytochrome_c_{kind}.fasta", "fasta")

    df = pd.DataFrame([{k: v for k, v in r.items() if k not in ("cds", "protein")}
                       for r in rows])
    # Provenance: enough to rerun and explain any difference later.
    df["retrieved_utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    df["biopython"] = Bio.__version__
    df.to_csv(out / "manifest.csv", index=False)
    print(df[["key", "accession", "n_nt", "n_aa", "gc", "gc3", "identity_vs_human",
              "n_valid_candidates", "qc_passed", "qc_flags"]].round(3).to_string(index=False))


def main() -> int:
    global PAUSE
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--email", required=True, help="NCBI wants a contact address")
    ap.add_argument("--api-key", default=None)
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1] / "data" / "raw")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    Entrez.email, Entrez.api_key = args.email, args.api_key
    if args.api_key:
        PAUSE = 0.11

    cfg = QCConfig()
    rows, failed = [], []
    for t in TARGETS:
        try:
            rows.append(acquire(t, cfg))
        except RuntimeError as exc:
            log.error("%s", exc)
            failed.append(t.key)
    if failed:   # report everything at once, write nothing partial
        print(f"Acquisition failed for: {', '.join(failed)}")
        return 2

    rows = cross_qc(rows, cfg)
    write_outputs(rows, args.out)
    return 0 if all(r["qc_passed"] for r in rows) else 1   # 1 = look at the flags


if __name__ == "__main__":
    sys.exit(main())
