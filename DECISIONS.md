# Decision log

Every choice that could change a result, with the reason and the alternative.
Rule: a decision is written here BEFORE its effect on a model result is known.
When a rule is changed after seeing a result, say so in the entry (post hoc).

## 1. Focal gene and core species
- Focal gene: cytochrome c (universal in aerobic eukaryotes, short ~315 nt, many fixed positions).
  Limit: one gene = one evolutionary history; a second gene is held out for a later replication (section 7).
- Core species: human, mouse, zebrafish, Drosophila, Arabidopsis.

## 2. Record and isoform rule (block 1 / 2b)
- Per gene: curated record (NM_) over predicted (XM_), then longest protein isoform, then lowest accession.
- Why: independent of the phylogeny we test against.
- History: the first rule ("first valid record wins") kept a 102 aa Arabidopsis isoform only because of the order
  NCBI listed results. Replaced before any analysis.
- Sensitivity to run later: shorter isoforms, NM_-only records.

## 3. Orthology bands (block 2c-1)
- Genes within 0.05 identity-to-human of the species' best gene = co-orthologs (equally good candidates).
  Genes below that are treated as divergent paralogs and left out.
- Identity moves in steps of 1/105 (~0.0095), so margins under ~0.02 are a coin toss.
- Identical CDS inside a band count once (cow: same locus annotated twice).
- Species composition = mean over the band, with min and max (the copy choice becomes an error bar).
- Margin 0.05 is arbitrary; between 0.03 and 0.07 only yeast changes status.
- The single "main pick" (curated first, then accession order) is neutral on purpose and is used only where one
  sequence is needed (e.g. building chimeras).

## 4. Divergence times (block 2c-2)
- Source: TimeTree species-list export (Newick, adjusted times: robust averages of study times, smoothed so the
  tree is ultrametric; see data/external/SOURCES.md). Divergence = half the tip-to-tip distance.
- Two species (Nematostella, Strongylocentrotus) carry an asterisk: TimeTree used a topologically equivalent
  substitute taxon (see data/external/SOURCES.md). Sensitivity run without them is mandatory.
  Checked 2026-11-21: Nematostella vectensis is replaced by its genus, Nematostella (same node, no effect on
  times). Strongylocentrotus is not in the final 15 species and was not checked.
- Many exact ties (polytomies: no study splits several lineages), so rank statistics have limited resolution.
- Rounding to 6 decimals: before it, results depended on the Python version (3.10 vs 3.12 float sums) and the
  animal rho moved from +0.376 to +0.282. Fixed; results now identical across versions.

### 4.1 Ties in the divergence matrix (decided 2026-11-21, before any model result)
- In the 15 final species: 105 pairs, 13 distinct values.
- Most ties are true: every animal is exactly as far from a plant (1515.8 Mya, 50 pairs) or from a fungus
  (1164.3 Mya, 16 pairs) as any other animal, because the pairs share the same split.
- One tie is an artefact: 17 pairs at 692.17 Mya mix two different splits.
  10 pairs protostome (drosophila, honeybee) vs deuterostome (human, mouse, chicken, zebrafish, ciona);
  7 pairs nematostella vs bilaterians, which split earlier. TimeTree's study estimate for human-nematostella
  is 682 Mya, younger than the split it must precede; the adjusted time raised it to 692 (data/external/SOURCES.md).
- Main analysis: TimeTree adjusted times as they are, ties kept (Spearman uses average ranks).
  Declared limit: rank statistics cannot reward or penalise the model on the order of these two splits.
- Sensitivity analysis: break the artefactual tie with the known branching order only, by adding a tiny
  epsilon (0.001 My) to the 7 nematostella pairs. This states an order, not a date, which is legitimate only
  for rank statistics (Spearman, Mantel on ranks). Never used for value-based statistics (Pearson,
  regressions in million years), where epsilon would act as an invented date.
- To verify in the literature: cnidarians as the sister group of all bilaterians.
- If the conclusions differ between the two analyses, report both.

## 5. Composition screen (block 2c-2)
- Mantel test: Spearman correlation between |difference in GC3| and divergence time, p-value by shuffling species labels.
- Pool of 21 species: all rho +0.051 (p 0.234), animals +0.375 (p 0.055), plants +0.181 (p 0.199).
- Caveat: GC3 of one gene (~105 codons) has sampling noise of about +-0.05.

## 6. Species selection (block 2c-4)
- Initial rule: 15 species; mandatory core; quotas (>=4 plants, >=8 animals incl. human, >=1 fungus);
  Faith phylogenetic diversity >= 95% of best; then lowest composition objective.
- POST HOC changes, made after the first run, for structural reasons and not because of a model result:
  at most 2 fungi (they sit in one polytomy, so each extra one inflated diversity), at least 13 distinct pairwise
  divergence values (the first winner had 11, the lowest possible), diversity threshold relaxed to 90%.
- Finding: with a finer divergence ladder, composition tracks divergence MORE in animals (rho 0.26 -> 0.40-0.49).
  Species choice cannot remove this link; the controls are the codon-harmonised corpus and synonymous recoding.
- The winner of each variant beats >99% of eligible subsets: partly noise from single-gene GC3.
  To re-test with composition measured on hundreds of genes (block 3a).
- Variants run: V2 (objective +0.164), V3 = V2 without the two substituted species (+0.218),
  V2 + chicken (+0.189), V4 = V2 + chicken + maize (+0.202).
  Their scores are nearly tied, so the data do not choose between them; the final choice rests on biological coverage.

### 6.1 Final list: V4 (confirmed)
- Animals (8, human included): human, mouse, chicken, zebrafish, ciona, drosophila, honeybee, nematostella.
- Plants (5): arabidopsis, tomato, soybean, maize, moss.
- Fungi (2): yeast, pombe.
- Not selected: rice, cow, xenopus, urchin, celegans, neurospora. Not acquired: marchantia, chlamydomonas, sponge.
- Command:
  `python src/select_species.py --max-fungi 2 --min-levels 13 --pd-frac 0.90 --mandatory human mouse zebrafish drosophila arabidopsis chicken maize --tag _v4`
- Scores: objective +0.202 (rho_all -0.049, rho_animal +0.454), Faith PD 94.3% of the best PD under these
  constraints, 13 distinct divergence values. 825 eligible subsets; median objective +0.331;
  next five objectives +0.205 to +0.213.
- Why V4: a vertebrate ladder whose largest gap is 235 My (mouse 84 -> chicken 319 Mya from human) instead of
  352 My (mouse -> zebrafish without chicken), and a monocot (maize) among the plants.
  Cost against V2: +0.04 on the objective, which is within the single-gene noise.
- POST HOC: making chicken and maize mandatory was decided after seeing the V2 result, for coverage reasons and
  not because of any model result.
- Weak point: maize has the widest co-ortholog band in GC3 (0.61 to 0.81 across its three copies), so its
  composition is the least certain of the 15. Re-measured genome-wide in block 3a.
- Reproducibility: rerun on Python 3.13 gave identical numbers to the Python 3.10 run.
- Outputs: data/processed/species_selection_v4.csv, selection_top_subsets_v4.csv; copied to config/species_final.csv.

## 7. Scope and plan (decided 2026-11-21, before block 3a and before any model result)
- The scope below was set for time and compute reasons, not because of any result.
- Orthology: OrthoFinder on NCBI RefSeq proteomes, rather than a public ortholog database, because each protein
  must map exactly to its CDS (the model reads nucleotides) and all 15 species must go through one method.
- Compute: data preparation on a local CPU machine; model training on free cloud GPUs (Kaggle), with checkpoints.
- Stage B (causal): at least one well-controlled experiment; more only if time allows.
- Chimeras: kept, reduced in breadth, not in resolution. All fractions from 0% to 100% in 10% steps (few points
  could not tell a gradual shift from an abrupt one between two points), on 2 or 3 animal x plant pairs, with the
  animal x animal chimera as the control for the junction itself. Which end carries the plant part: to decide in
  block 5.
- Second focal gene: no replication analysis planned, but one gene is held out of the training corpus now so that
  replication stays possible without retraining. Selection rule, fixed before looking at any candidate:
  1. a single-copy orthogroup present in all 15 species (OrthoFinder output);
  2. not homologous to cytochrome c;
  3. protein length 90 to 170 aa in every species, so the CDS fits in one 512-nt window like cytochrome c;
  4. among the genes passing 1-3, one drawn at random with a fixed seed (recorded here when drawn),
     so the choice cannot favour a gene expected to give a nice result.
  If no gene passes 1-3, the length bounds are widened, and the change is written here.

## 8. Block 3a-1: genomes and one protein per gene (2026-11-21, before any model result)
- Assemblies: the NCBI reference RefSeq (GCF_) genome of each species; all 15 had exactly one candidate
  (data/raw/genomes/assemblies.csv with annotation names and dates; md5 of every downloaded file in files.csv).
  Annotation providers differ (NCBI RefSeq pipeline for most; FlyBase, SGD, TAIR/Araport; a 2018 NCBI release for
  honeybee): declared limit.
- Only CDS on the nuclear primary assembly are kept: organelle sequences and alternative loci/patches are removed
  (sequence_report.jsonl). Check: mouse, chicken, zebrafish, ciona, drosophila and honeybee each lose exactly 13
  CDS this way, the 13 protein-coding genes of animal mitochondrial DNA.
- CDS flagged partial, pseudo, transl_except or exception are dropped. The exceptions were checked before deciding:
  almost none translate exactly into their RefSeq protein (zebrafish 8842 "annotated by transcript or proteomic
  data", 10 exact; maize 1103, 13; soybean 775, 2; human 2920, 8), because the protein was built from transcripts
  that differ from the genome. Keeping the few exact ones would add under 1% of CDS, only atypical cases (ribosomal
  slippage, trans-splicing), so the strict rule stays. Cost: zebrafish keeps 24,901 of 28,509 annotated genes.
- Sequence QC as in block 1, plus: the standard-code translation of the CDS must equal the RefSeq protein exactly.
- One isoform per gene (GeneID), block 1 rule (curated, then longest, then lowest accession).
- From now on GC and GC3 exclude the stop codon (block 2 values included it; human cytochrome c GC3 0.538 -> 0.543).
- The cytochrome c records of blocks 1-2 occur verbatim in the new annotations for 14 species. Zebrafish differs by
  one synonymous change (codon 68 TAT -> TAC, both Tyr), likely a polymorphism between the fish behind the mRNA
  record and the reference genome. The block 1 record stays the focal sequence. The cytochrome c family is removed
  from training by sequence similarity (block 3a-3), not by identifier.
- Result: 307,391 proteins (one per gene) for OrthoFinder; per-species counts and drop reasons in
  data/processed/proteome_summary.csv.
