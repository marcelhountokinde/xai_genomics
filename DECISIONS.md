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

## 9. Block 3a-2/3a-3: orthology and the corpus rule (2026-11-23, before any model result)
- OrthoFinder 3.2 (DIAMOND 2.2.9 searches, default MSA gene trees: FAMSA + FastTree), 12 threads, run 2026-11-21.
  286,493 genes (93.2%) in 21,048 orthogroups; 1,336 present in all 15 species, only 42 single-copy in all 15.
- Rooting: OrthoFinder's own root (STRIDE) put yeast + pombe as outgroup, i.e. animals closer to plants than to
  fungi, which contradicts the well-established animal-fungus group (opisthokonts). The gene-tree reconciliation
  was rerun from the existing gene trees (-fgt) with our TimeTree tree pruned to the 15 species
  (config/species_tree_rooted.nwk, root between plants and opisthokonts, -s). After rerun: 21,592 root families
  (hierarchical orthogroups), 1,248 present in all 15.
- Why "single-copy in all 15" cannot hold: among families present in all 15, the species with 2+ copies are
  mostly plants (soybean 1212, maize 943, moss 866, arabidopsis 798, tomato 761), then vertebrates (mouse 646,
  human 618, zebrafish 574), fungi least (yeast 234, pombe 176); whole-genome duplications are the likely cause
  (to check in the literature).
- Corpus rule (src/select_corpus_families.py), on root families (all descendants of one gene of the last
  common ancestor of the 15 species; OrthoFinder 3 writes them in Orthogroups/Orthogroups.tsv):
  1. present in at least 13 of the 15 species (absences are often annotation gaps, e.g. zebrafish exceptions);
  2. a species may carry 2 or 3 copies only if, in the family's gene tree, its copies are separated from all other
     members by one split (a duplication inside that species: every copy is equally orthologous to the other
     species). Families whose copies come from an older duplication are left out: picking copies at random there
     could pair human copy A with mouse copy B, two paralogs;
  3. one copy per species, with the block 1 rule (curated, then longest, then lowest accession);
  4. check after selection: absences per species. If one species is absent from far more families than the
     others, it is discussed before the corpus is accepted.
- Removed before the rule: every root family that shares a gene tree with one of our cytochrome c proteins
  (located by exact protein sequence), and likewise for the held-out second gene. Sharing a gene tree means
  the families were one family before rooting, so close relatives go out too, which is the safer side.
- Second gene draw: seed 20261121, among root families single-copy in all 15 with a 90-170 aa protein in every
  species (rule of section 7). The drawn family is recorded in data/processed/heldout_second_gene.csv.
- Cytochrome c check: all 15 of our cytochrome c proteins found, in a single gene tree (OG0001799).
- POST HOC widening of the second-gene bounds (decided after seeing that 0 of the 42 families single-copy in all
  15 fit 90-170 aa in every species, before seeing which genes they are, before any model result): the lower
  bound stays 90 aa; the upper bound is raised to the smallest value giving 5 candidates (the 5th smallest
  longest-protein length among families passing the lower bound); then the same seeded draw. Mechanical and
  blind to gene identity, so the draw stays neutral. The gene may no longer fit one 512-nt window; a later
  replication would then use several windows.
- Second gene drawn (2026-11-23): upper bound raised to 324 aa (5 candidates), seed 20261121 drew OG0005500,
  human gene PIGC (an ER membrane subunit of the first enzyme of GPI-anchor synthesis). Its function played no role
  in the draw. Its gene tree is removed from the corpus.
- Corpus result (2026-11-23): 21,592 root families -> 2,775 present in >= 13 species -> 1,457 with <= 3 copies ->
  1,107 kept (350 left out because their copies come from an older duplication). 15,615 sequences, 26.95 Mnt of
  CDS. Species-specific copies resolved: soybean 852 families, maize 394, moss 313, arabidopsis 246, tomato 152,
  human and mouse 26-27, as expected from a recent soybean genome duplication.
- Absences (check 4): yeast 26.0%, pombe 17.6%, zebrafish 17.5%, ciona 8.1%, chicken 7.0%, all others < 3%.
  Fungi: probably real gene losses; zebrafish: the CDS dropped for annotation exceptions (section 8).
  Accepted, because (a) the two fungi are held out of training, so their absences only shrink their evaluation
  sets (819 and 912 genes, still large); (b) zebrafish keeps 913 sequences against about 1,100 for most species,
  and training will sample windows evenly across species (block 3b), which removes the imbalance at no cost.
  Analyses that need the same genes in all 15 species are restricted to complete families; their number is to be
  reported.
- Known bias (see below) applies to the whole corpus.

## 10. Block 2d and 3a-4: permutation framework and the composition re-test (2026-11-23, before running it)
- src/mantel.py, used by every later analysis: Spearman Mantel test (Pearson correlation of the ranks of the
  pairwise values, average ranks for ties, values rounded before ranking), p-value one-sided by shuffling species
  labels, exact enumeration when n! fits the budget (5 plants: 120), otherwise 9,999 Monte Carlo permutations
  with a fixed seed. Partial Mantel: residuals of ranks after regression on the ranks of the control matrix.
  Checks: statistic equals scipy's Spearman on the upper triangle; exact p equals brute force for n = 5; under no
  relation, p < 0.05 in 4.1% of 1,500 random cases (calibrated).
- 3a-4 design: species GC3 = mean over its corpus genes (each gene weighs the same, so a few long genes do not
  dominate); pooled-codon and whole-proteome values reported for comparison. Mantel |dGC3| vs TimeTree divergence
  on all 15, the 8 animals and the 5 plants; main analysis with TimeTree ties, sensitivity with the epsilon
  tie-break (section 4.1); 95% interval by bootstrap over families (1,000 resamples).
- How it will be read: block 2c-4 chose V4 on single-gene GC3 (objective +0.202, rho_animal +0.454). If the
  corpus-based values are similar, the selection was not driven by single-gene noise; if they differ a lot, the
  selection score was mostly noise, which does not change the species list (chosen for coverage) but must be
  reported. Either way the composition confound is handled by the harmonised arm and partial Mantel, not by the
  species choice.
- Result (2026-11-23). GC3 on the corpus vs on cytochrome c alone: correlation +0.81 across the 15 species, median
  difference 0.057; largest gaps pombe (0.527 -> 0.322), maize (0.702 -> 0.524), drosophila (0.807 -> 0.666), moss
  (0.596 -> 0.477), chicken (0.481 -> 0.563). Several exceed the +-0.05 sampling noise of one gene: a single gene
  also carries its own codon habits (cytochrome c is highly expressed), as anticipated.
  Within-species spread of GC3 across genes is largest in human and chicken (sd 0.157, 0.153), smallest in pombe
  (0.034). Corpus genes are AT-richer at third positions than the whole proteome in several species (honeybee
  0.172 vs 0.315, maize 0.524 vs 0.653): the corpus bias of section 11 is visible in composition too.
- Mantel |dGC3| vs divergence, corpus GC3 (single-gene value in brackets):
  all 15: rho +0.071, p 0.194 (-0.047); animals: +0.430, p 0.054 (+0.454); plants: +0.420, p 0.217, exact
  (+0.400). Epsilon tie-break: all 15 +0.063, p 0.211; animals +0.277, p 0.180.
  Selection objective on the corpus: +0.251 (V4 with cytochrome c: +0.202).
- Reading, as set above: values are close to the single-gene ones, so the species selection was not driven by
  single-gene noise. The composition-divergence link among animals is real in size (+0.43) though only borderline
  in significance with 8 species, and about a third of it comes from the nematostella tie (+0.28 once the tie is
  broken by branching order). No detectable link over all 15 species. The confound stays, and is handled by the
  harmonised arm and partial Mantel. The bootstrap interval is narrow because per-species GC3 is now precise; the
  uncertainty that matters with 8 or 15 species is the species-label permutation (p), not gene sampling.
- The ranking of V4 among all eligible subsets cannot be redone on corpus GC3: the 6 unselected species have no
  genome-wide data. Declared limit.

## 11. Known bias of the corpus (declared)
- Families present from fungi to plants are ancient, conserved, often highly expressed
  genes, like cytochrome c. Good for orthology and for transfer to the focal gene; conclusions may not extend to
  fast-evolving or lineage-specific genes. In such conserved genes, differences between close species sit mostly
  at synonymous sites, which makes the codon-harmonised arm essential.

## 12. Block 3a-5: species held out of training (2026-11-24, before any model result)
- Held out: yeast and pombe (extrapolation: no fungus in training), honeybee and tomato (interpolation: a close
  relative stays in training). Training species (11): human, mouse, chicken, zebrafish, ciona, drosophila,
  nematostella, arabidopsis, soybean, maize, moss.
- Honeybee: a natural experiment. Its closest relative in the set, drosophila (335 Mya), has the opposite
  composition (corpus GC3 0.17 vs 0.67, the largest gap in the set). Composition says "far", phylogeny says
  "near". Drosophila stays in training (original core, better annotation).
- Tomato: maize was considered (largest composition contrast with its nearest training relatives, 0.11-0.14) but
  it is the only monocot, made mandatory in V4 for that reason; holding it out would leave training without any
  monocot. Between soybean and tomato the composition contrast is negligible either way (0.006 vs 0.03); tomato
  keeps two rosids (arabidopsis, soybean) in training and tests placement of an asterid at 124 Mya.
- Expectations, written before any result (each is one line of evidence, not a proof on its own):
  1. tomato lands nearer arabidopsis and soybean than the other species;
  2. honeybee lands nearer drosophila than its composition alone would predict;
  3. the two fungi land nearer the animals (1164 Mya) than the plants (1516 Mya), although their composition
     (corpus GC3 0.32-0.38) is closest to plants (tomato 0.38, arabidopsis 0.41) and ciona (0.37); and the two
     fungi land nearer each other than either does to any training species. A third outcome, fungi in an empty
     region of the representation, is also informative (link with the out-of-distribution question).
- These tests are read together with the harmonised arm, synonymous recoding and partial Mantel: each line has its
  own weakness, and a conclusion is drawn only where they agree.

## 13. Block 3a-6: codon-harmonised arm and train/validation split (2026-11-24, before any model result)
- Harmonised arm, option A (chosen over B = a table averaged over the 11 training species, and C = one fixed codon
  per amino acid): every codon is redrawn uniformly among its synonyms in the standard genetic code, the same table
  for every species. Reasons: neutral (resembles no species' habits), defined by the genetic code alone (does not
  depend on which species are in training), no weighting choice to make. B would also be artificial: it matches
  single-codon frequencies only, not the habits between neighbouring codons (e.g. CpG avoidance across codon
  boundaries), and averages AT-rich and GC-rich species into a species that does not exist. C was rejected because
  the third position would become fully predictable, emptying much of the masked-prediction task.
- Details: the first codon is kept as it is (the start; ATG in nearly all CDS); the stop codon is redrawn among
  TAA, TAG, TGA. Codons are redrawn at every epoch (fixed seed per epoch, so runs are reproducible), so the model
  cannot memorise one random spelling per gene. Every harmonised CDS must translate into exactly the same protein.
- Known cost: harmonised DNA has statistics no real genome has (e.g. more CpG than vertebrates). Differences
  between the two arms may partly reflect "harmonised DNA looks different", not only "no species habits"; to keep
  in mind when comparing arms.
- Check before training (src/harmonize.py): GC3 per species, natural vs one harmonised draw vs the expected
  harmonised GC3 (the average over all possible draws, a function of the protein only, verified by simulation),
  and the Mantel test of expected harmonised |dGC3| vs divergence. Expectation: the spread of species GC3 (0.17 to
  0.67 naturally) collapses to a narrow band; what remains comes from amino-acid composition, i.e. from the
  proteins, which is allowed. Spearman uses ranks only, so a tiny spread can still give a sizeable rho: rho is read
  together with the spread, never alone.
- Split: by whole family (every species' copy of a family on the same side), 80% training / 20% validation,
  random with seed 20261124 (src/split_families.py). Splitting by sequence would leak: a model that saw gene X in
  one species is helped on gene X in any other. Validation families serve to monitor training, to train and test
  the probes, and to repeat the phylogeny tests gene by gene. For the 4 held-out species, validation families give
  sequences whose species and gene were both unseen.
- Result of the check (2026-11-24): 15,615 corpus CDS harmonised, protein changed in 0; 2 CDS start with a codon
  other than ATG (kept). Species GC3 spread: natural 0.172-0.666 (sd 0.124), harmonised 0.504-0.512 (sd 0.002),
  expected 0.505-0.511 (sd 0.002): about 60 times smaller. Mantel of expected harmonised |dGC3| vs divergence:
  all 15 +0.128 (p 0.088), animals +0.498 (p 0.035), plants +0.801 (p 0.033, exact). The tiny residual
  differences, fixed by amino-acid composition alone, are still ordered like the phylogeny.
- Split result: 1,107 families -> 886 training, 221 validation. Training set: 9,366 sequences, 16.15 Mnt,
  11 species (per species 1.25 Mnt for zebrafish to 1.57 Mnt for moss; balanced sampling in block 3b).

## 14. Baselines for the probing analyses (block 3c), decided 2026-11-24 before any model result
- Why: section 13 showed that amino-acid composition alone is ordered like the phylogeny (expected harmonised GC3,
  plants rho +0.80). A model that "just counts" letters or amino acids could therefore look phylogenetic. Every
  layer-wise phylogeny result is compared with simple, model-free baselines computed on the same sequences:
  - natural arm: nucleotide composition (GC, GC3), codon usage (61 sense codons), nucleotide k-mer spectra
    (k = 1 to 4);
  - both arms: amino-acid composition (20 frequencies) and dipeptide composition (400);
  - a model with the same architecture and random, untrained weights.
- Reading: a layer shows something beyond counting only if (a) its Mantel correlation with divergence exceeds the
  best baseline's, and (b) the partial Mantel controlling for that baseline's distances stays positive. The layer
  where the model first goes beyond the baselines is a direct measure for the abstraction ladder.
- The held-out species tests (section 12) answer a different question (composition vs phylogeny, generalisation
  to unseen species) and do not replace these baselines.

## 15. Block 3b: model and training (decided 2026-11-24, before any model result)
- Task: self-supervised masked nucleotide prediction (no species, gene or frame label ever given). 15% of
  positions chosen one by one at random; of those, 80% replaced by a mask token, 10% by a random letter, 10% left
  as is (so the model also works on intact DNA, which is what probing will feed it). Loss: cross-entropy on the
  chosen positions only.
- Why single random positions and not codons or spans: masking whole codons would line the gaps up with codon
  boundaries and give the reading frame away for free. Spans placed at random (2, 3 letters, off-frame) would not
  leak the frame and would make the task harder, but they make it much harder to say what context the model had
  for each prediction. The choice is made for interpretability, the purpose of the study; spans are left for
  later work. By chance about 1 in 7 masked letters has a masked neighbour anyway.
- Model: transformer encoder, 8 layers (depth sets the resolution of the abstraction ladder: 4 would squeeze the
  rungs, 16 would be harder to train on 16 Mnt), width 256, 8 heads, feed-forward 1024, pre-layer-norm, rotary
  position encoding (relative distances only: windows start anywhere, so absolute position says nothing about the
  frame, while relative distances let the period of 3 be discovered). One token per nucleotide. About 6.3 M
  parameters.
- Data: 512-nt windows from the CDS of the 11 training species and the 886 training families; each window picks a
  species uniformly (balanced), then a gene with probability proportional to length, then a uniform start.
  Harmonised arm: the codons covering the window are redrawn each epoch (DECISIONS 13).
- Selection of the final model: lowest validation loss (fixed windows from the 221 validation families of the
  training species), checked every epoch; early stop when it has not improved for 10 epochs.
- Seeds: 3 per arm (6 trainings). The untrained model of each seed (step 0) is the random-weights control.
- Checkpoints at steps 0, 250, 500, 1k, 2k, 4k, 8k, 16k, 32k (doubling, since learning is fastest at the start),
  plus the best and the last: they give the order in which notions appear during training (the "time" side of
  the abstraction kinetics), and a safety against memorisation.
- Diagnostic logged during training: validation accuracy at codon positions 1, 2 and 3 separately (the frame is
  known for validation genes); the model never sees it.
- Optimisation: AdamW (betas 0.9/0.98, weight decay 0.01 on weight matrices only), learning rate 5e-4 with 1,000
  warm-up steps then cosine decay to 10%, batch 64 windows, gradient clipping at 1.0, fp16 mixed precision on GPU.
  The schedule length is fixed at the first launch and kept on resume. Standard values for a small BERT-like model,
  not tuned; the first short trial on Kaggle checks that the loss falls.
- Code checks before any real training (src/model.py, data.py, train.py): the genetic code in data.py equals
  Biopython's; harmonised windows never change the protein (500 genes and windows); rotary scores depend only on
  the distance between tokens; padding does not change the outputs at real positions; masking gives 15% of
  positions, split 80/10/10; items are identical for the same (seed, epoch, index) and differ across epochs;
  species are sampled evenly; a run killed after 2 epochs and resumed gives exactly the same learning rates and
  validation losses as an uninterrupted run.
- Training budget (fixed 2026-11-24 after the Kaggle trial, before any real run): at most 60 epochs per run
  (about 30k steps, about 3 h on one Kaggle GPU), patience 10, the same for all 6 runs. Trial of 1,500 steps:
  validation loss 1.2794 -> 1.2259, about 88k tokens/s, 183 s per epoch of 493 steps (31,545 windows); md5 of the
  corpus table on Kaggle equal to the local one (2532d705...). The trial only checks that the code runs and the
  loss falls; it is not a result. With 60 epochs (29,580 steps) the 32k checkpoint is never reached: the last
  doubling checkpoint is 16k, and the end of training is covered by best and last.
- Round 1 (seed 1, Kaggle, 2026-11-24/25): both runs used the full 60 epochs; early stopping never triggered, and
  the validation loss improved by under 0.002 over the last 10 epochs (near convergence at the end of the
  schedule). Natural: validation loss 1.2794 -> 1.1850 (best at epoch 59), accuracy 0.462 (codon positions
  1/2/3: 0.454/0.470/0.463); held-out species 1.1951. Harmonised: 1.3151 -> 1.2455 (best at epoch 55), accuracy
  0.409 (0.418/0.457/0.352); held-out species 1.2442. Train and validation losses stay within 0.004 in both arms
  (no sign of memorisation). The losses of the two arms are not comparable as quality: harmonised DNA has more
  irreducible randomness at third positions by construction.
- Rounds 2 and 3 (seeds 2 and 3, 2026-11-25/26): same behaviour, all 60 epochs used. Best validation loss
  (epoch), accuracy at codon positions 1/2/3, held-out species loss:
  natural s2 1.1860 (58), 0.453/0.469/0.462, 1.1956; natural s3 1.1846 (58), 0.454/0.471/0.464, 1.1947;
  harmonised s2 1.2472 (57), 0.416/0.455/0.353, 1.2459; harmonised s3 1.2469 (55), 0.417/0.456/0.354, 1.2445.
  Across the 3 seeds the best losses span 0.0014 (natural) and 0.0017 (harmonised): performance does not depend on
  the initialisation. Whether the internal representations agree across seeds is a block 3c question.

## 16. Block 3c: from activations to distances between species (decided 2026-11-26, before any analysis of model internals)
- Input: the 221 validation families only (never seen in training, by any model). Each gene is read whole,
  in overlapping 512-nt windows placed deterministically; each nucleotide keeps its state from the window where it
  is farthest from an edge (most context).
- One vector per gene and layer: the mean of the per-nucleotide states (256 numbers) over the whole gene.
  Layers 0 (embedding) to 8. Note: at layer 0 each letter has the same vector wherever it stands, so the mean is
  a fixed function of the nucleotide counts: layer 0 holds overall composition (GC) and nothing positional (not GC3,
  which needs the reading frame). The ladder therefore starts at "counting letters" by construction.
- Secondary variant: three means per gene, one per codon position (the frame is known to us at analysis time, never
  given to the model), concatenated. It shows whether species differences sit at third positions; it is not the main
  analysis because it injects information from outside the model.
- Distance between two species = median, over families, of the distance between their two genes of that family.
  Each family also gives its own species matrix, so every test can be repeated gene by gene.
- Which families: in each test, only the families present in every species of that test, so that every pair of
  species is compared on exactly the same genes. Why: distant species share fewer families (genes are lost over
  time), so letting each pair use its own shared families would tie the family set to the phylogeny being measured.
  Counts among the 221 validation families: 80 complete in all 15 species, 143 in the 8 animals, 212 in the
  5 plants. Cost: fewer and even more conserved families (section 11).
- Sensitivity analysis: all families shared by each pair. Same conclusion in both: robust; different: report both.
- Probes (decided 2026-11-26): linear (multinomial logistic regression on standardised states, L2 penalty chosen
  inside the training folds only). A linear probe can only read what the model has already laid out along straight
  boundaries; a more powerful probe could untangle the information itself, which would flatten the differences
  between layers. Three questions: codon position of each letter (frame), amino acid of the codon each letter
  belongs to (20 + stop), and lineage (animal vs plant, one vector per gene, the mean of the geometry analysis).
  Letter-level probes are trained on the 11 training species and tested on them and, separately, on the 4 held-out
  species. 5-fold cross-validation by family over the 221 validation families (a probe is never tested on families it
  was trained on). About 200,000 letters per layer and checkpoint, the same number per species, fixed seed (storing
  every letter would take about 2.6 TB; the probe test sets keep about 40,000 letters, so sampling noise is near
  +-0.25%, small against gene-to-gene variation, which the fold spread measures). The stop class is rare (about one
  codon per gene) and its estimate is the noisiest. Grid: layers 0-8 x checkpoints 0, 250, 500, 1k, 2k, 4k, 8k, 16k
  and best x 6 models. Reference points: the same probe at layer 0 (one letter alone: the floor), the untrained
  model (step 0), and for amino acids the always-most-frequent answer. Lineage probe: trained on the training
  species, tested on honeybee and tomato; for the fungi (neither class) we report what it answers and how confident
  it is (link with the out-of-distribution question). Probes are correlational: readable does not mean used; that is
  stage B's job.
- One extraction pass per checkpoint gives both the per-gene means (all letters) and the sampled letters with
  their labels; every analysis then runs on the saved files.
- Unsupervised exploration: principal component maps of the per-gene vectors, per layer, labelled exploratory and
  descriptive only. Conclusions come from the tests fixed in advance, never from these pictures.
- Which DNA each model reads (decided 2026-11-26): 2 models x 2 inputs.
  (1) natural model on natural DNA and (2) harmonised model on harmonised DNA: the main analyses, each model reading
  the kind of DNA it was trained on. If both track the tree beyond their baselines, an evolutionary signal exists
  without codon habits (carried by the proteins); if only (1) does, the signal came from codon habits.
  (3) natural model on harmonised DNA: the synonymous-recoding control (section 6), same model, input recoded.
  Its weakness is that the input is unfamiliar to the model, so a collapse could mean confusion rather than reliance
  on codon habits. Confusion is measured directly: masked-letter accuracy at codon positions 1 and 2, which
  recoding barely changes (only 6-codon amino acids, Leu, Arg, Ser, can change their first letter). A collapse
  without confusion, while (2) still tracks the tree, would mean the natural model took the codon-habit shortcut
  although a protein-level signal was available.
  (4) harmonised model on natural DNA: computed (cheap), secondary, no main conclusion drawn from it.
  Harmonised input: one draw with a fixed seed; check that a second draw gives nearly the same distance matrix.
  Baselines are always computed on the same DNA the model reads (with the wrong input the bar is at the wrong height:
  plants, natural GC3 +0.42 vs expected harmonised GC3 +0.80). Probe labels (codon position, amino acid) are the same
  for both inputs, since recoding never changes the protein.
- Extraction details (src/extract.py, decided 2026-11-26 before running it): windows of 512 nt with a stride of
  256. Probe letters: 13,334 per species in all 15 species (200,010), sampled once with seed 20261126 and reused
  for every model, checkpoint and input; folds: validation families shuffled with seed 20261128, fold = rank mod 5.
  Harmonised validation genes: draw 1 seed 20261126, draw 2 seed 20261127 (per gene: the seed plus the corpus row).
  The full checkpoint ladder (0, 250 ... 16k, best) is run for cases 1 and 2; cases 3 and 4 and the second draw at
  the best checkpoint only (they are controls, not kinetics). Second draw: means only. Per-codon-position means are
  stored for checkpoints 0 and best only. For every probed condition, masked-letter accuracy per codon position on
  the fixed validation windows of that input is also recorded (the confusion measure of case 3).
- Code checks (fake corpus, random small models): every nucleotide owned by exactly one window, the one where it
  is farthest from an edge; per-gene means equal a direct window-by-window computation (relative error 4e-4, from
  float16 storage); the layer-0 mean equals composition x embeddings; labels equal the translation of the CDS;
  recoded genes keep the protein; the layer-0 probe equals the "most frequent answer for this letter" rule computed
  from labels alone (codon position 0.341 vs 0.341, amino acid 0.174 vs 0.174); the probe fit matches
  scikit-learn (0.447 vs 0.447); a rerun skips finished conditions.
- Distance between two genes' vectors (decided 2026-12-07, before any geometry result): at each layer, each of the
  256 dimensions is standardised over the genes of the test (mean removed: the part common to all genes goes;
  divided by its standard deviation: a few dimensions with huge values cannot dominate), then cosine distance.
  Sensitivity: centring only, then cosine (standardising gives every dimension a full vote, including dimensions
  that carry mostly noise); standardising, then Euclidean distance. Mantel uses ranks only, so the choice matters only
  if it changes the order of the distances; if the three disagree, all three are reported. A test on planted
  signals (fake genes whose species parts follow the tree) showed that they can disagree: standardising inflates
  near-constant dimensions, centring alone lets one loud dimension dominate.

## 17. Block 3c analysis (src/analyze.py), decided 2026-12-07 before reading any geometry or held-out result
- Only the letter-probe trial on natural_s1 (2026-11-26) had been seen: codon position readable from layer 5,
  amino acid from layer 7. Nothing below was chosen after seeing it.
- Baselines go through the same pipeline as the model: per-gene features of the DNA the model reads (natural or
  harmonised draw 1), per-family distance between two species' genes, median over the same families. One-number
  features (GC, GC3): absolute difference; vector features (codon usage, k-mer spectra k = 1, 2, 3, 4 each, amino-acid
  composition, dipeptides): the same distance as the model in that analysis. Untrained model: the step-0 checkpoint
  of the same seed run on the same input, same layer.
- "Beyond the baselines" at a layer, for one model: Mantel rho above the best of all baselines (highest rho among
  the model-free ones and the untrained model at that layer, same input, same species group and settings), and the
  partial Mantel controlling for that best baseline with p < 0.05. Taking the best baseline makes the bar
  conservative. Reported per seed; an arm is said to go beyond the baselines at a layer only if all 3 seeds do.
- Species groups: all 15, the 8 animals, the 5 plants. Main settings: complete families, standardise + cosine,
  TimeTree ties; p-values (9,999 permutations, exact for plants) and the partial Mantel only for the main settings;
  rho for every sensitivity setting and with the epsilon tie-break. p-values are per test, not corrected: the
  claims are made at the best checkpoint, and the checkpoint ladder is read as a description of the kinetics.
- Held-out placement (DECISIONS 12), on the all-15 matrix: tomato's nearest training species and the ranks of
  arabidopsis and soybean among its 11 distances; honeybee's rank of drosophila, with the model and with GC3 alone
  (expectation 2 holds if the model rank is better, i.e. smaller, than the GC3 rank); each fungus's mean distance to
  the training animals minus that to the training plants (below 0: nearer the animals), its nearest training
  species, and the yeast-pombe distance against the smallest fungus-to-training distance.
- Lineage probe: per-gene vectors, animal vs plant, linear, trained on training species, 5-fold by family with the
  penalty chosen inside the training folds; accuracy on training species, honeybee and tomato (test folds); for the
  fungi, the mean probability "animal", the fraction called animal, and the mean confidence.
- Agreement between seeds: Mantel rho between the species matrices of each pair of seeds (main settings).
  Second harmonised draw: Mantel rho between draw 1 and draw 2 matrices, same model, best checkpoint.
- Probe floors: the always-most-frequent answer, overall and for each letter, computed from the labels alone.
- Code checks (fake corpus): every distance variant equals a hand computation (difference below 1e-13), on
  complete and pairwise family sets; GC3 equals a hand count; amino-acid and dipeptide features are identical for
  natural and harmonised DNA; one permutation test takes about 0.05 s.
- Results (2026-12-07, src/analyze.py on the Kaggle extraction; numbers are means over the 3 seeds unless stated).
  Letter probes (best checkpoint, training species): codon position from the letter floor 0.38 (layer 0) to 0.99
  at layer 5 in both arms; amino acid from the floor 0.19 to 0.97-0.98 at layer 6 and 0.99 at layers 7-8; the same
  on the held-out species (within 0.04). Over training, both readouts appear between steps 1k and 2k (natural arm:
  codon position at layer 8 0.44 at 500 steps, 0.91 at 1k). Order in depth: frame before amino acid.
  Geometry, main settings, best checkpoint: no arm goes beyond the baselines at any layer by the rule above (all 3
  seeds); the closest is the harmonised arm on harmonised DNA, layer 7 (2 of 3 seeds; rho +0.70 vs amino-acid
  composition +0.70, partial +0.23). The best baseline is always protein-level: amino-acid composition (all 15,
  +0.70; plants +0.93) or dipeptides (animals +0.70); nucleotide composition is weak over all 15 (GC3 +0.05).
  Natural model on natural DNA: all 15 +0.29 (layer 0) to +0.38, no gain over the untrained model (+0.35-0.37);
  animals +0.30 to +0.48 (untrained +0.34), plants +0.71 to +0.92 (untrained +0.80). Harmonised model on harmonised
  DNA: all 15 +0.50 to +0.70 (untrained +0.55). Natural model on recoded DNA (case 3): all 15 +0.49 to +0.59,
  higher than on its own DNA. The three distance variants and both family sets give the same picture (within
  about 0.07). Seeds agree (Mantel rho between the seeds' matrices 0.67-1.00 at the best checkpoint, most above 0.85); harmonised draws 1 and 2 agree
  (0.83-0.96).
  Held-out species: tomato's nearest training species is a plant in every arm, layer and seed, already at layer 0
  (not informative about learning). Honeybee, natural model on natural DNA: drosophila is the farthest of the 11
  training species by GC3 (rank 11) and at layer 0; at the best checkpoint its rank is 6.0, 3.3, 4.0, 4.3, 4.7, 6.3,
  8.3 at layers 2-8 (seeds agree in direction), and this appears late in training (rank 10-11 up to 8k steps, 3.0-3.7
  at layers 3-6 at 16k): expectation 2 holds at layers 2-8 by its written criterion (GC3). Fungi, natural model on
  natural DNA: nearer the plants than the animals on average at every layer (expectation 3 not met); harmonised
  model and natural model on recoded DNA: nearer the animals at every layer. Yeast-pombe nearer each other than to
  any training species in at most 3 of 3 seeds, mostly at layers 6-8.
  Lineage probe (natural model, natural DNA): training species 0.75 (layer 0) to 0.94-0.95 (layers 7-8; untrained
  0.79); honeybee 0.97, tomato 0.92 at layer 8; fungi called animal in 78% of genes with confidence 0.91, but the
  untrained model also calls them animal (79%), so this is not attributable to learning. Harmonised DNA: 0.62-0.72,
  barely above the untrained model; tomato mostly called animal. The training species are 7 animals and 4 plants,
  so the probe leans towards "animal" (class balance was not set in advance: a declared limitation).

## 18. POST HOC checks (decided 2026-12-07 after reading the block 3c results, before running them)
- Why: the geometry results showed that the strongest reference is protein-level composition (amino acids,
  dipeptides), not GC3; the held-out expectations (section 12) had been written against GC3 only. And the lineage
  probe is trained on 7 animal and 4 plant species, so it leans towards "animal".
- Check 1 (src/posthoc.py): the held-out placement of section 17 recomputed on every model-free baseline (GC, GC3,
  codon usage, k-mers 1-4, amino-acid composition, dipeptides), on the DNA each arm reads, main settings and the
  pairwise family set. Reading: the honeybee result (drosophila rank 3-4 at layers 3-6 of the natural model, rank 11
  by GC3) counts as going beyond composition only if the drosophila rank of the model is also better than the rank
  given by amino-acid composition and by dipeptides; same reading for the side of the fungi (animals vs plants).
- Check 2: the lineage probe redone with the two classes weighted equally in the loss (each plant gene weighs
  n_animal / n_plant times more), penalty chosen on balanced accuracy; best checkpoint (both inputs) and step 0
  (untrained reference), layers 0-8. The fungi answer counts as learned only if it differs from the untrained
  model's.
- Both are reported whatever they show, as checks and not as main results.
- Results (2026-12-07). Check 1, main family set, drosophila rank for honeybee (1 = nearest of 11): natural DNA,
  every nucleotide baseline (GC, GC3, codon usage, k-mers 1-4) 11; amino-acid composition 5; dipeptides 1. The
  natural model's rank 3.3-4.7 at layers 3-6 is better than amino-acid composition but worse than dipeptides, so by
  the rule written above the honeybee result does not go beyond composition: the model moves from the nucleotide
  placement (11, layer 0) towards the protein-level placement (1-5) in its middle layers, late in training.
  Fungi (side, sign only): natural DNA, every nucleotide baseline nearer the plants, amino-acid composition and
  dipeptides close to zero (mixed); natural model on natural DNA nearer the plants, as the nucleotide baselines.
  Harmonised DNA: the nucleotide baselines already lean towards the animals (k-mer 1, yeast -0.21), as the models
  reading harmonised DNA do. No fungus placement goes beyond the baselines.
  Check 2, balanced lineage probe, natural model on natural DNA: balanced accuracy on training species 0.70
  (layer 0) to 0.94 (layers 7-8), untrained 0.71-0.78: the trained model separates animals from plants far better
  than the untrained one. Fungi called animal: trained 0.30 at layer 0 (where both models read composition only),
  0.64-0.69 at layers 1-6 and 0.73-0.74 at layers 7-8; untrained 0.29 at layer 0 and 0.66-0.68 at layers 1-8. So
  the fungi answer is not attributable to learning (at most +0.06 at layers 7-8), although the trained model is
  more confident (0.90 vs 0.75). Harmonised DNA: balanced accuracy 0.59-0.70, untrained 0.59-0.62.

## 19. Stage B: does the model use the reading frame it encodes? (decided 2026-12-07, before any causal result)
- Question: the codon position is linearly readable from layer 5 (0.995 natural, 0.999 harmonised; section 17).
  Readable does not mean used. Erase it and measure whether the model predicts masked letters worse.
- Method: iterative nullspace projection (INLP; Ravfogel et al., "Null It Out", arXiv 2004.07667; its use as a
  causal test is "amnesic probing", Elazar et al., to check in the literature). A linear probe (multinomial
  logistic regression, standardised inputs, fixed L2 1e-4) reads the codon position at the chosen layer; its
  directions (weights mapped back to the unstandardised space, centred over classes) are added to the erased
  subspace; a new probe is trained on the erased states; repeat. The erased subspace is re-orthonormalised from all
  directions at each round (numerically equivalent to the paper's Ben-Israel formula). Erasing sets the component of
  every state in that subspace to its mean value (mean over the letters used to find the directions), so the other
  components are untouched and the erased ones stay at a typical value.
- Stop rule: when the new probe, tested on families it was not trained on, is at most 0.01 above the floor
  ("most frequent position for this letter", computed on the same letters); at most 30 rounds and at most 128 erased
  dimensions (half the space). If the rule is not reached, the erasure is reported as incomplete.
- Families: validation folds 0-2 find the directions (probe trained on folds 0-1, stop rule tested on fold 2);
  folds 3-4 are used for every measurement. Letters from the 11 training species (the same sampled letters as
  section 16).
- Measurement: masked-letter loss and accuracy per codon position on the fixed validation windows (seed 12345,
  same masks as in training) of the measurement families, training species and, separately, held-out species,
  in three situations: intact; frame erased at the layer; the same number of random directions erased, drawn at
  random then made perpendicular to the frame subspace (they cannot carry it), 20 draws at the main layer, 5 at the
  others. The same is done for the amino-acid directions (20 + stop classes), with their own random control.
- Layers: main layer 5 (the first where the frame is complete, with 3 layers left that could use it); layers 1-7
  described. Models: both arms, best checkpoint, 3 seeds.
- Checks: after erasing at layer 5, probes for the frame and for the amino acid at layers 5 to 8 (is the erased
  information rebuilt by the later layers?); the amino acid probe after erasing the frame, and the reverse.
- Reading rule: the model uses the frame at a layer if the drop in accuracy (intact minus erased) at a codon position
  is larger than the drops of all random draws, in all 3 seeds (with 20 draws, about 1 chance in 21 by luck). A
  result counts only if the erasure is complete (stop rule reached). No drop with the frame rebuilt at later layers
  means "recomputed", not "unused". Effect sizes are reported in accuracy points.
- Predictions written before running (from the discussion of 2026-12-07): natural arm, the largest drop at codon
  position 3 (predicting a third position needs knowing it is a third position, then the species' codon habits);
  harmonised arm, the largest drop at position 2 (position 3 is nearly unpredictable there anyway, about 0.35 for a
  ceiling near 0.39; position 2 is where the model is best and is fixed by the protein).
- Addition after reading Elazar et al., "Amnesic Probing: Behavioral Explanation with Amnesic Counterfactuals"
  (same day, before running): the model predicts letters at masked positions, where the letter itself is hidden, and
  the frame may be held differently there. The directions are therefore found on the states of the find letters in
  two versions stacked together: letter visible, and the same letters replaced by the mask token (about 4% of the
  letters of a gene, comparable to training). The stop rule must hold on both versions, each with its own floor:
  visible, "most frequent answer for this letter"; masked, "most frequent answer overall" (the letter is hidden).
  The rebuild check and the cross checks are reported on both versions. Our stop rule uses the letter floor instead
  of the paper's majority class, because the letter identity is legitimately present and must not be erased.
  Not adopted from that paper: the "selectivity" control (giving the erased property back and fine-tuning the later
  layers), for cost; the cross checks give a partial answer.
- Code checks (src/causal.py): with nothing erased, the wrapped model gives exactly the original outputs; after
  erasing, the erased components equal the mean and the other components are unchanged (difference < 1e-6); random
  control bases are perpendicular to the erased subspace (< 1e-6); on a planted signal (3 classes carried by 3 of 64
  directions), the procedure reaches the floor in 4 rounds (8 dimensions) and leaves the other directions untouched.
- POST HOC amendment (2026-12-07, after the trial on natural_s1 at layer 5, before the full run). Trial results:
  the frame erasure stopped at the 30-round limit (60 dimensions) with the probe still at 0.49 (floor 0.38);
  the amino-acid erasure stopped at 120 dimensions with the probe at 0.51 (floor 0.18): both incomplete, so by the
  rule nothing of the trial counts. Separate probes after the erasure still read the frame at 0.78 on visible
  letters and 0.91 on masked letters: the frame is held in different directions at visible and masked positions,
  and a single probe on the stacked versions only found what the two share (a flaw of the method, revealed by the
  rebuild check). Observed but not counted: the incomplete frame erasure lowered accuracy at codon positions 1/2/3
  by 4.6/5.1/2.3 points against at most 0.8/1.0/0.9 for the 20 random draws; the amino-acid erasure lowered it
  less (0.8-1.6) than 120 random directions (5-6).
  Changes:
  (a) each round trains two probes, one on visible and one on masked letters, and erases the directions of both;
      the stop rule uses these separate probes (each version at most 0.01 above its floor);
  (b) dose-response reading (as in Elazar et al., their figure 2): the erased directions are kept in the order they
      were found, and masked-letter accuracy is measured after erasing the first 8, 16, 32, 64, 96 and 128 of them
      (and all of them), each against 20 random draws of the same number of directions, perpendicular to the whole
      erased subspace when there is room. New reading rule: the model uses the frame at layer 5 if, at every dose,
      the targeted drop at a codon position is larger than all 20 random drops, in all 3 seeds. This reading does
      not need a complete erasure; completeness is still reported. The predictions above are judged at the largest
      common dose;
  (c) layer 5 only (the trial took 12 minutes for one layer; all layers would take over 5 hours); limits raised to
      64 rounds, still at most 128 erased dimensions.
  Limit: if the frame occupies a large part of the 256 dimensions, it may not be erasable without destroying the
  model; comparing targeted and random erasures at equal doses is the answer to that.
  Code checks of the amendment: on a planted signal where visible and masked versions hold the label in different
  directions (3 + 3 of 64), the two-probe procedure reaches both floors in 4 rounds; doses count erased dimensions
  (ordered Gram-Schmidt basis, same span as the full erased subspace).

## 20. Block 5: chimeras (decided 2026-12-07, before building any chimera)
- Question: when a gene is part animal, part plant, does the model's representation of it switch from one kingdom to
  the other, glide between them, or fall into a region where no real gene lies? (Link with the out-of-distribution
  question: does the network force an unknown input into a known class, or does its geometry flag it?)
- Gene: cytochrome c, removed from training with its whole gene tree (section 9), so no model has seen any version
  of it; about 320 nt, so a chimera fits in one 512-nt window and is read whole.
- Parent records: the neutral "main pick" of each species (section 3), from data/raw/cytochrome_c_cds.fasta and
  data/raw/pool/cytochrome_c_cds.fasta.
- Pairs (animal x plant): human x arabidopsis, drosophila x maize, zebrafish x soybean. Controls (animal x animal):
  ciona x nematostella (main control) and human x drosophila (secondary). Checked before fixing them (protein
  identity after global alignment, |dGC3|): human x arabidopsis 0.64, 0.01; drosophila x maize 0.62, 0.14; zebrafish
  x soybean 0.62, 0.11; ciona x nematostella 0.66, 0.12; human x drosophila 0.77, 0.27. Human x drosophila is too
  similar at the protein level to be a fair control on its own, hence ciona x nematostella as the matched control.
  Changes from section 7 and the first proposal: moss replaced by soybean (the moss main-pick record is not in our
  files); a matched control added. Both decided for data and fairness reasons, before any chimera was built.
  Human x arabidopsis (kingdoms differ, codon habits nearly equal) and human x drosophila (same kingdom, codon
  habits very different) separate the two possible causes of a switch.
- Construction: the two parent proteins are aligned (global, BLOSUM62, gap open -10, extend -0.5). Plant share f in
  0, 0.1, ..., 1 of the alignment columns. Orientation "plant_first": the codons of the first round(f x columns)
  columns come from the plant parent, the rest from the animal parent; "animal_first": the reverse, with the plant
  part at the end. Gaps contribute nothing. The cut always falls between two codons; the stop codon is the one of
  the parent that provides the end. Every chimera must translate without an internal stop. Both orientations
  separate the effect of the share from the effect of position in the gene. For the controls, the second species
  plays the role of the "plant".
- Harmonised models read harmonised chimeras built from harmonised parents (each parent recoded once with a fixed
  seed), so the same column keeps the same codon at every share. Each model reads its own kind of DNA; models at the
  best checkpoint, plus the untrained checkpoint (step 0) as a reference. Runs on a CPU (about 1,300 short
  sequences).
- Representation: per-gene mean of the states at each layer (section 16), standardised with the mean and standard
  deviation of the 3,105 validation gene means of the same model, checkpoint and layer. Euclidean geometry here
  (positions along a path are needed), a declared difference from the cosine of section 16.
- Measures, per model, layer, pair, orientation and share:
  1. position on the route from parent A (share 0) to parent B (share 1): t = projection, 0 at A, 1 at B; the route
     length |B - A| is reported at every layer (at layer 0 the mean depends only on the letter counts, so parents
     with similar composition are close: a short route at layer 0 is expected and the layer where the route
     lengthens shows when the model separates the parents beyond counting);
  2. detour: distance from the route divided by the route length;
  3. empty zone: distance to the nearest of the 3,105 real validation genes; a chimera is in an empty zone if this
     distance exceeds both parents' own and the 95th percentile of real genes' nearest-neighbour distances
     (computed between real genes, excluding the gene itself);
  4. the balanced lineage probe (section 18, trained on all validation genes of the training species, penalty chosen
     by 5-fold cross-validation by family): probability "plant" and confidence.
- Shape rule (per model, layer, pair, orientation): largest step of t between neighbouring shares divided by the sum
  of all absolute steps: switch above 0.5, glide below 0.2, intermediate between. Read only where the route is
  longer than the median nearest-neighbour distance between real genes (otherwise "route too short"). An arm is said
  to switch (or glide) at a layer for a pair if all 3 seeds agree in both orientations.
- Layer 0 as the composition reference: the layer-0 mean is a fixed function of the letter counts, so its curve is
  the one composition alone draws. It is not necessarily a regular glide: the swapped pieces do not change the letter
  counts evenly along the gene (seen when testing the code on the real parent sequences with untrained small models,
  before any real result; this corrects the first expectation, "a glide by construction"). A switch at a deeper layer
  counts as made by the model only if the same pair and orientation is not a switch at layer 0.
- Code checks (fake models, real parent sequences): shares 0 and 1 equal the parents exactly; every chimera has a
  length multiple of 3 and no internal stop; harmonised chimeras keep the protein of the natural ones.
- Results (2026-12-07, results/chimeras/summary.txt; 6 models = 3 seeds x 2 orientations per arm and pair).
  Shape: no switch anywhere (no model, pair, orientation or layer); every curve is a glide or intermediate (largest
  step between 20% and 50% of the path). By the rule (all 3 seeds, both orientations), the glides are: natural arm,
  ciona x nematostella at layers 5-6 and drosophila x maize at layers 0-1; harmonised arm, drosophila x maize at
  layer 0, zebrafish x soybean at layer 1, human x drosophila at layers 2-3. Everything else is mixed between glide
  and intermediate. All routes were long enough to be read.
  Empty zone: frequent but not specific to animal x plant chimeras. The controls show it as often or more
  (harmonised ciona x nematostella 6/6 at layers 3, 5, 7, 8; human x drosophila 6/6 at layers 3, 4, 7; natural
  human x drosophila 4-5/6 at layers 4-8) as the animal x plant pairs (natural human x arabidopsis 5/6 at layer 7,
  drosophila x maize 4-5/6 at layers 6-8; zebrafish x soybean at most 3/6). So falling outside the real genes is
  caused by being a chimera (the junction), not by mixing two kingdoms.
  Lineage probe confidence at 30-70% plant: natural models 0.75-0.99, including the animal x animal controls
  (ciona x nematostella 0.93-0.99 at layers 2-6); harmonised models 0.57-0.85. A linear readout through a softmax
  saturates even when the geometry is graded, so this confidence is not by itself evidence of a decision inside the
  model; the probe curve against the share is to be inspected (points.csv).
  Reading: the model does not represent "animal vs plant" as a categorical boundary that chimeras cross at a share;
  mixtures move gradually, and their oddness comes from being chimeric rather than from crossing kingdoms. This is
  consistent with the block 3c finding that the species geometry follows composition (gradual under mixing).
- Description of the lineage probe on the chimeras (points.csv; descriptive, not a test). The probe, trained on corpus
  genes, does not transfer reliably to cytochrome c (a gene it never saw): natural models, mean over layers, P(plant)
  of the pure parents is 0.38 (arabidopsis), 0.45 (soybean), 0.47 (maize), and 0.84 for zebrafish, an animal called
  plant (0.85 at layer 8). Where it reads both parents correctly (natural, layer 8: human 0.01 -> arabidopsis 0.91;
  drosophila 0.00 -> maize 0.77), P(plant) rises with the plant share, steeper than the geometry (largest step about
  a third of the change, e.g. human x arabidopsis 0.52 -> 0.83 between 50% and 60%) but below the switch threshold.
  For the animal x animal controls it stays near "animal" (P(plant) 0.00-0.30): the high confidence reported above is
  the correct answer there, not a forced one. Harmonised models: flatter curves (0.2-0.7).
- Results (2026-12-07, Kaggle run of the amended design; layer 5, best checkpoint, 6 models).
  Erasure never complete: frame probe after 128 dimensions 0.42-0.46 (natural; floor 0.38) and 0.58-0.68
  (harmonised); amino-acid probe after 120 dimensions 0.55-0.65 (floor 0.18).
  Declared rule (targeted drop above all 20 random drops at every dose, all 3 seeds): NOT met, for any arm, target
  or codon position.
  Frame, training species, drop in accuracy points (mean over seeds) at doses 8 / 16 / 32 / 64 / 96 / 128:
  natural, positions 1/2/3: targeted 0.7/1.1/0.6, 2.2/3.1/1.3, 3.1/3.9/1.8, 3.7/4.2/2.0, 4.0/4.5/2.3, 4.5/4.8/2.8;
  largest random drop 0.2/0.2/0.2, 0.3/0.3/0.3, 0.6/0.7/0.7, 1.5/1.8/1.5, 3.6/4.1/2.9, 6.2/7.9/5.8. At doses
  8-64 the targeted drop beats all 20 random draws in all 3 seeds at every position (36 of 36 cases); at 96 it fails
  at position 3, at 128 everywhere. Harmonised: 34 of 36 cases at doses 8-64 (all but position 3 at dose 8 in one
  seed and position 2 at dose 64 in one seed), failing at 96-128. Held-out species: natural 32 of 36 at doses 8-64.
  Amino acid: the targeted erasure never beats the random draws (natural 0 of 36 cases at doses 8-64); its drops
  are smaller than random ones.
  Diagnosis (post hoc): at large doses the random control is not random. The draws are made perpendicular to the
  whole erased frame subspace (128 dimensions), so at dose 128 they all equal its complement, the other 128
  dimensions (the spread of the 20 random drops falls from 0.5-0.9 points at doses 64-96 to 0.01-0.02 at 128), and
  at dose 96 they take 96 of those 128. They then erase most of everything that is not the frame, which is more
  destructive than erasing the frame. The rule as declared fails because of this degenerate control at 96-128.
  Predictions: not confirmed. Natural arm, the largest drop is at position 2 (then 1, then 3) at every dose,
  including the largest common dose; position 3 is the least affected. Harmonised arm, the largest drop is at
  position 1 (then 2, then 3).
  Rebuild: after the frame erasure at layer 5, the frame probe at layers 6-8 reads 0.72-0.83 in the natural arm
  (partly rebuilt) and 0.97-0.99 in the harmonised arm (almost fully rebuilt at the next layer). The amino-acid
  erasure leaves the frame intact (0.98-1.00) and the amino acid is rebuilt at layers 6-8 (0.88-0.99, visible
  letters). Erasing the frame lowers the amino-acid probe at layer 5 (visible letters 0.69-0.97).
- POST HOC amendment 2 (2026-12-07, after the results above, before rerunning). The random control is redrawn
  perpendicular only to the dimensions erased at that dose (the first k of the ordered basis), not to the whole
  128-dimension subspace, so that it is random at every dose. Check: the old control gave the same subspace at
  dose 128 for two different seeds (difference 5e-4), the new one does not. The new control may carry part of
  the frame (a random direction shares about half its length with the other 120 erased dimensions), which makes
  it harder, not easier, to beat. Rerun for the frame only (the amino-acid erasure never came close), layer 5, same
  20 draws per dose, same rule (every dose, all 3 seeds); the targeted erasure is recomputed by the same procedure
  in the same run; no rebuild check (already done). Both runs are reported, in the order they were made.
  Correction of amendment 2 (same day, before any rerun result): at dose 128 the "first k" rule is the same as the
  old one (perpendicular to all 128 erased dimensions), so the control would again be the fixed complement (checked:
  two draws differ by 0.001). The control is therefore made uniformly random (no perpendicularity), as in Elazar et
  al.: two draws at dose 128 now differ (11.3) and share on average half of their length with the erased subspace.
  This makes the control harder to beat at every dose. Option --random-perp none.
- Results of the rerun with the uniformly random control (2026-12-08, results/causal_b). The targeted erasure is
  the same as in the first run (same erased subspaces and drops: the procedure is deterministic); only the control
  changed (the 20 random drops now differ at dose 128, spread about 1 point instead of 0.01-0.02).
  Natural arm, training species: the rule is met at every dose, codon position and seed (54 of 54 cases). Drops in
  accuracy points at doses 8 / 32 / 128, positions 1/2/3: targeted 0.7/1.1/0.6, 3.1/3.9/1.8, 4.5/4.8/2.8; largest
  random 0.1/0.2/0.1, 0.4/0.5/0.4, 2.0/3.1/2.2. Held-out species: met at positions 1 and 2; position 3 fails only at
  dose 128 (51 of 54 cases).
  Harmonised arm, training species: not met (46 of 54 cases): it holds at doses 16 to 64 everywhere and fails at
  dose 128 (position 2 in all seeds) and in one seed at position 3 at doses 8 and 96. Held-out species: 35 of 54.
  Reading: in the natural arm, erasing the frame directions at layer 5 harms the prediction of masked letters more
  than erasing as many random directions, at every dose and in every seed: the model uses the reading frame it
  encodes at layer 5, although the later layers partly rebuild it (so the drop is a lower bound on its dependence).
  In the harmonised arm, where the frame is almost fully rebuilt at layer 6, the effect is clear at moderate doses
  but not at every dose. Position 3 is the least affected in both arms; the predictions written before running
  (natural: position 3 largest; harmonised: position 2 largest) are not confirmed (largest: position 2 natural,
  position 1 harmonised).
  This conclusion rests on amendment 2 (post hoc, declared before the rerun); the first run, with the declared
  control, did not meet the rule because that control was degenerate at large doses. Both are reported.

## 21. Corrections found while writing the paper (2026-12-09)
- Section 17, "over training, both readouts appear between steps 1k and 2k": inexact for the natural arm. From
  results/analysis/probes_summary.csv (mean over 3 seeds): codon position at layer 8 is 0.44 at 500 steps and 0.91
  at 1k, so it appears between 500 and 1k; the amino acid at layer 8 is 0.55 at 1k and 0.86 at 2k, so it appears
  between 1k and 2k. In the harmonised arm both appear between 1k and 2k (codon position 0.51 -> 0.99, amino acid
  0.30 -> 0.72 at layer 8). Both readouts appear first at the deepest layers and reach shallower layers later
  (natural codon position at layer 5: 0.59 at 1k, 0.84 at 2k, 0.92 at 4k, 0.98 at 8k). The title of figure 2 was
  changed accordingly ("The reading frame emerges before the amino acid during training"). No analysis changes.
- Cross check of stage B, first run (POST HOC extraction, 2026-12-09, from results/causal/inlp.csv, round 0, and
  rebuild.csv; no new computation): amino-acid probe at layer 5, visible letters, intact -> after erasing the frame
  subspace: natural s1/s2/s3 0.868 -> 0.793, 0.815 -> 0.741, 0.794 -> 0.692 (drops 7.4-10.2 points); harmonised
  0.983 -> 0.972, 0.851 -> 0.813, 0.860 -> 0.822 (1.1-3.8 points). The reverse erasure leaves the frame at
  0.98-1.00. This check has no random control, so the drop is not attributable to the frame alone.
- Full read-through of the paper (2026-12-09, no new computation; two values read from results/analysis with a
  read-only script, best checkpoint, mean over 3 seeds):
  - Confusion measure of section 16, case 3 (natural model): masked-letter accuracy at codon positions 1/2/3,
    training species, natural DNA 0.454/0.470/0.463 -> recoded DNA 0.399/0.445/0.348 (held-out species
    0.429/0.474/0.460 -> 0.398/0.454/0.344). Reference: harmonised models on their own validation windows
    (section 15) 0.417/0.456/0.353.
  - Epsilon tie-break (section 4.1), main settings: rho moves by up to 0.255 (models) and 0.228 (baselines). Comparing
    rho_eps with the best rho_eps among the model-free baselines and the untrained model: no arm exceeds it in all 3
    seeds at any layer; at most 2 of 3 (harmonised arm, all 15, layer 7) and 1 of 3 (same, layer 8). No partial
    Mantel for this setting (rho only, as declared in section 17).
  - Paper text aligned with this log and the code: nucleotide baselines are computed on the DNA each model reads
    (natural or harmonised), as src/analyze.py does; the equal class weighting of the lineage probe is post hoc
    (section 18); the fungi expectation of section 12, not met in the natural arm, is now stated; the species rule
    is said to have been adjusted after its first outputs (section 6).
