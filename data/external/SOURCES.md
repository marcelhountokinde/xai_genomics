# External data sources

## TimeTree (timetree.org)

### Species-list timetree
- Tool: "Build a Timetree" > "Load a List of Species", 24 taxa, retrieved 2026-11-17.
- Files: timetree_species.nwk (Newick, branch lengths in million years), timetree_species.jpg (figure).
- The page has no stable address of its own; the query is reproducible from the species list in config/timetree_tips.csv.
- Branch lengths are TimeTree ADJUSTED times (see below). Confidence intervals are not in the Newick file.

### How TimeTree computes its times (site FAQ, read 2026-11-21)
- Estimated time: a robust average of the times reported by the studies for that node (Huber estimator):
  all studies contribute, but extreme values have limited influence.
- Adjusted time: conflicting studies can give an ancestral node a younger age than one of its descendants.
  A smoothing step adjusts the times so the tree is ultrametric. The FAQ cites Kumar et al. (2022) for the
  method; that paper is not yet read.
- CI: an "Empirical Rule" interval, mean +- 2 standard deviations of the study times (given when at least 5
  studies are available; otherwise a min-max range). It measures disagreement between studies, not the
  precision of any single estimate (Kumar et al. 2017).
- Reference read: Kumar S, Stecher G, Suleski M, Hedges SB (2017). TimeTree: a resource for timelines,
  timetrees, and divergence times. Mol Biol Evol 34:1812-1819. doi:10.1093/molbev/msx116.
  It describes the previous version of the resource; the site now cites Kumar et al. (2022).

### Pairwise check: Homo sapiens vs Nematostella vectensis
- Tool: "Get Divergence Time", queried 2026-11-21.
- Estimated time 682 Mya; CI 631.2-733.4 Mya; adjusted time 692 Mya; 12 studies.
- The adjusted time (692) is the value in timetree_species.nwk (692.17). The estimate (682) is younger than the
  protostome-deuterostome split (692.17), which is impossible for the older cnidarian-bilaterian split, so the
  smoothing raised it and the two splits now share one date (zero-length branch, node '87' in the Newick).
  See DECISIONS.md section 4.1 for how the resulting ties are handled.

### Asterisks (substitute taxa)
- FAQ: when a taxon does not appear on the TimeTree guide tree, TimeTree may infer its position from a parent
  taxon and provide a topologically equivalent substitute, listed in the Node Summary (click the node).
- Nematostella vectensis (in the final 15 species), checked 2026-11-21 by uploading a species list
  (Homo sapiens, Drosophila melanogaster, Nematostella vectensis) to "Load a List of Species":
  "Unresolved Names" reports "Nematostella vectensis (replaced with Nematostella)", and the Node Summary of that
  tip gives scientific name Nematostella, rank genus. The substitute is therefore the genus itself, not another
  species. Since N. vectensis belongs to that genus, its split from bilaterians is the same node: no effect on
  the divergence times. The pairwise result page mentions no substitute.
- Strongylocentrotus purpuratus: not in the final 15 species; substitute not checked.
