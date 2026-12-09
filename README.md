# What does a DNA language model learn beyond counting?

Code, decision log and paper for a study of a small DNA language model: a transformer (6.3M parameters,
8 layers, width 256) trained by masked nucleotide prediction on orthologous coding sequences from 11 eukaryotes,
with 4 more species held out. Two training arms (natural DNA, and the same genes with every codon redrawn among its
synonyms), 3 seeds each. The model is opened layer by layer with linear probes, its species geometry is compared
with divergence times and with composition baselines, the reading frame is erased to test whether the model uses
it, and animal-plant chimeric genes are read through every layer.

## Repository layout

| Path | Content |
|---|---|
| `DECISIONS.md` | The decision log: every choice that could change a result, dated and committed before the run it governs. Choices made after seeing a result are marked post hoc. |
| `src/` | All scripts (one per step, see below). |
| `config/` | Final species list, species tree (TimeTree, rooted), TimeTree tip names. |
| `data/external/` | The TimeTree export and its sources (`SOURCES.md`). |
| `data/raw/`, `data/processed/` | Small inputs and intermediate tables of the species selection. |
| `figures/` | The paper's figures (PDF), drawn by `src/figures.py`. |
| `paper/` | LaTeX source of the paper (`main.tex`, `sections/`, `references.bib`). |
| `environment.yml` | The local Python environment (Python 3.10). |

Not in the repository (too large, or rebuilt by the scripts): downloaded genomes, the OrthoFinder output,
`runs/` (model checkpoints) and `results/` (extracted activations and analysis tables). On Kaggle:

- packed corpus: https://www.kaggle.com/datasets/marcelhountokinde/xai-genomics-v1
- trained checkpoints (6 runs): https://www.kaggle.com/datasets/marcelhountokinde/xai-genomics-runs
- `results/` (per-gene mean activations, probe scores, analysis tables): https://www.kaggle.com/datasets/marcelhountokinde/xai-genomics-results

## Pipeline

Run from the repository root, in this order. Each script's header gives its exact command and the decision-log
section it implements.

1. **Species selection** (CPU): `data_acquisition.py`, `resolve_orthologs.py`, `build_divergence_matrix.py`,
   `composition_screen.py`, `select_species.py`.
2. **Corpus** (CPU): `download_genomes.py` (RefSeq annotations), `build_proteomes.py`, then OrthoFinder 3.2
   (external tool), `select_corpus_families.py`, `composition_genome.py`, `harmonize.py`, `split_families.py`,
   `pack_dataset.py` (one gzipped table for training).
3. **Training** (GPU, about 3 h per run): `train.py`, once per arm and seed (`model.py`, `data.py`).
4. **Extraction** (GPU): `extract.py` writes the per-layer activations to `results/`.
5. **Analyses**: `analyze.py` (probes, geometry, held-out species), `posthoc.py` (checks marked post hoc),
   `causal.py` (reading-frame erasure), `chimeras.py` (CPU). `mantel.py` holds the permutation tests.
6. **Figures**: `python src/figures.py` reads `results/` and writes `figures/*.pdf`.

## Setup

```
conda env create -f environment.yml
conda activate xai_genomics
```

Training and extraction were run on Kaggle's standard GPU image. All seeds are fixed and recorded in
`DECISIONS.md`. GPU training in mixed precision is not bit-for-bit deterministic, so a rerun gives close but not
identical numbers.

## Data sources

- Genomes and annotations: NCBI RefSeq (accessions in the paper's appendix table), downloaded by
  `src/download_genomes.py`.
- Divergence times: TimeTree 5 (Kumar et al., 2022), species-list export in `data/external/`.

## Licence

Code under the MIT licence (see `LICENSE`). Third-party data keep the terms of their sources; please cite RefSeq
and TimeTree when reusing them.
