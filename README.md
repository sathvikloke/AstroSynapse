# AstroSynapse

**Current work: the ACM-BCB 2027 submission** — `submission/AstroSynapse_ACM-BCB-2027/`
([manuscript source](splicing_paper.tex), [PDF](splicing_paper.pdf)).

*Coupled Exons, Contaminated Cohorts and Insufficient Depth: What Survives
Correction in Archive-Scale Cell-Type Splicing Analysis.*

Three routine choices in junction-level reanalysis of the public archives — how
cell-type cohorts are drawn from sample metadata, how Ψ is computed when
cassette exons are adjacent, and what sequencing depth counts as sufficient —
each move the answer by more than the biological effect, and two of the three
move it in opposite directions. NLGN1 splice site A is the worked case.

| Script | What it does |
|--------|--------------|
| `19_curate_cohorts.py` | Rebuilds the cell-type cohorts with tumour / cell-line / pluripotent exclusion, fixes two regex collisions, collapses runs to samples |
| `20_flow_conservation.py` | Calibrates junction flow conservation on 185 annotated cassette exons |
| `21_joint_estimator.py` | Six-junction coupled estimator, and the cohort × estimator grid |
| `22_simulate.py` | Validates both estimators against known synthetic mixtures |
| `23_depth_floor.py` | Applies the simulation's depth requirement to the real cohorts |
| `24_coverage_confound.py` | Depth-matched resampling test |
| `25_make_figures.py`, `26_make_tables.py` | Regenerate every figure and table |
| `17_check_paper.py` | 61 assertions tying the manuscript to `results/` |

Run `python3 -I 17_check_paper.py` after any re-analysis; it must print
`0 failed`.

**Precedence.** The mouse A1 result is *not* new: Oku et al. 2020
(doi:10.7554/eLife.58668) reported it from GSE115746, and their Methods describe
the same six-junction least-squares estimator. The paper says so explicitly.

### Superseded

`astrosynapse_paper.tex` and scripts `01`–`14` are the earlier single-cell work,
kept for provenance. `12_splice_psi.py` is deprecated (it quantified coupled
exons as independent triplets) and `astrosynapse_paper.tex` contains a claim
later analysis falsified; both carry a notice at the top of the file. Do not
reuse either without re-deriving it.

---

## The earlier single-cell pipeline
### Mapping Neuroligin Isoform Expression in Astrocytic Synaptic Modulation

A computational single-cell RNA-seq pipeline for profiling Neuroligin (Nlgn1/2/3) isoform expression across astrocyte subtypes and building co-expression networks to study astrocytic contributions to tripartite synapse signaling.

---

## Overview

Astrocytes are increasingly recognized as active participants in synaptic transmission through the tripartite synapse. This pipeline characterizes how Neuroligin isoforms — synaptic adhesion molecules typically studied in neurons — are differentially expressed across astrocyte subtypes and co-expressed with other synaptic genes.

**Pipeline steps:**

| Script | Description | Output |
|--------|-------------|--------|
| `01_preprocess.py` | QC filtering, normalization, HVG selection, PCA | `data/01_preprocessed.h5ad` |
| `02_cluster_annotate.py` | Clustering, cell-type annotation, astrocyte extraction | `data/02_astrocytes.h5ad` |
| `03_astrocyte_subcluster.py` | Astrocyte sub-clustering and subtype annotation | `data/03_astrocytes.h5ad` |
| `04_neuroligin_expression.py` | Nlgn1/2/3 expression analysis, DE testing | `figures/04_*.png`, `results/04_*.csv` |
| `05_coexpression.py` | Pearson correlation network, GO enrichment | `figures/05_*.png`, `results/05_*.csv` |

---

## Requirements

```bash
pip install -r requirements.txt
```

**Key dependencies:** `scanpy`, `anndata`, `numpy`, `pandas`, `scipy`, `matplotlib`, `seaborn`, `networkx`, `statsmodels`, `gprofiler-official`, `leidenalg`

Python 3.10+ required (3.12 used for the reported results).

---

## Setup

**1. Download a dataset**

**To reproduce the paper**, use the dataset the reported results come from:

> BRAIN Initiative Cell Census Network — *An integrated transcriptomic and epigenomic
> atlas of mouse primary motor cortex cell types*, dataset `10X_nuclei_v3_Broad`
> (159,738 nuclei x 30,177 genes, 10x 3' v3, primary motor cortex)
>
> CZ CELLxGENE collection `ae1420fe-6630-46ed-8b3d-cc6056a66467`,
> dataset `a9affc92-a291-4eb9-996f-147392132323`

```bash
mkdir -p data
curl -L --fail --retry 3 \
  -o data/brain_atlas.h5ad \
  https://datasets.cellxgene.cziscience.com/49cb9246-f508-41b2-b90c-4d8313f539a3.h5ad
```

Bayraktar et al. (2020, GSE152371) is useful as an **independent replication set**, but it
produces a different astrocyte clustering and so needs its own cluster-to-subtype mapping.
See `00_download_instructions.txt`.

**2. Check `config.py`**

Already set for the paper's dataset:

```python
DATA_PATH       = "data/brain_atlas.h5ad"
SPECIES         = "mouse"
ASTROCYTES_ONLY = False    # this dataset contains all cell types
```

**Gene identifiers.** This dataset labels genes with Ensembl IDs, not symbols. Neuroligin
isoforms are resolved through `config.NLGN_ISOFORMS`, which maps each isoform to its
Ensembl ID, and `config.FOCUS_ISOFORM` selects the isoform the co-expression analysis
centres on. **Never match isoforms by substring** — `"3" in "ENSMUSG00000063887"` is
`True`, and that ID is *Nlgn1*, not *Nlgn3*. An earlier version of `05_coexpression.py`
did exactly this and silently analysed the wrong isoform.

---

## Running the Pipeline

Run scripts in order from inside the `neuroligin_project/` directory:

```bash
python 01_preprocess.py
python 02_cluster_annotate.py    # skip if ASTROCYTES_ONLY = True
python 03_astrocyte_subcluster.py
python 04_neuroligin_expression.py
python 05_coexpression.py
```

> **Note:** Scripts 02 and 03 require manual annotation steps. After each runs, inspect the dot plot and marker CSV in `figures/` and `results/`, then fill in the cluster annotation dictionary before re-running.

---

## Outputs

### Figures
| File | Description |
|------|-------------|
| `01a_qc_before_filtering.png` | QC metrics histogram |
| `01b_pca_variance_ratio.png` | PCA elbow plot |
| `03a_umap_astrocyte_clusters.png` | Astrocyte sub-cluster UMAP |
| `03c_umap_astrocyte_subtypes.png` | Annotated astrocyte subtype UMAP |
| `04a_feature_plots_nlgn.png` | UMAP coloured by Nlgn1/2/3 expression |
| `04b_violin_nlgn_by_subtype.png` | Nlgn expression per subtype |
| `04c_heatmap_nlgn_by_subtype.png` | Mean expression heatmap |
| `05a_coexpr_dendrogram.png` | Gene co-expression dendrogram |
| `05b_coexpr_network.png` | Nlgn3 co-expression network graph |
| `05c_GO_enrichment.png` | GO/KEGG enrichment bar chart |

### Results (CSV)
- `04_mean_nlgn_expression.csv` — mean Nlgn expression per astrocyte subtype
- `04_nlgn_differential_expression.csv` — DE results with FDR correction
- `05_correlation_matrix.csv` — full gene-gene Pearson correlation matrix
- `05_gene_modules.csv` — hierarchical co-expression module assignments
- `05_Nlgn3_module_genes.csv` — genes in the Nlgn3 co-expression module
- `05_top_coexpr_Nlgn*.csv` — top 20 co-expressed genes per Nlgn isoform

---

## Project Structure

```
neuroligin_project/
├── config.py                      # All settings — edit before running
├── utils.py                       # Shared helper functions
├── requirements.txt               # Python dependencies
├── 00_download_instructions.txt   # How to get the data
├── 01_preprocess.py
├── 02_cluster_annotate.py
├── 03_astrocyte_subcluster.py
├── 04_neuroligin_expression.py
├── 05_coexpression.py
├── data/                          # .h5ad files (not tracked by git)
├── figures/                       # Output figures (not tracked by git)
└── results/                       # Output CSVs (not tracked by git)
```

---

## Authors

Sathvik Loke & Pranith Valleri
