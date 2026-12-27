# 01_preprocess.py
# ─────────────────────────────────────────────────────────────────
# Step 1: Quality control, normalisation, HVG selection, and PCA.
#
# Input  : config.DATA_PATH  (raw .h5ad file)
# Output : data/01_preprocessed.h5ad
#
# Run this script first regardless of whether ASTROCYTES_ONLY is
# True or False.
# ─────────────────────────────────────────────────────────────────

import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")          # non-interactive backend — safe on any machine
import matplotlib.pyplot as plt
import scanpy as sc

# Make sure config and utils are importable when running from any directory,
# and that relative paths in config.py resolve correctly regardless of cwd.
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _SCRIPT_DIR)
os.chdir(_SCRIPT_DIR)
import config
import utils

# ── Setup ─────────────────────────────────────────────────────────
sc.settings.verbosity = 2
sc.settings.figdir = config.FIGURES_DIR
utils.ensure_dirs(config.DATA_DIR, config.FIGURES_DIR, config.RESULTS_DIR)

utils.print_section("STEP 1 — Quality Control & Preprocessing")

# ── 1. Load data ──────────────────────────────────────────────────
print(f"\nLoading: {config.DATA_PATH}")
if not os.path.exists(config.DATA_PATH):
    raise FileNotFoundError(
        f"Data file not found: {config.DATA_PATH}\n"
        "Please download the dataset and update DATA_PATH in config.py.\n"
        "See 00_download_instructions.txt for details."
    )

adata = sc.read_h5ad(config.DATA_PATH)
print(f"  Loaded: {adata.n_obs:,} cells  x  {adata.n_vars:,} genes")

# Ensure string indices and unique gene names
adata.var_names = adata.var_names.astype(str)
adata.obs_names = adata.obs_names.astype(str)
adata.var_names_make_unique()

# ── 2. Annotate mitochondrial genes ───────────────────────────────
# Mouse symbols start with lowercase 'mt-'; human with 'MT-'.
#
# ── 2b. Recover RAW COUNTS before any QC or normalisation ─────────
# CELLxGENE-distributed .h5ad files follow a convention that is easy to
# miss and silently corrupts everything downstream: adata.X holds data the
# portal has ALREADY normalised, while adata.raw.X holds the integer counts.
# Taking adata.X as counts means QC metrics are computed on normalised
# values and normalisation is then applied a SECOND time, on top of itself.
#
# This pipeline previously did exactly that. The check below is therefore
# not defensive boilerplate -- it is the fix for a real defect. We test
# whether X is integer-valued and fall back to raw.X when it is not.
def _is_integral(M, n=2000):
    import scipy.sparse as _sp
    blk = M[:n]
    v = blk.data if _sp.issparse(blk) else _np_pre.asarray(blk).ravel()
    v = v[v != 0]
    if v.size == 0:
        return True
    return bool(_np_pre.allclose(v, _np_pre.round(v)))

import numpy as _np_pre

COUNTS_SOURCE = "X"
if not _is_integral(adata.X):
    if adata.raw is not None and _is_integral(adata.raw.X):
        print("\n  adata.X is NOT integer-valued, but adata.raw.X is.")
        print("  This file stores pre-normalised values in X (CELLxGENE "
              "convention).")
        print("  Using adata.raw.X as the count matrix.")
        _raw = adata.raw.to_adata()
        # Keep only genes present in both, preserving var metadata from .var
        _shared = [g for g in adata.var_names if g in set(_raw.var_names)]
        _raw = _raw[:, _shared].copy()
        _obs = adata.obs.copy()
        _var = adata.var.loc[_shared].copy()
        adata = _raw
        adata.obs = _obs
        for _c in _var.columns:
            adata.var[_c] = _var[_c].values
        COUNTS_SOURCE = "raw.X"
        print(f"  Count matrix: {adata.n_obs:,} cells x {adata.n_vars:,} genes")
    else:
        print("\n  WARNING: adata.X is not integer-valued and no integer "
              "raw layer was found.")
        print("  QC metrics and normalisation may be computed on already-"
              "normalised data.")
        COUNTS_SOURCE = "X (NON-INTEGER — SUSPECT)"
else:
    print("\n  adata.X is integer-valued; using it as the count matrix.")
print(f"  COUNTS_SOURCE = {COUNTS_SOURCE}")

# var_names may be Ensembl IDs rather than symbols, in which case the
# prefix matches nothing, pct_counts_mt is 0 for every cell, and the
# mitochondrial filter below silently becomes a no-op. Look for a symbol
# column before falling back, and record what actually happened so the
# methods section can state it truthfully.
mt_prefix = "mt-" if config.SPECIES == "mouse" else "MT-"

_symbol_cols = [c for c in adata.var.columns
                if c.lower() in ("gene_symbol", "gene_symbols", "symbol",
                                 "feature_name", "gene_name", "gene_names")]

_mt_source = "var_names"
_mt_mask = adata.var_names.str.startswith(mt_prefix)

if _mt_mask.sum() == 0 and _symbol_cols:
    for _col in _symbol_cols:
        _alt = adata.var[_col].astype(str).str.startswith(mt_prefix)
        if _alt.sum() > 0:
            _mt_mask, _mt_source = _alt.values, f"var['{_col}']"
            break

adata.var["mt"] = _mt_mask
N_MT_GENES = int(adata.var["mt"].sum())
MITO_FILTER_APPLIED = N_MT_GENES > 0

print(f"  Mitochondrial genes found: {N_MT_GENES}  (matched on {_mt_source})")
if not MITO_FILTER_APPLIED:
    print(f"  WARNING: no genes match the '{mt_prefix}' prefix. "
          f"pct_counts_mt will be 0 for all cells and the "
          f"{config.MAX_MITO_PERCENT}% mitochondrial filter will NOT be "
          f"applied. Report this in the methods section.")

# ── 3. Compute QC metrics ─────────────────────────────────────────
# Adds to adata.obs:
#   n_genes_by_counts, total_counts, pct_counts_mt
sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    percent_top=None,
    log1p=False,
    inplace=True,
)

# ── 4. QC plots (BEFORE filtering) ────────────────────────────────
fig, axes = plt.subplots(1, 3, figsize=(15, 4))

axes[0].hist(adata.obs["n_genes_by_counts"], bins=100,
             color="steelblue", edgecolor="none")
axes[0].axvline(config.MIN_GENES_PER_CELL, color="red",  linestyle="--",
                label=f"min = {config.MIN_GENES_PER_CELL}")
axes[0].axvline(config.MAX_GENES_PER_CELL, color="orange", linestyle="--",
                label=f"max = {config.MAX_GENES_PER_CELL}")
axes[0].set_xlabel("Genes per cell")
axes[0].set_ylabel("Number of cells")
axes[0].set_title("Genes per cell")
axes[0].legend(fontsize=8)

axes[1].hist(adata.obs["total_counts"], bins=100,
             color="steelblue", edgecolor="none")
axes[1].set_xlabel("Total counts (UMIs)")
axes[1].set_title("Counts per cell")

axes[2].hist(adata.obs["pct_counts_mt"], bins=100,
             color="steelblue", edgecolor="none")
axes[2].axvline(config.MAX_MITO_PERCENT, color="red", linestyle="--",
                label=f"max = {config.MAX_MITO_PERCENT} %")
axes[2].set_xlabel("% Mitochondrial counts")
axes[2].set_title("Mitochondrial %")
axes[2].legend(fontsize=8)

plt.suptitle("QC metrics — before filtering", fontsize=12, y=1.02)
plt.tight_layout()
qc_fig_path = os.path.join(config.FIGURES_DIR, "01a_qc_before_filtering.png")
utils.save_fig(fig, qc_fig_path)

# ── 5. Filter cells and genes ─────────────────────────────────────
n_cells_before = adata.n_obs
n_genes_before = adata.n_vars

sc.pp.filter_cells(adata, min_genes=config.MIN_GENES_PER_CELL)
sc.pp.filter_cells(adata, max_genes=config.MAX_GENES_PER_CELL)

# Filter on mitochondrial percentage (boolean indexing, then copy to avoid
# storing a view — views can cause issues in subsequent in-place operations).
# Only meaningful when mitochondrial genes were actually identified.
if MITO_FILTER_APPLIED:
    _n_pre_mt = adata.n_obs
    adata = adata[adata.obs["pct_counts_mt"] < config.MAX_MITO_PERCENT].copy()
    print(f"  Mito filter (<{config.MAX_MITO_PERCENT}%): "
          f"removed {_n_pre_mt - adata.n_obs:,} cell(s)")
else:
    print(f"  Mito filter SKIPPED — no mitochondrial genes identified "
          f"in this dataset.")

sc.pp.filter_genes(adata, min_cells=config.MIN_CELLS_PER_GENE)

print(f"  Cells  : {n_cells_before:,}  →  {adata.n_obs:,}  "
      f"(removed {n_cells_before - adata.n_obs:,})")
print(f"  Genes  : {n_genes_before:,}  →  {adata.n_vars:,}  "
      f"(removed {n_genes_before - adata.n_vars:,})")

# ── 6. Store raw counts ───────────────────────────────────────────
# Preserve integer counts in a layer before any normalisation.
# Useful if you later want to use count-based models (e.g. scVI).
adata.layers["counts"] = adata.X.copy()

# ── 7. Normalise and log-transform ────────────────────────────────
# Normalise each cell to 10,000 total counts (CP10K), then log1p.
# NOTE: this is counts-per-10,000, NOT counts-per-million. The
# methods section must say CP10K.
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# Save the log-normalised values BEFORE scaling.
# This layer is used downstream for co-expression analysis (not scaled data).
adata.layers["log_norm"] = adata.X.copy()
print("  Normalised (CP10K, target_sum=1e4) and log1p-transformed.")

# ── 8. Identify highly variable genes (HVGs) ──────────────────────
# HVGs capture the most informative genes for dimensionality reduction.
# subset=False marks genes but keeps all in the object.
sc.pp.highly_variable_genes(
    adata,
    n_top_genes=config.N_TOP_HVG,
    subset=False,
    flavor="seurat",
)
n_hvg = adata.var["highly_variable"].sum()
print(f"  Highly variable genes identified: {n_hvg:,}")

# ── 9-10. Scale and PCA, on the HVG subset only ───────────────────
# Scaling centres each gene to mean=0, std=1. Scaling adata.X in place
# densifies the whole matrix: for this dataset that is
# 159,738 x 30,177 float32 = 19.3 GB, which does not fit alongside the
# sparse counts/log_norm layers in a typical 16-32 GB machine.
#
# PCA only ever uses the HVGs (use_highly_variable=True), and scaling is
# per-gene, so scaling genes outside the HVG set cannot affect the HVG
# columns. Scaling an HVG-only copy therefore yields an IDENTICAL PCA at
# ~1/15th the memory (159,738 x N_TOP_HVG).
#
# adata.X is left holding log-normalised values. Every downstream script
# (02, 03, 04) previously began by restoring X from layers['log_norm'],
# so leaving it unscaled changes nothing for them.
_hvg_mask = adata.var["highly_variable"].values
_scaled = adata[:, _hvg_mask].copy()
sc.pp.scale(_scaled, max_value=10)
print(f"  Scaled HVG subset for PCA: {_scaled.shape[0]:,} x {_scaled.shape[1]:,}")

sc.tl.pca(_scaled, n_comps=config.N_PCS_COMPUTE)

# Carry the PCA back onto the full object.
adata.obsm["X_pca"] = _scaled.obsm["X_pca"]
adata.uns["pca"] = _scaled.uns["pca"]

# Expand the loadings back to full gene space so they stay interpretable;
# genes outside the HVG set get zero loading, which is what PCA restricted
# to HVGs implies.
import numpy as _np
_pcs_full = _np.zeros((adata.n_vars, _scaled.varm["PCs"].shape[1]),
                      dtype=_scaled.varm["PCs"].dtype)
_pcs_full[_hvg_mask, :] = _scaled.varm["PCs"]
adata.varm["PCs"] = _pcs_full

del _scaled, _pcs_full
print(f"  PCA computed ({config.N_PCS_COMPUTE} components).")

# Elbow plot — helps decide how many PCs to use for the neighbour graph
fig2, ax2 = plt.subplots(figsize=(7, 4))
variance_ratio = adata.uns["pca"]["variance_ratio"]
ax2.plot(range(1, len(variance_ratio) + 1), variance_ratio, "o-", markersize=4)
ax2.axvline(config.N_PCS_USE, color="red", linestyle="--",
            label=f"N_PCS_USE = {config.N_PCS_USE}")
ax2.set_xlabel("Principal component")
ax2.set_ylabel("Variance explained (ratio)")
ax2.set_title("PCA — variance ratio (elbow plot)")
ax2.legend()
plt.tight_layout()
utils.save_fig(fig2, os.path.join(config.FIGURES_DIR, "01b_pca_variance_ratio.png"))

# ── 11. Save ──────────────────────────────────────────────────────
out_path = os.path.join(config.DATA_DIR, "01_preprocessed.h5ad")
adata.write_h5ad(out_path)

utils.print_section("Step 1 complete")
print(f"  Output : {out_path}")
utils.summarise_adata(adata)
print()
if config.ASTROCYTES_ONLY:
    print("  ASTROCYTES_ONLY = True")
    print("  Next step → run  03_astrocyte_subcluster.py")
else:
    print("  ASTROCYTES_ONLY = False")
    print("  Next step → run  02_cluster_annotate.py")
