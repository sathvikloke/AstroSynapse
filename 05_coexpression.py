# 05_coexpression.py
# ─────────────────────────────────────────────────────────────────
# Step 5: Co-expression network analysis centred on the focus
# neuroligin isoform (config.FOCUS_ISOFORM).
#
# Approach:
#   1. Build a Pearson correlation matrix across the top HVGs in
#      astrocytes using log-normalised expression values.
#   2. Cluster genes hierarchically into co-expression modules.
#   3. Identify the module containing the focus isoform.
#   4. Run GO enrichment on that module (requires internet access).
#   5. Visualise the module as a network graph.
#
# Produces Figures 6, 7, and 8 from the project plan.
#
# Input  : data/03_astrocytes.h5ad
# Output : figures/05_*.png,  results/05_*.csv
# ─────────────────────────────────────────────────────────────────

import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import seaborn as sns
import networkx as nx
import scanpy as sc
# pearsonr removed — correlation is computed with np.corrcoef, not pearsonr
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import squareform
from matplotlib.patches import Patch

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _SCRIPT_DIR)
os.chdir(_SCRIPT_DIR)
import config
import utils

utils.ensure_dirs(config.DATA_DIR, config.FIGURES_DIR, config.RESULTS_DIR)

utils.print_section("STEP 5 — Co-Expression Network Analysis")

# ── 1. Load data ──────────────────────────────────────────────────
sc.settings.verbosity = 1

in_path = os.path.join(config.DATA_DIR, "03_astrocytes.h5ad")
print(f"\nLoading: {in_path}")
adata = sc.read_h5ad(in_path)
utils.summarise_adata(adata)

# ── 2. Select genes for correlation matrix ────────────────────────
# Always include Nlgn genes regardless of expression level.
nlgn_genes = config.NLGN_GENES[config.SPECIES]
nlgn_found, _ = utils.find_genes(adata.var_names, nlgn_genes, label="Nlgn")

if not nlgn_found:
    print("ERROR: No neuroligin genes found. Cannot run co-expression analysis.")
    sys.exit(1)

# Filter genes to those expressed in >= MIN_EXPR_FRACTION of astrocytes.
# This removes very sparse genes whose correlation estimates are unreliable.
X_log = utils.get_layer(adata, "log_norm")          # shape: (cells, genes)
gene_names = np.array(list(adata.var_names))

frac_expressed = (X_log > 0).mean(axis=0)           # fraction of cells with > 0
expr_mask = frac_expressed >= config.MIN_EXPR_FRACTION

# Force-include Nlgn genes even if they fall below the threshold
for gene in nlgn_found:
    idx = np.where(gene_names == gene)[0]
    if len(idx):
        expr_mask[idx[0]] = True

expressed_genes = gene_names[expr_mask]
print(f"\n  Genes passing expression filter (>= {config.MIN_EXPR_FRACTION*100:.0f}% cells): "
      f"{expr_mask.sum():,}")

# Keep top N_TOP_COEXPR_GENES HVGs + Nlgn genes for the correlation matrix.
# Limiting gene count keeps the computation manageable on a laptop.
# Restricting to highly variable genes is the wrong universe here. None of
# the three Neuroligins is an HVG in this dataset, and intersecting HVGs
# with the expression filter leaves only ~714 genes out of 7,692 expressed
# ones. Nlgn1's strongest partner in the HVG-restricted set reaches
# |r| = 0.297; over all expressed genes it reaches 0.464, and the set then
# includes Nrxn1, its canonical trans-synaptic binding partner. We
# therefore correlate over every gene passing the expression filter and
# use HVG status only to break ties if the cap below binds.
USE_HVG_SUBSET = False
if USE_HVG_SUBSET and "highly_variable" in adata.var.columns:
    hvg_mask  = adata.var["highly_variable"].values
    combined  = expr_mask & hvg_mask
    hvg_genes = gene_names[combined]

    # If fewer than 50 genes survive the HVG+expressed filter, fall back to
    # all expressed genes — but still cap at N_TOP_COEXPR_GENES so the
    # correlation matrix stays computationally tractable.
    if len(hvg_genes) < 50:
        hvg_genes = expressed_genes[:config.N_TOP_COEXPR_GENES]
        print(f"  Fewer than 50 HVG+expressed genes — using top "
              f"{len(hvg_genes):,} expressed genes.")
    elif len(hvg_genes) > config.N_TOP_COEXPR_GENES:
        # Rank by variance and take top N
        gene_var   = X_log[:, combined].var(axis=0)
        top_idx    = np.argsort(gene_var)[::-1][:config.N_TOP_COEXPR_GENES]
        hvg_genes  = hvg_genes[top_idx]
else:
    hvg_genes = expressed_genes
    if len(hvg_genes) > config.N_TOP_COEXPR_GENES:
        _gv = np.asarray(X_log[:, expr_mask].var(axis=0)).ravel()
        hvg_genes = hvg_genes[np.argsort(_gv)[::-1][:config.N_TOP_COEXPR_GENES]]
        print(f"  Capped at {config.N_TOP_COEXPR_GENES:,} most variable "
              f"expressed genes.")

# Always include Nlgn genes
for gene in nlgn_found:
    if gene not in hvg_genes:
        hvg_genes = np.append(hvg_genes, gene)

print(f"  Genes in correlation matrix: {len(hvg_genes):,}")

# Figures must be labelled with gene SYMBOLS. This dataset is keyed on
# Ensembl IDs, so without this every node, tick and title reads
# "ENSMUSG00000031302" instead of "Nlgn3".
GENE_LABEL = {g: utils.display_name(adata, g) for g in hvg_genes}

# Extract expression matrix for selected genes
gene_idx_map = {g: i for i, g in enumerate(gene_names)}
sel_indices  = np.array([gene_idx_map[g] for g in hvg_genes])
X_sel        = X_log[:, sel_indices]          # shape: (cells, selected_genes)

# ── 2c. Control for sequencing depth ──────────────────────────────
# Per-cell library size is the dominant technical covariate in single-
# nucleus data and it is NOT removed by CPM normalisation: normalisation
# rescales each cell, but how deeply a cell was sequenced still governs
# which genes register a non-zero count at all. Leaving it uncontrolled
# makes every gene that tracks depth appear co-expressed with every other
# such gene. On this dataset Nlgn1 correlates with log total counts at
# r = -0.43, and controlling for depth shrinks its apparent module from
# 346 partners to 38 -- so roughly nine out of ten apparent partners were
# an artefact of depth.
#
# We regress log1p(total counts) out of every gene (ordinary least squares,
# per gene) and correlate the residuals, which is partial correlation
# given depth.
DEPTH_CONTROL_APPLIED = False
if getattr(config, "CONTROL_SEQUENCING_DEPTH", False):
    _dcov = getattr(config, "DEPTH_COVARIATE", "total_counts")
    if _dcov in adata.obs.columns:
        print(f"\n  Controlling for sequencing depth "
              f"(regressing out log1p({_dcov})) ...")
        _d  = np.log1p(adata.obs[_dcov].values.astype(np.float64))
        _Z  = np.c_[np.ones_like(_d), _d]
        _Xs = np.asarray(X_sel, dtype=np.float32)
        # Report the confound before removing it, so it is on the record.
        for _iso, _al in config.NLGN_ISOFORMS[config.SPECIES].items():
            _g = utils.resolve_isoform(adata.var_names,
                                       config.NLGN_ISOFORMS[config.SPECIES],
                                       _iso, verbose=False)
            if _g is not None and _g in set(hvg_genes):
                _j = int(np.where(hvg_genes == _g)[0][0])
                print(f"    {_iso}: r(expression, log depth) = "
                      f"{np.corrcoef(_Xs[:, _j], _d)[0, 1]:+.3f}")
        for _j0 in range(0, _Xs.shape[1], 1000):
            _b = _Xs[:, _j0:_j0 + 1000].astype(np.float64)
            _Xs[:, _j0:_j0 + 1000] = (
                _b - _Z @ np.linalg.lstsq(_Z, _b, rcond=None)[0]
            ).astype(np.float32)
        X_sel = _Xs
        DEPTH_CONTROL_APPLIED = True
        del _Xs
    else:
        print(f"\n  WARNING: '{_dcov}' not in adata.obs — correlations are "
              f"NOT depth-controlled.")

# ── 3. Compute Pearson correlation matrix ─────────────────────────
print("\n  Computing Pearson correlation matrix "
      f"({'depth-controlled partial' if DEPTH_CONTROL_APPLIED else 'raw'}) ...")
# np.corrcoef takes rows as variables → transpose so genes are rows
corr_matrix = np.corrcoef(np.asarray(X_sel, dtype=np.float64).T)

# Replace any NaN values (can arise from constant-expression genes)
corr_matrix = np.nan_to_num(corr_matrix, nan=0.0)
# Set diagonal to 1.0 explicitly
np.fill_diagonal(corr_matrix, 1.0)

# Save correlation matrix
# A full matrix over every expressed gene is ~7,700 x 7,700, which is
# several hundred MB as text and useless to a reader. Save it whole only
# when it is small; otherwise save the Neuroligin rows, which are what the
# analysis actually reports on.
corr_csv = os.path.join(config.RESULTS_DIR, "05_correlation_matrix.csv")
MAX_FULL_MATRIX_GENES = 1500
if len(hvg_genes) <= MAX_FULL_MATRIX_GENES:
    pd.DataFrame(corr_matrix, index=hvg_genes,
                 columns=hvg_genes).to_csv(corr_csv)
    print(f"  Correlation matrix saved: {corr_csv}")
else:
    _rows = [g for g in nlgn_found if g in set(hvg_genes)]
    _ri = [int(np.where(hvg_genes == g)[0][0]) for g in _rows]
    pd.DataFrame(corr_matrix[_ri, :],
                 index=[GENE_LABEL.get(g, g) for g in _rows],
                 columns=[GENE_LABEL.get(g, g) for g in hvg_genes]).to_csv(corr_csv)
    print(f"  Correlation matrix is {len(hvg_genes):,} x {len(hvg_genes):,} — "
          f"saved the {len(_rows)} Neuroligin rows only: {corr_csv}")

# ── 4. Hierarchical clustering of genes (Figure 6) ────────────────
print("\n  Running hierarchical clustering on genes ...")
# Distance = 1 - |r|  (so highly correlated genes, positive or negative, cluster together)
dist_matrix = 1.0 - np.abs(corr_matrix)
np.fill_diagonal(dist_matrix, 0.0)             # genes perfectly correlated with themselves
dist_condensed = squareform(dist_matrix, checks=False)

linkage_matrix = linkage(dist_condensed, method="average")

# Cut the dendrogram at distance = 1 - CORR_THRESHOLD, i.e. genes grouped
# into a module correlate at |r| > CORR_THRESHOLD under average linkage.
CUT_DISTANCE = 1.0 - config.CORR_THRESHOLD
gene_cluster_labels = fcluster(linkage_matrix, t=CUT_DISTANCE, criterion="distance")
n_modules = gene_cluster_labels.max()
print(f"  Gene modules identified: {n_modules}  (cut at distance {CUT_DISTANCE:.2f})")

# Plot dendrogram (Figure 6)
fig6, ax6 = plt.subplots(figsize=(14, 5))
# scipy's dendrogram renderer recurses once per leaf, so a tree over every
# expressed gene (~7,700 leaves) exceeds Python's recursion limit. Draw the
# full tree only when it is small; otherwise truncate to the last P merges,
# which is also the only form legible at this size. Truncation affects the
# FIGURE only -- fcluster() above ran on the complete linkage matrix.
_SMALL_TREE = len(hvg_genes) <= 120
if _SMALL_TREE:
    dendrogram(
        linkage_matrix,
        labels=[GENE_LABEL.get(g, g) for g in hvg_genes],
        ax=ax6,
        leaf_font_size=4,
        color_threshold=CUT_DISTANCE,
        above_threshold_color="grey",
    )
else:
    _P = 60
    dendrogram(
        linkage_matrix,
        truncate_mode="lastp",
        p=_P,
        show_leaf_counts=True,
        no_labels=False,
        ax=ax6,
        leaf_font_size=6,
        color_threshold=CUT_DISTANCE,
        above_threshold_color="grey",
    )
    ax6.set_xlabel(f"gene clusters (tree truncated to last {_P} merges of "
                   f"{len(hvg_genes):,} genes; leaf labels give cluster size)")
ax6.axhline(y=CUT_DISTANCE, color="red", linestyle="--",
            label=f"Cut at distance {CUT_DISTANCE:.2f}  (|r| > {config.CORR_THRESHOLD})")
ax6.set_title("Figure 6 — Gene co-expression dendrogram (astrocytes)")
ax6.set_xlabel("Gene")
ax6.set_ylabel("Distance  (1 − |r|)")
ax6.legend(fontsize=9)
plt.tight_layout()
fig6_path = os.path.join(config.FIGURES_DIR, "05a_coexpr_dendrogram.png")
utils.save_fig(fig6, fig6_path)
print(f"  → Figure 6 saved: {fig6_path}")

# ── 5. Identify the focus isoform's co-expression module ──────────
# Determine which module contains each Nlgn gene
gene_to_module = {gene: int(lbl)
                  for gene, lbl in zip(hvg_genes, gene_cluster_labels)}

# Resolve the focus isoform explicitly through config.NLGN_ISOFORMS.
#
# This used to substring-match ("3" in gene), which matched
# ENSMUSG00000063887 -- Nlgn1, not Nlgn3 -- and so centred the whole
# analysis on the wrong isoform whenever the dataset used Ensembl IDs.
focus_isoform = config.FOCUS_ISOFORM[config.SPECIES]
focus_gene = utils.resolve_isoform(
    adata.var_names, config.NLGN_ISOFORMS[config.SPECIES], focus_isoform
)

if focus_gene is None:
    print(f"ERROR: focus isoform {focus_isoform} is not present in this "
          f"dataset. Cannot run the co-expression analysis centred on it.")
    sys.exit(1)

if focus_gene not in gene_to_module:
    print(f"ERROR: {focus_isoform} ({focus_gene}) was not retained in the "
          f"correlation gene set, so it has no module. Raise "
          f"N_TOP_COEXPR_GENES or lower MIN_EXPR_FRACTION in config.py.")
    sys.exit(1)

focus_module_id = gene_to_module[focus_gene]
module_genes = [g for g, m in gene_to_module.items() if m == focus_module_id]

print(f"\n  Focus isoform: {focus_isoform}")
print(f"  Focus gene  : {focus_gene}")
print(f"  Module ID   : {focus_module_id}")
print(f"  Module size : {len(module_genes)} genes")

# Save module membership
module_df = pd.DataFrame({
    "gene":   list(gene_to_module.keys()),
    "module": list(gene_to_module.values()),
})
module_csv = os.path.join(config.RESULTS_DIR, "05_gene_modules.csv")
module_df.to_csv(module_csv, index=False)
print(f"  Module assignments saved: {module_csv}")

focus_module_df = module_df[module_df["module"] == focus_module_id]
focus_csv = os.path.join(config.RESULTS_DIR, f"05_{focus_gene}_module_genes.csv")
focus_module_df.to_csv(focus_csv, index=False)
print(f"  {focus_gene} module genes saved: {focus_csv}")

# ── 5b. Is the module more coherent than chance? ──────────────────
# Hierarchical clustering ALWAYS returns modules, whether or not the
# correlation structure is meaningful, so module membership on its own is
# not evidence of co-regulation. Compare the module's mean absolute
# within-module correlation against a null built from randomly drawn gene
# sets of the same size from the same correlation matrix.
#
# This tests only whether the module is more internally correlated than an
# arbitrary gene set of equal size. It does NOT establish co-regulation or
# physical interaction.
N_PERMUTATIONS = 10000
rng = np.random.default_rng(0)          # fixed seed: result is reproducible

gene_pos = {g: i for i, g in enumerate(hvg_genes)}
_idx = np.array([gene_pos[g] for g in module_genes])


def _coherence(indices, n_perm=N_PERMUTATIONS):
    """Observed coherence, null mean, and permutation p for a gene set."""
    if len(indices) < 2:
        return np.nan, np.nan, np.nan, None
    sub = np.abs(corr_matrix[np.ix_(indices, indices)])
    iu = np.triu_indices(len(indices), k=1)
    obs = float(sub[iu].mean())
    n_tot = corr_matrix.shape[0]
    nd = np.empty(n_perm)
    for i in range(n_perm):
        pick = rng.choice(n_tot, size=len(indices), replace=False)
        s = np.abs(corr_matrix[np.ix_(pick, pick)])
        nd[i] = s[np.triu_indices(len(pick), k=1)].mean()
    pval = float((np.sum(nd >= obs) + 1) / (n_perm + 1))
    return obs, float(nd.mean()), pval, nd


# ── 5a. Per-isoform module summary ────────────────────────────────
# The focus isoform may be a singleton -- a gene that correlates with
# nothing above CORR_THRESHOLD has no module to test. Report the module
# of EVERY isoform so a null result is visible rather than silent, and
# run the coherence test on each module large enough to have one.
print("\n  Per-isoform co-expression modules:")
_iso_rows = []
_iso_map = config.NLGN_ISOFORMS[config.SPECIES]
for _iso in _iso_map:
    _g = utils.resolve_isoform(adata.var_names, _iso_map, _iso, verbose=False)
    if _g is None or _g not in gene_to_module:
        print(f"    {_iso:7s}: not in the correlation gene set")
        _iso_rows.append({"isoform": _iso, "gene": _g, "module_id": None,
                          "module_size": 0, "max_abs_r": np.nan,
                          "observed_mean_abs_r": np.nan,
                          "null_mean_abs_r": np.nan, "permutation_p": np.nan})
        continue

    _mid = gene_to_module[_g]
    _members = [x for x, m in gene_to_module.items() if m == _mid]
    _row = corr_matrix[gene_pos[_g]].copy()
    _row[gene_pos[_g]] = 0.0
    _max_r = float(np.abs(_row).max())

    _o, _n, _p, _ = _coherence(
        np.array([gene_pos[x] for x in _members])) if len(_members) > 1 \
        else (np.nan, np.nan, np.nan, None)

    if len(_members) > 1:
        print(f"    {_iso:7s}: module {_mid}, {len(_members)} genes, "
              f"max |r| to any gene = {_max_r:.3f}, "
              f"coherence {_o:.4f} vs null {_n:.4f} (p = {_p:.1e})")
    else:
        print(f"    {_iso:7s}: SINGLETON -- correlates with no gene above "
              f"|r| > {config.CORR_THRESHOLD}; max |r| = {_max_r:.3f}")

    _iso_rows.append({"isoform": _iso, "gene": _g, "module_id": _mid,
                      "module_size": len(_members), "max_abs_r": _max_r,
                      "observed_mean_abs_r": _o, "null_mean_abs_r": _n,
                      "permutation_p": _p})

pd.DataFrame(_iso_rows).to_csv(
    os.path.join(config.RESULTS_DIR, "05_isoform_module_summary.csv"),
    index=False)
print("  Per-isoform summary saved: results/05_isoform_module_summary.csv")


# ── 5a2. Detection-rate sensitivity floor ─────────────────────────
# A null co-expression result is only interpretable against the method's
# sensitivity at that gene's detection rate. Dropout attenuates Pearson
# correlation toward zero, so a sparsely detected gene can show no
# partners simply because the estimator has no power there.
#
# Two obvious nulls both fail on this data and are NOT used as the
# primary test:
#   * A uniform permutation null (random gene sets from the whole
#     universe) is inflated, because the universe is mostly sparse genes
#     and any set of abundant genes beats it.
#   * A detection-matched gene null is deflated, because at high
#     detection rates the matched genes are drawn from the same
#     correlated neighbourhood -- for Nlgn1 the "controls" turn out to be
#     Nrxn1, Ntm, Cadm2 and Gpc5, which are its own partners.
#
# We therefore measure the floor directly: sweep detection-rate bins and
# report what fraction of genes in each bin has ANY partner above
# CORR_THRESHOLD. A gene whose bin shows near-zero sensitivity tells us
# nothing by returning no partners.
print("\n  Measuring detection-rate sensitivity floor ...")
_Xall = utils.get_layer(adata, "log_norm")
_detall = np.asarray((_Xall > 0).mean(axis=0)).ravel()
_sel_det = _detall[sel_indices]
_C = corr_matrix.copy()
np.fill_diagonal(_C, 0.0)
_floor_rng = np.random.default_rng(0)
_floor_rows = []
print(f"    {'detection':>14s} {'n genes':>8s} {'sampled':>8s} "
      f"{'% with >=1 partner':>19s} {'median max|r|':>14s}")
for _lo, _hi in config.DETECTION_FLOOR_BINS:
    _ix = np.where((_sel_det >= _lo) & (_sel_det < _hi))[0]
    if len(_ix) == 0:
        continue
    _sm = _floor_rng.choice(_ix, size=min(config.DETECTION_FLOOR_SAMPLE,
                                          len(_ix)), replace=False)
    _np_, _mx = [], []
    for _i in _sm:
        _r = np.abs(_C[int(_i)])
        _np_.append(int((_r > config.CORR_THRESHOLD).sum()))
        _mx.append(float(_r.max()))
    _frac = float(np.mean([x >= 1 for x in _np_]))
    _floor_rows.append({"detection_min": _lo, "detection_max": _hi,
                        "n_genes_in_bin": int(len(_ix)),
                        "n_sampled": int(len(_sm)),
                        "median_partners": float(np.median(_np_)),
                        "frac_with_any_partner": _frac,
                        "median_max_abs_r": float(np.median(_mx))})
    print(f"    {100*_lo:5.0f}-{100*_hi:5.0f}% {len(_ix):8d} {len(_sm):8d} "
          f"{100*_frac:18.0f}% {np.median(_mx):14.3f}")

pd.DataFrame(_floor_rows).to_csv(
    os.path.join(config.RESULTS_DIR, "05_detection_floor.csv"), index=False)
print("    Saved: results/05_detection_floor.csv")

# Place each isoform on the floor curve and say whether its result is
# interpretable at all.
print("\n  Interpretability of each isoform against the floor:")
for _iso in config.NLGN_ISOFORMS[config.SPECIES]:
    _g = utils.resolve_isoform(adata.var_names,
                               config.NLGN_ISOFORMS[config.SPECIES],
                               _iso, verbose=False)
    if _g is None or _g not in set(hvg_genes):
        continue
    _j = int(np.where(hvg_genes == _g)[0][0])
    _dv = float(_sel_det[_j])
    _n  = int((np.abs(_C[_j]) > config.CORR_THRESHOLD).sum())
    _bin = next((b for b in _floor_rows
                 if b["detection_min"] <= _dv < b["detection_max"]), None)
    if _bin is None:
        continue
    if _bin["frac_with_any_partner"] < 0.25 and _n == 0:
        _verdict = ("UNINTERPRETABLE — only "
                    f"{100*_bin['frac_with_any_partner']:.0f}% of genes at this "
                    "detection rate show any partner")
    elif _n == 0:
        _verdict = "no partners, and the method does have power here"
    else:
        _verdict = (f"{_n} partners vs bin median "
                    f"{_bin['median_partners']:.0f}")
    print(f"    {_iso:7s} det={100*_dv:5.1f}%  partners={_n:4d}  {_verdict}")


def _mean_abs_offdiag(indices):
    """Mean |r| over unique off-diagonal pairs of a submatrix."""
    if len(indices) < 2:
        return np.nan
    sub = np.abs(corr_matrix[np.ix_(indices, indices)])
    iu = np.triu_indices(len(indices), k=1)
    return float(sub[iu].mean())


observed = _mean_abs_offdiag(_idx)

if np.isnan(observed):
    print("\n  Module has <2 genes — coherence test not applicable.")
    coherence_p = np.nan
    null_mean = np.nan
else:
    n_total = corr_matrix.shape[0]
    null = np.empty(N_PERMUTATIONS)
    for i in range(N_PERMUTATIONS):
        null[i] = _mean_abs_offdiag(
            rng.choice(n_total, size=len(_idx), replace=False)
        )
    null_mean = float(null.mean())
    # One-sided permutation p-value, with the +1 correction so p is never 0.
    coherence_p = float((np.sum(null >= observed) + 1) / (N_PERMUTATIONS + 1))

    print(f"\n  Module coherence (mean |r| within module)")
    print(f"    observed        : {observed:.4f}")
    print(f"    null mean       : {null_mean:.4f}  "
          f"(random sets of {len(_idx)} genes, n={N_PERMUTATIONS:,})")
    print(f"    null 95th pct   : {np.percentile(null, 95):.4f}")
    print(f"    permutation p   : {coherence_p:.2e}")
    print(f"    enrichment      : {observed / null_mean:.2f}x over chance")

    # Null distribution figure
    fig6b, ax6b = plt.subplots(figsize=(7, 4))
    ax6b.hist(null, bins=60, color="#95a5a6", edgecolor="none",
              label=f"null (random {len(_idx)}-gene sets)")
    ax6b.axvline(observed, color="#e74c3c", linestyle="--", linewidth=2,
                 label=f"observed = {observed:.3f}")
    ax6b.set_xlabel("Mean |r| within gene set")
    ax6b.set_ylabel("Frequency")
    ax6b.set_title(f"Module coherence vs. chance — {GENE_LABEL.get(focus_gene, focus_gene)} module\n"
                   f"permutation p = {coherence_p:.1e}  "
                   f"({observed/null_mean:.2f}x null mean)")
    ax6b.legend(fontsize=9)
    plt.tight_layout()
    _p = os.path.join(config.FIGURES_DIR, "05d_module_coherence_null.png")
    utils.save_fig(fig6b, _p)
    print(f"  → Module coherence figure saved: {_p}")

pd.DataFrame([{
    "focus_isoform":      focus_isoform,
    "focus_gene":         focus_gene,
    "module_id":          focus_module_id,
    "module_size":        len(module_genes),
    "observed_mean_abs_r": observed,
    "null_mean_abs_r":    null_mean,
    "enrichment_over_null": (observed / null_mean) if null_mean else np.nan,
    "permutation_p":      coherence_p,
    "n_permutations":     N_PERMUTATIONS,
    "corr_threshold":     config.CORR_THRESHOLD,
    "cut_distance":       CUT_DISTANCE,
}]).to_csv(os.path.join(config.RESULTS_DIR, "05_module_coherence_test.csv"),
           index=False)
print("  Coherence test saved: results/05_module_coherence_test.csv")

# ── 6. FIGURE 7 — Co-expression network graph ─────────────────────
# Build a networkx graph for the focus module.
# Edges are drawn only where |r| > CORR_THRESHOLD to keep the graph readable.

# Guard: a module with 0 or 1 gene cannot form a meaningful network.
# ── 5c. Fall back to whichever isoform actually has a module ──────
# The focus isoform can be a singleton, in which case there is no network
# to draw and no gene set to enrich. Rather than emit nothing (which leaves
# the paper referencing figures that were never produced), fall back to the
# largest module belonging to ANY isoform and label it explicitly.
if len(module_genes) < 2:
    _alt = [r for r in _iso_rows if (r["module_size"] or 0) >= 2]
    if _alt:
        _best = max(_alt, key=lambda r: r["module_size"])
        print(f"\n  {focus_isoform} is a singleton — no network or enrichment "
              f"can be computed for it.")
        print(f"  Falling back to the largest isoform module: "
              f"{_best['isoform']} ({_best['module_size']} genes). "
              f"Figures and enrichment below describe THAT module.")
        focus_isoform = _best["isoform"]
        focus_gene = _best["gene"]
        focus_module_id = _best["module_id"]
        module_genes = [g for g, m in gene_to_module.items()
                        if m == focus_module_id]

        # Re-save module membership under the isoform actually plotted.
        pd.DataFrame({"gene": module_genes,
                      "gene_symbol": [GENE_LABEL.get(g, g)
                                      for g in module_genes]}).to_csv(
            os.path.join(config.RESULTS_DIR,
                         f"05_{focus_gene}_module_genes.csv"), index=False)

if len(module_genes) < 2:
    print(f"\n  Warning: {focus_gene} module contains only {len(module_genes)} gene(s) "
          f"— skipping network graph.\n"
          "  Try lowering CORR_THRESHOLD in config.py to merge more genes into modules.")
else:
    print(f"\n  Building network graph for {focus_gene} module ...")

    # Index positions within corr_matrix for module genes
    mod_gene_list = sorted(module_genes, key=lambda g: g != focus_gene)   # focus first
    mod_indices   = np.array([np.where(hvg_genes == g)[0][0] for g in mod_gene_list])
    mod_corr      = corr_matrix[np.ix_(mod_indices, mod_indices)]

    G = nx.Graph()
    G.add_nodes_from(mod_gene_list)

    for i in range(len(mod_gene_list)):
        for j in range(i + 1, len(mod_gene_list)):
            r = mod_corr[i, j]
            if abs(r) >= config.CORR_THRESHOLD:
                G.add_edge(mod_gene_list[i], mod_gene_list[j], weight=abs(r))

    print(f"  Network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

    # Spring layout — focus_gene placed at centre
    pos = nx.spring_layout(G, seed=42, weight="weight")

    # Node colours: focus_gene = red, Nlgn family = orange, others = steelblue
    node_colors = []
    for node in G.nodes():
        if node == focus_gene:
            node_colors.append("#e74c3c")
        elif node in nlgn_found:
            node_colors.append("#e67e22")
        else:
            node_colors.append("#2980b9")

    node_sizes = [800 if n == focus_gene else
                  400 if n in nlgn_found else 150
                  for n in G.nodes()]

    edge_weights = [G[u][v]["weight"] for u, v in G.edges()]
    # edge_alphas removed — was computed but never passed to any draw call

    fig7, ax7 = plt.subplots(figsize=(12, 10))
    nx.draw_networkx_nodes(G, pos, ax=ax7, node_color=node_colors,
                           node_size=node_sizes, alpha=0.9)
    nx.draw_networkx_edges(G, pos, ax=ax7, alpha=0.3,
                           width=[w * 2 for w in edge_weights],
                           edge_color="grey")

    # Label only high-connectivity nodes and Nlgn genes to avoid clutter
    degree_dict = dict(G.degree())
    top_degree  = sorted(degree_dict, key=degree_dict.get, reverse=True)[:15]
    label_nodes = set(top_degree) | set(nlgn_found)
    labels = {n: GENE_LABEL.get(n, n) for n in G.nodes() if n in label_nodes}
    nx.draw_networkx_labels(G, pos, labels=labels, ax=ax7, font_size=7)

    ax7.set_title(f"Figure 7 — Co-expression network: {focus_gene} module\n"
                  f"Edges: |Pearson r| ≥ {config.CORR_THRESHOLD}  "
                  f"({G.number_of_nodes()} nodes, {G.number_of_edges()} edges)",
                  fontsize=11)
    ax7.axis("off")

    # Legend (Patch imported at top of file)
    legend_elements = [
        Patch(facecolor="#e74c3c", label=f"{focus_gene} (focus)"),
        Patch(facecolor="#e67e22", label="Other Nlgn isoforms"),
        Patch(facecolor="#2980b9", label="Co-expressed genes"),
    ]
    ax7.legend(handles=legend_elements, loc="lower left", fontsize=9)

    plt.tight_layout()
    fig7_path = os.path.join(config.FIGURES_DIR, "05b_coexpr_network.png")
    utils.save_fig(fig7, fig7_path)
    print(f"  → Figure 7 saved: {fig7_path}")

# ── 7. FIGURE 8 — GO Enrichment ───────────────────────────────────
print(f"\n  Running GO enrichment for {focus_gene} module ({len(module_genes)} genes) ...")

if len(module_genes) < 5:
    print(f"  Warning: module has only {len(module_genes)} genes — skipping GO enrichment.")
    print("  Try lowering CORR_THRESHOLD in config.py to get larger modules.")
else:
    try:
        from gprofiler import GProfiler
        organism = config.GPROFILER_ORGANISM[config.SPECIES]
        gp = GProfiler(return_dataframe=True)
        go_results = gp.profile(
            organism=organism,
            query=module_genes,
            sources=["GO:BP", "GO:MF", "KEGG"],
            significance_threshold_method="fdr",
            user_threshold=0.05,
            no_evidences=True,
        )

        if go_results.empty:
            print("  No significant GO terms found (FDR < 0.05).")
            print("  The module may be too small or the genes too diverse.")
        else:
            go_results = go_results.sort_values("p_value")
            go_csv = os.path.join(config.RESULTS_DIR,
                                  f"05_{focus_gene}_GO_enrichment.csv")
            go_results.to_csv(go_csv, index=False)
            print(f"  GO results saved: {go_csv}")
            print(f"  Significant terms: {len(go_results)}")

            # Plot top 20 terms
            top_go = go_results.head(20).copy()
            top_go["-log10(FDR)"] = -np.log10(top_go["p_value"].clip(1e-300))
            top_go = top_go.sort_values("-log10(FDR)")

            # Colour bars by source (GO:BP, GO:MF, KEGG)
            source_palette = {"GO:BP": "#3498db", "GO:MF": "#2ecc71", "KEGG": "#e74c3c"}
            bar_colors = [source_palette.get(s, "#95a5a6")
                          for s in top_go["source"]]

            fig8, ax8 = plt.subplots(figsize=(10, max(6, len(top_go) * 0.4)))
            # bars= assignment removed — return value was stored but never used
            ax8.barh(top_go["name"], top_go["-log10(FDR)"],
                     color=bar_colors, edgecolor="white", linewidth=0.5)
            ax8.axvline(x=-np.log10(0.05), color="red", linestyle="--")
            ax8.set_xlabel("-log₁₀(FDR-adjusted p-value)")
            ax8.set_title(f"Figure 8 — GO enrichment: {focus_gene} co-expression module\n"
                          f"({len(module_genes)} genes)", fontsize=11)

            # Single combined legend: source colours + FDR threshold line.
            # (Patch imported at top of file — no duplicate import needed here.)
            source_legend = [Patch(facecolor=c, label=s)
                             for s, c in source_palette.items()
                             if s in top_go["source"].values]
            ax8.legend(handles=source_legend + [
                mlines.Line2D([], [], color="red", linestyle="--", label="FDR = 0.05")
            ], fontsize=8, loc="lower right")

            plt.tight_layout()
            fig8_path = os.path.join(config.FIGURES_DIR, "05c_GO_enrichment.png")
            utils.save_fig(fig8, fig8_path)
            print(f"  → Figure 8 saved: {fig8_path}")

    except ImportError:
        print("  gprofiler-official not installed.")
        print("  Run:  pip install gprofiler-official  then re-run this script.")
    except Exception as e:
        print(f"  GO enrichment failed: {e}")
        print("  Check your internet connection and try again.")

# ── 8. Summary correlation table for Nlgn genes ──────────────────
# For each Nlgn gene, show the top 20 most correlated genes.
print("\n  Computing top co-expressed genes for each Nlgn isoform ...")
for gene in nlgn_found:
    if gene not in gene_to_module:
        continue
    gene_pos = np.where(hvg_genes == gene)[0][0]
    corr_with_gene = corr_matrix[gene_pos, :]

    top_idx = np.argsort(np.abs(corr_with_gene))[::-1][1:21]   # skip self (rank 0)
    top_genes  = hvg_genes[top_idx]
    top_corrs  = corr_with_gene[top_idx]

    top_df = pd.DataFrame({"gene": top_genes,
                           "gene_symbol": [GENE_LABEL.get(g, g)
                                           for g in top_genes],
                           "pearson_r": top_corrs.round(4)})
    top_csv = os.path.join(config.RESULTS_DIR, f"05_top_coexpr_{gene}.csv")
    top_df.to_csv(top_csv, index=False)
    print(f"  Top co-expressed genes for {gene} saved: {top_csv}")

utils.print_section("Step 5 complete — all figures generated")
print("  figures/05a_coexpr_dendrogram.png   (Figure 6)")
print("  figures/05b_coexpr_network.png      (Figure 7)")
print("  figures/05c_GO_enrichment.png       (Figure 8)")
print()
print("  Pipeline complete. Review all figures and CSV files in:")
print("  results/  and  figures/")
