# 03_astrocyte_subcluster.py
# ─────────────────────────────────────────────────────────────────
# Step 3: Re-cluster astrocytes, annotate subtypes, produce UMAPs.
#
# Input  (ASTROCYTES_ONLY = True)  → data/01_preprocessed.h5ad
# Input  (ASTROCYTES_ONLY = False) → data/02_astrocytes.h5ad
# Output → data/03_astrocytes.h5ad
# ─────────────────────────────────────────────────────────────────

import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _SCRIPT_DIR)
os.chdir(_SCRIPT_DIR)
import config
import utils

sc.settings.verbosity = 2
sc.settings.figdir = config.FIGURES_DIR
utils.ensure_dirs(config.DATA_DIR, config.FIGURES_DIR, config.RESULTS_DIR)

utils.print_section("STEP 3 — Astrocyte Sub-clustering")

# ── 1. Load the correct input file ───────────────────────────────
if config.ASTROCYTES_ONLY:
    in_path = os.path.join(config.DATA_DIR, "01_preprocessed.h5ad")
    print(f"\nASTROCYTES_ONLY = True — loading: {in_path}")
    adata = sc.read_h5ad(in_path)
    # adata.X currently holds scaled values from step 1.
    # Restore log-normalised values for a clean re-analysis.
    adata.X = adata.layers["log_norm"].copy()
else:
    in_path = os.path.join(config.DATA_DIR, "02_astrocytes.h5ad")
    print(f"\nASTROCYTES_ONLY = False — loading: {in_path}")
    adata = sc.read_h5ad(in_path)
    # Step 2 already restored log_norm to .X when saving 02_astrocytes.h5ad

utils.summarise_adata(adata, label="input")

# ── 2. Re-identify HVGs on astrocytes only ────────────────────────
# HVGs from the full brain may differ from those that are variable
# specifically within the astrocyte population.
print("\nIdentifying HVGs within astrocytes ...")
sc.pp.highly_variable_genes(
    adata,
    n_top_genes=config.N_TOP_HVG,
    subset=False,
    flavor="seurat",
)
print(f"  HVGs: {adata.var['highly_variable'].sum():,}")

# ── 2b. Drop sex-linked genes from the HVG set ───────────────────
# Sex-linked genes are among the most variable genes in any mixed-sex
# dataset and dominate the leading PCs if retained, partitioning cells by
# donor sex rather than by astrocyte state. They are removed from the HVG
# set only -- they remain in the object and in all expression analyses.
if config.EXCLUDE_SEX_LINKED_FROM_HVG:
    _sex_genes = config.SEX_LINKED_GENES.get(config.SPECIES, [])

    # Match on symbols, which may live in var_names or in a symbol column.
    _symbol_cols = [c for c in adata.var.columns
                    if c.lower() in ("gene_symbol", "gene_symbols", "symbol",
                                     "feature_name", "gene_name", "gene_names")]
    if _symbol_cols:
        _symbols = adata.var[_symbol_cols[0]].astype(str)
    else:
        _symbols = pd.Series(adata.var_names, index=adata.var_names)

    _is_sex = _symbols.isin(_sex_genes).values
    _dropped = adata.var["highly_variable"].values & _is_sex
    _n_dropped = int(_dropped.sum())

    if _n_dropped:
        _names = sorted(_symbols[_dropped])
        adata.var["highly_variable"] = (
            adata.var["highly_variable"].values & ~_is_sex
        )
        print(f"  Excluded {_n_dropped} sex-linked gene(s) from HVGs: "
              f"{', '.join(_names)}")
        print(f"  HVGs after exclusion: "
              f"{adata.var['highly_variable'].sum():,}")
    else:
        print("  No sex-linked genes were among the HVGs.")

    adata.var["sex_linked"] = _is_sex

# Save the astrocyte log-norm layer again (needed by later scripts)
# adata.X is still log-norm at this point.
adata.layers["log_norm"] = adata.X.copy()

# ── 3. Scale and PCA (astrocyte-specific) ────────────────────────
# Scaling overwrites adata.X; log_norm layer is already saved above.
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=config.N_PCS_COMPUTE, use_highly_variable=True)
print(f"  PCA complete ({config.N_PCS_COMPUTE} components).")

# ── 4. Neighbour graph, UMAP, Leiden ─────────────────────────────
print(f"  Building neighbour graph (k={config.N_NEIGHBORS}, n_pcs={config.N_PCS_USE}) ...")
sc.pp.neighbors(adata, n_neighbors=config.N_NEIGHBORS, n_pcs=config.N_PCS_USE)

print("  Computing UMAP ...")
sc.tl.umap(adata)

print(f"  Leiden clustering (resolution = {config.LEIDEN_RES_ASTROCYTES}) ...")
# NOTE: scanpy >=1.10 changed the default Leiden flavour from "leidenalg"
# to "igraph", which partitions differently. The published results used the
# leidenalg flavour, so it is pinned explicitly here along with the seed --
# otherwise cluster count and membership drift with the scanpy version.
sc.tl.leiden(adata, resolution=config.LEIDEN_RES_ASTROCYTES,
             key_added="astrocyte_cluster",
             flavor="leidenalg", n_iterations=-1, random_state=0)
n_clusters = adata.obs["astrocyte_cluster"].nunique()
print(f"  Astrocyte sub-clusters found: {n_clusters}")

# ── 5. Plot raw UMAP (Figure 2) ───────────────────────────────────
fig, ax = plt.subplots(figsize=(8, 7))
sc.pl.umap(adata, color="astrocyte_cluster", ax=ax, show=False,
           title="Astrocyte sub-clusters (Leiden)")
plt.tight_layout()
utils.save_fig(fig, os.path.join(config.FIGURES_DIR, "03a_umap_astrocyte_clusters.png"))
print("  → Figure 2 saved: 03a_umap_astrocyte_clusters.png")

# ── 6. Subtype marker dot plot ────────────────────────────────────
subtype_markers = config.ASTROCYTE_SUBTYPE_MARKERS[config.SPECIES]

# Marker lists are gene SYMBOLS; this dataset's var_names are Ensembl IDs.
# Resolve through the symbol column, otherwise nothing matches and the dot
# plot is silently never produced -- which is what used to happen here.
markers_present = {}
symbol_of = {}
for subtype, gene_list in subtype_markers.items():
    found, _ = utils.resolve_symbols(adata, gene_list,
                                     verbose=True, label=subtype)
    if found:
        markers_present[subtype] = list(found.values())
        symbol_of.update({v: k for k, v in found.items()})

if markers_present:
    _n = sum(len(v) for v in markers_present.values())
    print(f"  Subtype markers resolved: {_n} gene(s) across "
          f"{len(markers_present)} subtype(s)")
    # BUG FIX: same dotplot layout issue as 02_cluster_annotate.py.
    # Use return_fig=True and save via the DotPlot object.
    dp = sc.pl.dotplot(
        adata,
        var_names=markers_present,
        groupby="astrocyte_cluster",
        show=False,
        return_fig=True,
        title="Astrocyte subtype markers",
    )
    # Relabel the gene axis with symbols; Ensembl IDs are unreadable.
    try:
        _ax = dp.get_axes()["mainplot_ax"]
        _ax.set_xticklabels(
            [symbol_of.get(t.get_text(), t.get_text())
             for t in _ax.get_xticklabels()],
            rotation=90, fontsize=8,
        )
    except Exception as _e:
        print(f"  (could not relabel dot plot axis: {_e})")

    dotplot_path = os.path.join(config.FIGURES_DIR, "03b_dotplot_subtype_markers.png")
    # Extract the backing figure through mainplot_ax for cross-version compatibility
    dp_fig = dp.get_axes()["mainplot_ax"].get_figure()
    utils.save_fig(dp_fig, dotplot_path)
    plt.close("all")
    print(f"  Saved: {dotplot_path}  — use to assign subtypes below.")

# ── 7. Per-cluster marker genes → CSV ────────────────────────────
print("\n  Computing per-cluster marker genes (Wilcoxon) ...")
# BUG FIX: adata.X is scaled at this point (after sc.pp.scale).
# layer="log_norm" ensures DE testing uses log-normalised expression values.
sc.tl.rank_genes_groups(adata, groupby="astrocyte_cluster",
                        method="wilcoxon", n_genes=20, layer="log_norm",
                        use_raw=False)

rows = []
for cluster in adata.obs["astrocyte_cluster"].cat.categories:
    genes  = adata.uns["rank_genes_groups"]["names"][cluster]
    scores = adata.uns["rank_genes_groups"]["scores"][cluster]
    pvals  = adata.uns["rank_genes_groups"]["pvals_adj"][cluster]
    for g, s, p in zip(genes, scores, pvals):
        rows.append({"cluster": cluster, "gene": g,
                     "score": float(s), "pval_adj": float(p)})

marker_df = pd.DataFrame(rows)
csv_path = os.path.join(config.RESULTS_DIR, "03_astrocyte_cluster_markers.csv")
marker_df.to_csv(csv_path, index=False)
print(f"  Marker genes saved: {csv_path}")

# ── 8. MANUAL SUBTYPE ANNOTATION — edit this dict ────────────────
# Inspect 03b_dotplot_subtype_markers.png and 03_astrocyte_cluster_markers.csv
# then assign each cluster to one of the subtype labels below.
#
# Available labels (from config.ASTROCYTE_SUBTYPE_MARKERS):
#   Grey_matter, White_matter, Bergmann_glia, Reactive, Perisynaptic
#   or "Unknown" if unsure.
#
# Example:
#   ASTRO_CLUSTER_TO_SUBTYPE = {"0": "Grey_matter", "1": "Perisynaptic", ...}

# IMPORTANT: this mapping is dataset-specific. Cluster IDs are assigned by
# Leiden and mean nothing across datasets -- cluster "3" in one dataset is
# unrelated to cluster "3" in another. The mapping below was derived from
# the Allen Brain Cell Atlas mouse primary motor cortex run described in
# the paper (7 clusters at LEIDEN_RES_ASTROCYTES = 0.4).
#
# Applying it to a different dataset silently mis-annotates cells, so
# ASTRO_DATASET_TAG records which dataset it belongs to and the check
# below refuses to run if the clusters found do not match.
ASTRO_DATASET_TAG = "biccn_mouse_m1_10x_nuclei_v3_broad"

# Derived from results/03_cluster_subtype_scores.csv and per-cluster
# marker expression. Percentages below are % of cells in that cluster with
# non-zero expression.
#
# IMPORTANT -- no reactive-gliosis population is present in this dataset.
# An earlier version of this mapping labelled cluster 3 "Reactive" on the
# strength of its high Gfap. Gfap is also the canonical fibrous/white-matter
# marker, and the injury-induced markers that distinguish genuine reactive
# astrocytes are absent from cluster 3: Lcn2 0.1%, C3 0.0%, Steap4 0.1%,
# Nes 1.2%, Serpina3n 10.0%. Cluster 3 additionally has high Myoc (96.7%),
# a white-matter marker, and LOW perisynaptic/grey-matter markers
# (Slc7a10 12.8%, Grip1 20.9%, Gria2 69.3%). That combination is fibrous
# white-matter astrocyte, not reactive gliosis -- as expected, since this is
# uninjured brain. Cluster 3 is therefore assigned to White_matter.
#
# The only genuinely activated population is cluster 6, which expresses
# interferon-stimulated genes (Ifit1 72%, Ifit3 84%, Stat1 82%, Stat2 86%,
# Isg15 56%) -- but it contains just 50 cells (0.3% of astrocytes), so any
# statistic computed for it is severely underpowered.
ASTRO_CLUSTER_TO_SUBTYPE = {
    "0": "Grey_matter",    # n=5937  Gria2 99%, Trpm3 100%, Slc7a10 89%, Gfap 6%
    "1": "Perisynaptic",   # n=5123  Grip1 80%, Slc7a10 90%, Grm3 100%, Gfap 8%
    "2": "White_matter",   # n=4097  Id3 75%, Clu 99%, Gfap 31%, Vim 27%
    "3": "White_matter",   # n=1684  Gfap 100%, Myoc 97%, Id3 100%; injury markers absent
    "4": "Grey_matter",    # n=609   Gria2 92%, Trpm3 86%, Slc7a10 83%, Hsd11b1+
    "5": "Grey_matter",    # n=294   Gria2 99%, Trpm3 99%, Gfap 16%; 99% female — see warning
    "6": "Interferon",     # n=50    Ifit1 72%, Ifit3 84%, Stat1 82%, Isg15 56%
}

if not ASTRO_CLUSTER_TO_SUBTYPE:
    print(
        "\n  *** ACTION REQUIRED ***\n"
        "  Fill in ASTRO_CLUSTER_TO_SUBTYPE after inspecting:\n"
        "    03b_dotplot_subtype_markers.png\n"
        "    results/03_astrocyte_cluster_markers.csv\n"
        "  Continuing with numeric cluster IDs as placeholders.\n"
    )
    ASTRO_CLUSTER_TO_SUBTYPE = {
        c: f"Cluster_{c}"
        for c in adata.obs["astrocyte_cluster"].cat.categories
    }

# ── Cluster diagnostics: subtype scores and sex composition ───────
# Score every cluster against the canonical subtype marker sets so the
# cluster -> subtype mapping rests on numbers rather than on eyeballing a
# dot plot, and report sex composition so a sex-driven partition cannot
# pass unnoticed.
_clusters = list(adata.obs["astrocyte_cluster"].cat.categories)
_X = utils.get_layer(adata, "log_norm")
_gene_pos = {g: i for i, g in enumerate(adata.var_names)}

_score_rows = []
for _subtype, _markers in config.ASTROCYTE_SUBTYPE_MARKERS[config.SPECIES].items():
    _found, _ = utils.resolve_symbols(adata, _markers,
                                      label=_subtype, verbose=False)
    if not _found:
        continue
    _cols = [_gene_pos[g] for g in _found.values()]
    # z-score each marker across cells, then average within cluster.
    _sub = _X[:, _cols]
    _z = (_sub - _sub.mean(axis=0)) / (_sub.std(axis=0) + 1e-9)
    for _c in _clusters:
        _m = (adata.obs["astrocyte_cluster"] == _c).values
        _score_rows.append({
            "cluster": _c,
            "subtype": _subtype,
            "score": float(_z[_m].mean()),
            "n_markers_found": len(_found),
        })

if _score_rows:
    _scores = pd.DataFrame(_score_rows)
    _wide = _scores.pivot(index="cluster", columns="subtype", values="score")
    print("\n  Canonical subtype scores (mean z-score of marker set):")
    print(_wide.round(3).to_string())
    print("\n  Best-scoring subtype per cluster:")
    for _c in _wide.index:
        _best = _wide.loc[_c].idxmax()
        _margin = _wide.loc[_c].max() - _wide.loc[_c].drop(_best).max()
        print(f"    cluster {_c}: {_best:16s} "
              f"(score {_wide.loc[_c, _best]:+.3f}, "
              f"margin {_margin:+.3f})")
    _wide.to_csv(os.path.join(config.RESULTS_DIR,
                              "03_cluster_subtype_scores.csv"))
    print("  Subtype scores saved: results/03_cluster_subtype_scores.csv")

_sex_cols = [c for c in adata.obs.columns if c.lower() == "sex"]
if _sex_cols:
    _ct = (adata.obs.groupby(["astrocyte_cluster", _sex_cols[0]],
                             observed=True).size().unstack(fill_value=0))
    _pct = (_ct.T / _ct.sum(axis=1)).T * 100.0
    print("\n  Sex composition per cluster:")
    _skewed = []
    for _c in _ct.index:
        _parts = ", ".join(f"{k} {_pct.loc[_c, k]:5.1f}%" for k in _ct.columns)
        _flag = ""
        if _pct.loc[_c].max() >= 90.0:
            _flag = "   <-- SEX-SKEWED"
            _skewed.append(_c)
        print(f"    cluster {_c}: n={_ct.loc[_c].sum():6,}   {_parts}{_flag}")
    _pct.round(2).to_csv(os.path.join(config.RESULTS_DIR,
                                      "03_cluster_sex_composition.csv"))
    if _skewed:
        print(f"\n  WARNING: cluster(s) {_skewed} are >=90% one sex. "
              f"Interpret subtype assignment and any downstream "
              f"differential expression for these clusters with care.")

del _X

# ── Guard: the mapping must match the clusters actually produced ──
# Without this, clusters absent from the mapping fall through .fillna()
# and become "Unknown", so a mismatched dataset still produces figures
# and a results table -- they are just wrong.
_found_clusters = set(adata.obs["astrocyte_cluster"].cat.categories)
_mapped_clusters = set(ASTRO_CLUSTER_TO_SUBTYPE)

if _found_clusters != _mapped_clusters:
    _unmapped = sorted(_found_clusters - _mapped_clusters, key=str)
    _stale    = sorted(_mapped_clusters - _found_clusters, key=str)
    print(
        "\n  *** CLUSTER MAPPING MISMATCH — ABORTING ***\n"
        f"  ASTRO_CLUSTER_TO_SUBTYPE was derived from: {ASTRO_DATASET_TAG}\n"
        f"  Clustering produced {len(_found_clusters)} cluster(s); the "
        f"mapping covers {len(_mapped_clusters)}.\n"
        f"    clusters with no subtype assigned : {_unmapped or 'none'}\n"
        f"    mapping entries with no cluster   : {_stale or 'none'}\n"
        "\n  Cluster IDs are not comparable across datasets. Re-derive the\n"
        "  mapping for THIS dataset by inspecting:\n"
        "    figures/03b_dotplot_subtype_markers.png\n"
        "    results/03_astrocyte_cluster_markers.csv\n"
        "  then update ASTRO_CLUSTER_TO_SUBTYPE and ASTRO_DATASET_TAG above.\n"
    )
    sys.exit(1)

print(f"  Cluster mapping OK: {len(_mapped_clusters)} clusters "
      f"({ASTRO_DATASET_TAG})")

adata.obs["astrocyte_subtype"] = (
    adata.obs["astrocyte_cluster"]
    .map(ASTRO_CLUSTER_TO_SUBTYPE)
    .astype(object)
    .fillna("Unknown")
    .astype("category")
)

# ── 9. Annotated UMAP (Figure 2 final) ───────────────────────────
fig3, ax3 = plt.subplots(figsize=(8, 7))
sc.pl.umap(adata, color="astrocyte_subtype", ax=ax3, show=False,
           title="Astrocyte subtypes")
plt.tight_layout()
utils.save_fig(fig3, os.path.join(config.FIGURES_DIR, "03c_umap_astrocyte_subtypes.png"))
print("  → Annotated Figure 2 saved: 03c_umap_astrocyte_subtypes.png")

# ── 10. Optional: UMAP by brain region ───────────────────────────
# If the dataset contains a region column, plot UMAP coloured by region.
region_cols = [c for c in adata.obs.columns
               if any(k in c.lower() for k in ["region", "area", "tissue", "brain"])]
if region_cols:
    region_col = region_cols[0]
    print(f"\n  Region column detected: '{region_col}' — plotting regional UMAP ...")
    fig4, ax4 = plt.subplots(figsize=(8, 7))
    sc.pl.umap(adata, color=region_col, ax=ax4, show=False,
               title=f"Astrocytes coloured by {region_col}")
    plt.tight_layout()
    utils.save_fig(fig4, os.path.join(config.FIGURES_DIR, "03d_umap_astrocyte_region.png"))
else:
    print("\n  No brain region column found in metadata — skipping regional UMAP.")
    print("  (If your dataset has region metadata under a different column name,")
    print("   add it to the region_cols search list above.)")

# ── 11. Save ──────────────────────────────────────────────────────
out_path = os.path.join(config.DATA_DIR, "03_astrocytes.h5ad")
adata.write_h5ad(out_path)

utils.print_section("Step 3 complete")
print(f"  Output : {out_path}")
utils.summarise_adata(adata)
print("\n  Next step → run  04_neuroligin_expression.py")
