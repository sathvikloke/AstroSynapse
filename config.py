# config.py
# ══════════════════════════════════════════════════════════════════
#  Neuroligin Isoform Expression Project — Central Configuration
#  Edit the USER SETTINGS section before running any script.
# ══════════════════════════════════════════════════════════════════

# ── USER SETTINGS ─────────────────────────────────────────────────

# Full path to your downloaded .h5ad file.
# See 00_download_instructions.txt for exact download steps.
# Dataset used for the results reported in the paper:
#   Collection : An integrated transcriptomic and epigenomic atlas of
#                mouse primary motor cortex cell types (BICCN)
#   Dataset    : 10X_nuclei_v3_Broad
#   Tissue     : primary motor cortex | Assay: 10x 3' v3
#   Nuclei     : 159,738
#   CellxGene  : collection ae1420fe-6630-46ed-8b3d-cc6056a66467
#                dataset    a9affc92-a291-4eb9-996f-147392132323
#   Download   : see 00_download_instructions.txt (Option B)
#
# This dataset carries ALL cell types, so ASTROCYTES_ONLY must be False
# and 02_cluster_annotate.py must run before 03_astrocyte_subcluster.py.
DATA_PATH = "data/brain_atlas.h5ad"

# "mouse" or "human"
SPECIES = "mouse"

# True  → your file already contains only astrocytes (e.g. Bayraktar 2020).
#          Script 02_cluster_annotate.py is NOT needed; start at 03.
# False → your file contains all brain cell types (e.g. Allen Brain Cell Atlas).
#          Run 02_cluster_annotate.py to identify and extract astrocytes first.
ASTROCYTES_ONLY = False

# ── DIRECTORIES (created automatically) ───────────────────────────
DATA_DIR    = "data"
FIGURES_DIR = "figures"
RESULTS_DIR = "results"

# ── QC THRESHOLDS ─────────────────────────────────────────────────
MIN_GENES_PER_CELL = 200    # cells expressing < 200 genes → likely empty droplets
MAX_GENES_PER_CELL = 6000   # cells expressing > 6000 genes → likely doublets
MIN_CELLS_PER_GENE = 3      # genes detected in < 3 cells → removed
MAX_MITO_PERCENT   = 10.0   # cells with > 10 % mitochondrial reads → likely damaged

# ── PREPROCESSING ─────────────────────────────────────────────────
N_TOP_HVG     = 2000   # highly variable genes used for PCA
N_PCS_COMPUTE = 50     # total PCs computed
N_PCS_USE     = 30     # PCs used to build the neighbour graph
N_NEIGHBORS   = 15     # k for the k-nearest-neighbour graph

# ── CLUSTERING ────────────────────────────────────────────────────
LEIDEN_RES_FULL       = 0.5   # resolution for whole-brain clustering
LEIDEN_RES_ASTROCYTES = 0.4   # resolution for astrocyte sub-clustering
                               # Tip: lower value → fewer, broader clusters

# ── GENES OF INTEREST ─────────────────────────────────────────────
# Neuroligin isoforms, keyed by isoform so downstream code can ask for a
# SPECIFIC isoform instead of substring-matching gene names.
#
# Substring matching is unsafe here: Ensembl IDs contain digits, so a test
# like `"3" in gene` matches ENSMUSG00000063887 (which is Nlgn1) and
# silently selects the wrong isoform. Always resolve through this map.
#
# Each entry lists the accepted aliases for that isoform, symbol first.
NLGN_ISOFORMS = {
    "mouse": {
        "Nlgn1": ["Nlgn1", "ENSMUSG00000063887"],
        "Nlgn2": ["Nlgn2", "ENSMUSG00000051790"],
        "Nlgn3": ["Nlgn3", "ENSMUSG00000031302"],
    },
    "human": {
        "NLGN1": ["NLGN1"],
        "NLGN2": ["NLGN2"],
        "NLGN3": ["NLGN3"],
    },
}

# Isoform the co-expression analysis (05) and the regional heatmap (04)
# are centred on. Nlgn3 is the autism-associated isoform and the one
# with published astrocyte-specific loss-of-function data, so it is the
# isoform of interest for this project.
FOCUS_ISOFORM = {
    "mouse": "Nlgn3",
    "human": "NLGN3",
}

# Flat alias list, derived — kept for scripts that just need "all Nlgn genes".
NLGN_GENES = {
    species: [alias for aliases in isoforms.values() for alias in aliases]
    for species, isoforms in NLGN_ISOFORMS.items()
}

# ── SEX-LINKED GENES ──────────────────────────────────────────────
# Sex-linked genes are among the most variable in any mixed-sex dataset,
# so they are reliably selected as HVGs and then dominate the principal
# components. In this dataset, leaving them in splits astrocytes into a
# ~97% female cluster and a ~98% male cluster -- 63% of all astrocytes
# partitioned by donor sex rather than by astrocyte state.
#
# Excluding these five genes from HVG selection removes that artefact,
# balances cluster sex composition, and makes the cluster count stable
# with respect to Leiden resolution. Only HVG selection is affected; the
# genes remain in the object and in all expression analyses.
EXCLUDE_SEX_LINKED_FROM_HVG = True

SEX_LINKED_GENES = {
    "mouse": ["Xist", "Tsix",                       # X-inactivation
              "Ddx3y", "Eif2s3y", "Uty", "Kdm5d",   # Y-linked
              "Uba1y", "Usp9y", "Zfy1", "Zfy2"],
    "human": ["XIST", "TSIX",
              "DDX3Y", "EIF1AY", "UTY", "KDM5D",
              "USP9Y", "RPS4Y1", "NLGN4Y", "ZFY"],
}

NRXN_GENES = {
    "mouse": ["Nrxn1", "Nrxn2", "Nrxn3"],
    "human": ["NRXN1", "NRXN2", "NRXN3"],
}

# ── CELL TYPE MARKER GENES ────────────────────────────────────────
CELL_TYPE_MARKERS = {
    "mouse": {
        "Astrocyte":       ["Gfap", "Aqp4", "S100b", "Aldh1l1", "Slc1a2", "Slc1a3"],
        "Neuron":          ["Snap25", "Syt1", "Rbfox3", "Map2"],
        "Oligodendrocyte": ["Mbp", "Mog", "Plp1"],
        "OPC":             ["Pdgfra", "Cspg4", "Vcan"],
        "Microglia":       ["Aif1", "Cx3cr1", "Tmem119", "P2ry12"],
        "Endothelial":     ["Cldn5", "Pecam1", "Ly6c1"],
        "Pericyte":        ["Pdgfrb", "Acta2", "Rgs5"],
    },
    "human": {
        "Astrocyte":       ["GFAP", "AQP4", "S100B", "ALDH1L1", "SLC1A2", "SLC1A3"],
        "Neuron":          ["SNAP25", "SYT1", "RBFOX3", "MAP2"],
        "Oligodendrocyte": ["MBP", "MOG", "PLP1"],
        "OPC":             ["PDGFRA", "CSPG4", "VCAN"],
        "Microglia":       ["AIF1", "CX3CR1", "TMEM119", "P2RY12"],
        "Endothelial":     ["CLDN5", "PECAM1"],
        "Pericyte":        ["PDGFRB", "ACTA2", "RGS5"],
    },
}

# Astrocyte subtype markers (Bayraktar et al. 2020, Zeisel et al. 2018)
# NOTE on marker-set design. Two corrections were made to these sets after
# scoring them against the data:
#
#  1. Gfap was previously listed under "White_matter". Gfap is elevated BOTH
#     in fibrous/white-matter astrocytes and in injury-reactive astrocytes,
#     so including it there makes Gfap-high clusters score as white matter
#     and makes "white matter" and "reactive" mutually unresolvable. Gfap is
#     now listed under "Gfap_high", which is deliberately agnostic: a
#     Gfap-high cluster is only reactive if the injury markers are ALSO up.
#
#  2. "Reactive" keeps the injury-induced panel (Lcn2, Serpina3n, C3,
#     Steap4). These are near-absent in uninjured brain, which is the point:
#     a healthy cortex should NOT contain a large reactive population, and
#     scoring near zero on this panel is evidence against a reactive call.
#
#  3. Bergmann glia are cerebellum-specific and cannot occur in a cortical
#     dataset. The set is retained for cerebellar datasets but should be
#     ignored when annotating cortex.
ASTROCYTE_SUBTYPE_MARKERS = {
    "mouse": {
        "Grey_matter":      ["Aldoc", "Slc1a2", "Gja1", "Kcnj10",
                             "Gria2", "Trpm3"],
        "White_matter":     ["Id3", "Clu", "Gjb6", "Myoc"],
        "Gfap_high":        ["Gfap", "Aqp4", "Vim", "Id3"],
        "Reactive":         ["Lcn2", "Steap4", "C3", "Serpina3n", "Nes"],
        "Interferon":       ["Ifit1", "Ifit3", "Stat1", "Stat2", "Isg15"],
        "Perisynaptic":     ["Ezr", "Slc7a10", "Mfge8", "Grip1", "Grm3"],
        "Bergmann_glia":    ["Hopx", "Ptprz1", "Ttyh1", "Fabp7"],
    },
    "human": {
        "Grey_matter":      ["ALDOC", "SLC1A2", "GJA1", "KCNJ10",
                             "GRIA2", "TRPM3"],
        "White_matter":     ["ID3", "CLU", "GJB6", "MYOC"],
        "Gfap_high":        ["GFAP", "AQP4", "VIM", "ID3"],
        "Reactive":         ["LCN2", "STEAP4", "C3", "SERPINA3", "NES"],
        "Interferon":       ["IFIT1", "IFIT3", "STAT1", "STAT2", "ISG15"],
        "Perisynaptic":     ["EZR", "SLC7A10", "MFGE8", "GRIP1", "GRM3"],
        "Bergmann_glia":    ["HOPX", "PTPRZ1", "TTYH1", "FABP7"],
    },
}

# ── CO-EXPRESSION ─────────────────────────────────────────────────
# Co-expression.
#
# N_TOP_COEXPR_GENES was 500, which silently truncated the gene universe to
# the 500 most variable genes. None of the three Neuroligins is a highly
# variable gene in this dataset, so all three were only ever force-added to
# that set -- their true correlation partners were never candidates. Raising
# the cap to cover every expressed gene changes Nlgn1's strongest partner
# from r = 0.339 to r = 0.464 and brings in Nrxn1, its canonical
# trans-synaptic binding partner, which the 500-gene set excluded.
N_TOP_COEXPR_GENES = 10000  # effectively uncapped; see note above
MIN_EXPR_FRACTION  = 0.10   # gene must be expressed in >= 10 % of astrocytes
CORR_THRESHOLD     = 0.15   # |Pearson r| cutoff for drawing network edges

# Sequencing depth confounds co-expression in single-nucleus data. Nlgn1
# correlates with log total counts at r = -0.43 here, and leaving depth
# uncontrolled inflates its apparent module roughly ninefold (346 partners
# vs 38 after control). Partial correlation on depth-residualised expression
# is the default; set False only to reproduce the uncontrolled result.
CONTROL_SEQUENCING_DEPTH = True
DEPTH_COVARIATE          = "total_counts"

# Detection-rate sensitivity floor. Pearson correlation between sparsely
# detected genes is attenuated toward zero by dropout, so a null result for
# a sparse gene carries no information unless the floor is measured. These
# bins are swept to report what fraction of genes at each detection rate
# have ANY partner above CORR_THRESHOLD.
DETECTION_FLOOR_BINS = [(0.05, 0.10), (0.10, 0.20), (0.20, 0.30),
                        (0.30, 0.40), (0.40, 0.60), (0.60, 0.80),
                        (0.80, 0.95), (0.95, 1.01)]
DETECTION_FLOOR_SAMPLE = 60   # genes sampled per bin

# ── G:PROFILER ORGANISM CODES ─────────────────────────────────────
GPROFILER_ORGANISM = {
    "mouse": "mmusculus",
    "human": "hsapiens",
}
