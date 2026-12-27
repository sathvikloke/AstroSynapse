"""
STEP 7 — Which astrocytes express Nlgn3?

Correlation analysis cannot address Nlgn2/Nlgn3 at their detection rates
(see step 5). The better-powered question is categorical: Nlgn3 is detected
in ~29% of astrocytes, so compare those cells against the rest.

The comparison is confounded in a way that will produce a long, entirely
spurious gene list if ignored: a cell with more total counts is more likely
to register a non-zero count for ANY gene, Nlgn3 included. In this dataset
the Nlgn3-positive fraction rises monotonically from 13.6% in the lowest
depth decile to 43.5% in the highest. Nlgn3-positive cells are therefore
deeper-sequenced cells, and every depth-correlated gene will appear
"enriched" in them.

Two controls are applied:
  1. Depth stratification -- the test is run within deciles of total counts
     and combined, so cells are only ever compared against cells of similar
     depth.
  2. Detection-matched control genes -- the ENTIRE analysis is repeated for
     genes chosen to have the same detection rate as Nlgn3 but no expected
     relationship to it. If splitting cells on a control gene yields a
     similar number of differential genes, the Nlgn3 result is an artefact
     of the splitting procedure rather than a fact about Nlgn3.

The control is the point. A result is reported as real only if it exceeds
what detection-matched control genes produce.
"""
import os, sys, warnings
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, norm as snorm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import config, utils

N_STRATA          = 10
MIN_PER_STRATUM   = 20
MIN_EXPR_FRACTION = 0.10
FDR_ALPHA         = 0.05
N_CONTROL_GENES   = 12
DETECTION_WINDOW  = 0.02

IN_PATH  = sys.argv[1] if len(sys.argv) > 1 else "data/03_astrocytes.h5ad"
TAG      = sys.argv[2] if len(sys.argv) > 2 else "primary"

print("=" * 60)
print("  STEP 7 — Nlgn3-positive vs Nlgn3-negative astrocytes")
print("=" * 60)
adata = sc.read_h5ad(IN_PATH)
print(f"  Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

focus = utils.resolve_isoform(adata.var_names,
                              config.NLGN_ISOFORMS[config.SPECIES],
                              config.FOCUS_ISOFORM[config.SPECIES],
                              verbose=False)
if focus is None:
    sys.exit("  Focus isoform not in dataset.")

counts = adata.layers["counts"] if "counts" in adata.layers else adata.X
X_log  = utils.get_layer(adata, "log_norm")


def column(M, j):
    c = M[:, j]
    return np.asarray(c.todense()).ravel() if sp.issparse(c) else np.asarray(c).ravel()


det = np.asarray((counts > 0).mean(axis=0)).ravel()
expressed = np.where(det >= MIN_EXPR_FRACTION)[0]
print(f"  Genes expressed in >= {MIN_EXPR_FRACTION*100:.0f}% of cells: "
      f"{len(expressed):,}")

Xd = X_log[:, expressed]
Xd = np.asarray(Xd.todense()) if sp.issparse(Xd) else np.asarray(Xd)
Xd = Xd.astype(np.float32)
names = adata.var_names.values[expressed]
labels = [utils.display_name(adata, g) for g in names]

depth = adata.obs["total_counts"].values.astype(float)
edges = np.quantile(depth, np.linspace(0, 1, N_STRATA + 1)); edges[-1] += 1e-9
strata = np.clip(np.searchsorted(edges, depth, side="right") - 1, 0, N_STRATA - 1)


def split_test(split_gene_idx):
    """Depth-stratified one-vs-rest test for cells positive for one gene.

    Returns (n_significant, dataframe) using the same procedure for the
    focus gene and for every control gene.
    """
    pos = column(counts, split_gene_idx) > 0
    if pos.sum() < 100 or (~pos).sum() < 100:
        return None, None
    zs, ws, fcs, used = [], [], [], 0
    for k in range(N_STRATA):
        sel = strata == k
        A, B = Xd[pos & sel], Xd[~pos & sel]
        if len(A) < MIN_PER_STRATUM or len(B) < MIN_PER_STRATUM:
            continue
        used += 1
        with np.errstate(all="ignore"):
            _, pk = mannwhitneyu(A, B, alternative="two-sided", axis=0)
        pk = np.clip(np.nan_to_num(pk, nan=1.0), 1e-300, 1 - 1e-16)
        fc = np.log2((np.expm1(A).mean(0) + 1e-9) / (np.expm1(B).mean(0) + 1e-9))
        sgn = np.where(fc >= 0, 1.0, -1.0)
        zs.append(sgn * snorm.isf(pk / 2.0))
        ws.append(np.sqrt(len(A) + len(B)))
        fcs.append(fc)
    if used == 0:
        return None, None
    W = np.array(ws)
    Z = np.sum(np.vstack(zs) * W[:, None], axis=0) / np.sqrt(np.sum(W ** 2))
    pv = 2.0 * snorm.sf(np.abs(Z))
    fdr = multipletests(pv, method="fdr_bh")[1]
    df = pd.DataFrame({"gene": names, "gene_symbol": labels,
                       "log2fc": np.mean(np.vstack(fcs), axis=0),
                       "pval": pv, "fdr": fdr,
                       "n_strata": used, "n_pos": int(pos.sum())})
    return int((fdr < FDR_ALPHA).sum()), df


focus_j = adata.var_names.get_loc(focus)
focus_det = float(det[focus_j])
print(f"\n  Split gene: {utils.display_name(adata, focus)} "
      f"({focus}), detected in {100*focus_det:.1f}% of cells")

n_sig, de = split_test(focus_j)
if n_sig is None:
    sys.exit("  Too few cells on one side of the split.")
print(f"  Differential genes at FDR < {FDR_ALPHA}: {n_sig:,} of {len(names):,}")

# ── Detection-matched control genes ───────────────────────────────
cand = [int(i) for i in expressed
        if abs(det[i] - focus_det) < DETECTION_WINDOW
        and adata.var_names[i] not in set(config.NLGN_GENES[config.SPECIES])]
rng = np.random.default_rng(0)
picks = rng.choice(cand, size=min(N_CONTROL_GENES, len(cand)), replace=False)
print(f"\n  Repeating the analysis for {len(picks)} detection-matched "
      f"control genes ({len(cand)} candidates):")
ctrl = []
for i in picks:
    cn, _ = split_test(int(i))
    if cn is None:
        continue
    ctrl.append({"gene": adata.var_names[i],
                 "gene_symbol": utils.display_name(adata, adata.var_names[i]),
                 "detection": round(float(det[i]), 4), "n_significant": cn})
    print(f"    {ctrl[-1]['gene_symbol']:>14s} det={100*det[i]:5.1f}%  "
          f"{cn:6,d} differential genes")

cdf = pd.DataFrame(ctrl)
os.makedirs(config.RESULTS_DIR, exist_ok=True)
de.sort_values("fdr").to_csv(
    os.path.join(config.RESULTS_DIR, f"07_{TAG}_nlgn3_positive_de.csv"), index=False)
cdf.to_csv(os.path.join(config.RESULTS_DIR, f"07_{TAG}_control_genes.csv"), index=False)

print("\n" + "=" * 60)
if len(cdf):
    med = float(cdf.n_significant.median())
    hi  = int(cdf.n_significant.max())
    frac = float((cdf.n_significant >= n_sig).mean())
    print(f"  {utils.display_name(adata, focus)}-positive split : {n_sig:,} genes")
    print(f"  control genes, median           : {med:,.0f} genes")
    print(f"  control genes, maximum          : {hi:,} genes")
    print(f"  controls reaching the focus count: {100*frac:.0f}%")
    if frac >= 0.05 or n_sig <= med:
        print("\n  VERDICT: the signature is NOT distinguishable from what the\n"
              "  splitting procedure produces for an arbitrary gene of the same\n"
              "  detection rate. It should not be reported as an Nlgn3 signature.")
    else:
        print(f"\n  VERDICT: the signature exceeds detection-matched controls\n"
              f"  ({n_sig:,} vs median {med:,.0f}). Top genes:")
        for _, r in de.sort_values("fdr").head(15).iterrows():
            print(f"    {r.gene_symbol:>14s}  log2FC {r.log2fc:+.3f}  "
                  f"FDR {r.fdr:.2e}")
print("=" * 60)
