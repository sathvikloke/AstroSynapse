"""
STEP 8 — Validate the Neuroligin findings across many datasets.

Runs one uniform analysis over any mouse brain dataset containing astrocytes:

  1. Recover raw counts (portal files store normalised values in .X).
  2. Report Nlgn1/2/3 detection rates -- tests whether sparse detection of
     Nlgn2/Nlgn3 reproduces across regions, ages, platforms and conditions.
  3. Establish whether the dataset contains a GENUINE reactive-astrocyte
     population, by requiring injury-induced markers and not Gfap alone.
     Gfap is equally a marker of fibrous white-matter astrocytes, and
     accepting it on its own is what produced a spurious reactive subtype
     in an earlier version of this work.
  4. Where a reactive population exists, test each Neuroligin isoform in it
     against the rest, stratified on sequencing depth AND against
     detection-matched control genes. The control is what makes the result
     interpretable: splitting cells on a sparsely detected gene yields on
     the order of a thousand differential genes by construction.

Usage: python 08_multidataset_validation.py <file.h5ad> <tag>
"""
import os, sys, json, warnings
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scipy.stats import mannwhitneyu, norm as snorm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore"); sc.settings.verbosity = 0
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import config

NL = {"Nlgn1": "ENSMUSG00000063887", "Nlgn2": "ENSMUSG00000051790",
      "Nlgn3": "ENSMUSG00000031302"}
# Injury-induced genes. Gfap, Aqp4 and Vim are deliberately NOT here: they
# are elevated in fibrous white-matter astrocytes too and cannot identify a
# reactive state on their own.
REACTIVE_SPECIFIC = ["Lcn2", "C3", "Serpina3n", "Steap4", "Timp1", "Cp",
                     "Osmr", "A2m", "Vcam1", "Hspb1", "Cd44", "Tnc"]
PANSTATE  = ["Gfap", "Vim", "Nes", "Aqp4"]
SEX = ["Xist", "Tsix", "Ddx3y", "Eif2s3y", "Uty", "Kdm5d"]
MIN_EXPR, FDR_A, N_CTRL, DET_WIN, N_STRATA, MIN_STRAT = 0.10, 0.05, 12, 0.02, 10, 20

PATH, TAG = sys.argv[1], sys.argv[2]
OUT = {"tag": TAG, "path": os.path.basename(PATH)}
print("=" * 64); print(f"  STEP 8 — {TAG}"); print("=" * 64)

# A multi-gigabyte file does not fit in memory alongside the analysis, so we
# open it backed, take the astrocytes, and only then materialise. Loading such
# a file whole is silently fatal: the process is killed and, because stdout is
# block-buffered when piped, it dies without printing anything.
_BIG = os.path.getsize(PATH) > 4e9
a = sc.read_h5ad(PATH, backed="r") if _BIG else sc.read_h5ad(PATH)
OUT["n_cells_total"], OUT["n_genes_total"] = int(a.n_obs), int(a.n_vars)
print(f"  loaded {a.n_obs:,} x {a.n_vars:,}"
      + ("  [backed]" if _BIG else ""), flush=True)

ctcol = next((c for c in ("cell_type", "cell_type_annot", "celltype",
                          "CellType", "class_label", "subclass_label")
              if c in a.obs.columns), None)
if ctcol is None:
    print("  no cell-type column"); json.dump(OUT, open(f"results/08_{TAG}.json","w")); sys.exit(0)
m = a.obs[ctcol].astype(str).str.lower().str.contains("astrocyt|bergmann", regex=True).values
print(f"  astrocytes: {int(m.sum()):,} (column '{ctcol}')", flush=True)
OUT["n_astrocytes"] = int(m.sum())
if m.sum() < 300:
    print("  too few astrocytes — stopping"); json.dump(OUT, open(f"results/08_{TAG}.json","w")); sys.exit(0)
a = a[m].to_memory() if a.isbacked else a[m].copy()

def integral(M, n=2000):
    b = M[:n]; v = b.data if sp.issparse(b) else np.asarray(b).ravel(); v = v[v != 0]
    return v.size == 0 or bool(np.allclose(v, np.round(v)))

src = "X"
if not integral(a.X) and a.raw is not None and integral(a.raw.X):
    r = a.raw.to_adata(); shared = [g for g in a.var_names if g in set(r.var_names)]
    obs = a.obs.copy(); var = a.var.loc[shared].copy()
    a = r[:, shared].copy(); a.obs = obs
    for c in var.columns: a.var[c] = var[c].values
    src = "raw.X"
elif not integral(a.X):
    src = "X (NON-INTEGER)"
OUT["counts_source"] = src
print(f"  counts source: {src}")

symcol = next((c for c in ("feature_name","gene_symbol","symbol","gene_symbols")
               if c in a.var.columns), None)
sym2id = {}
if symcol:
    for i, nm in zip(a.var_names, a.var[symcol].astype(str)): sym2id.setdefault(nm, i)
sid = lambda s: sym2id.get(s)

a.layers["counts"] = a.X.copy()
a.obs["_tc"] = np.asarray(a.X.sum(1)).ravel()
sc.pp.filter_genes(a, min_cells=3)
sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
X = a.X
cnt = a.layers["counts"]
det = np.asarray((cnt > 0).mean(axis=0)).ravel()

def col(M, g):
    if g is None or g not in a.var_names: return None
    j = a.var_names.get_loc(g); c = M[:, j]
    return np.asarray(c.todense()).ravel() if sp.issparse(c) else np.asarray(c).ravel()

# ── 2. Neuroligin detection ───────────────────────────────────────
print(f"\n  median counts/cell {np.median(a.obs._tc):,.0f}; "
      f"median genes/cell {np.median(np.asarray((cnt>0).sum(1)).ravel()):,.0f}")
OUT["median_counts"] = float(np.median(a.obs._tc))
OUT["detection"] = {}
for s, g in NL.items():
    c = col(cnt, g)
    if c is None: print(f"    {s}: absent from gene set"); OUT["detection"][s] = None; continue
    OUT["detection"][s] = round(100*float((c > 0).mean()), 2)
    print(f"    {s}: detected in {OUT['detection'][s]:5.2f}% of astrocytes")

# ── 3. Is there a genuine reactive population? ────────────────────
present = [s for s in REACTIVE_SPECIFIC if sid(s) in set(a.var_names)]
OUT["reactive_markers_in_geneset"] = present
print(f"\n  injury markers present: {present if present else 'NONE'}")
if len(present) < 3:
    print("  cannot assess a reactive state with fewer than 3 injury markers.")
    OUT["reactive_population"] = None
    json.dump(OUT, open(f"results/08_{TAG}.json","w"), indent=1); sys.exit(0)

for g in [sid(s) for s in SEX if sid(s)]:
    pass
sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="seurat")
sex_ids = [sid(s) for s in SEX if sid(s) in set(a.var_names)]
a.var.loc[sex_ids, "highly_variable"] = False
sub = a[:, a.var.highly_variable].copy()
sc.pp.scale(sub, max_value=10); sc.tl.pca(sub, n_comps=min(50, sub.n_vars-1))
a.obsm["X_pca"] = sub.obsm["X_pca"]
sc.pp.neighbors(a, n_neighbors=15, n_pcs=min(30, a.obsm["X_pca"].shape[1]))
sc.tl.leiden(a, resolution=0.4, flavor="leidenalg", n_iterations=-1,
             random_state=0, key_added="ac")
print(f"  Leiden clusters: {a.obs.ac.nunique()}")

def zscore_set(symbols):
    ids = [sid(s) for s in symbols if sid(s) in set(a.var_names)]
    if not ids: return None
    j = [a.var_names.get_loc(i) for i in ids]
    M = np.asarray(X[:, j].todense()) if sp.issparse(X) else np.asarray(X[:, j])
    return ((M - M.mean(0)) / (M.std(0) + 1e-9)).mean(1)

z_react, z_pan = zscore_set(present), zscore_set(PANSTATE)
rows = []
for c in sorted(a.obs.ac.cat.categories, key=lambda x: int(x)):
    cm = (a.obs.ac == c).values
    r = {"cluster": c, "n": int(cm.sum()),
         "reactive_z": round(float(z_react[cm].mean()), 3),
         "panstate_z": round(float(z_pan[cm].mean()), 3) if z_pan is not None else None,
         "median_counts": float(np.median(a.obs._tc[cm]))}
    for s in present:
        r[f"pct_{s}"] = round(100*float((col(cnt, sid(s))[cm] > 0).mean()), 1)
    rows.append(r)
sdf = pd.DataFrame(rows)
print("\n  per-cluster reactive scores:")
print(sdf[["cluster","n","reactive_z","panstate_z","median_counts"]
          + [f"pct_{s}" for s in present[:4]]].to_string(index=False))
sdf.to_csv(f"results/08_{TAG}_clusters.csv", index=False)

# A cluster counts as reactive only if injury markers are genuinely elevated
# AND it is not simply the lowest-depth cluster (a low-complexity cluster
# scores high on sparse marker panels for purely technical reasons).
# A mean z-score over a sparse marker panel is a blunt criterion: in shallow
# data every marker is near zero, so a genuinely reactive cluster can score
# below an arbitrary z cutoff. We judge instead on marker PREVALENCE relative
# to the least-reactive cluster, which is what distinguishes reactive gliosis
# from fibrous white matter, and still require that the cluster is not simply
# the shallowest one (a low-complexity cluster scores high on sparse panels
# for technical reasons alone).
best = sdf.loc[sdf.reactive_z.idxmax()]
depth_rank = (sdf.median_counts < best.median_counts).sum() / max(len(sdf)-1, 1)
_pct_cols = [f"pct_{s}" for s in present]
_base = sdf.loc[sdf.reactive_z.idxmin(), _pct_cols].astype(float)
_top  = best[_pct_cols].astype(float)
# How many injury markers are at least 5x more prevalent than baseline and
# present in at least 10% of the cluster's cells?
_enriched = [c for c in _pct_cols
             if _top[c] >= 10.0 and _top[c] >= 5.0 * max(_base[c], 0.2)]
OUT["enriched_injury_markers"] = [c.replace("pct_", "") for c in _enriched]
MIN_REACTIVE_CELLS = 150
is_reactive = bool(len(_enriched) >= 2 and depth_rank > 0.25
                   and int(best.n) >= MIN_REACTIVE_CELLS)
if len(_enriched) >= 2 and int(best.n) < MIN_REACTIVE_CELLS:
    print(f"  (cluster has only {int(best.n)} cells — too few to call a "
          f"reactive population)")
print(f"\n  injury markers >=10% of cluster and >=5x baseline: "
      f"{OUT['enriched_injury_markers'] or 'none'}")
OUT["reactive_population"] = {
    "cluster": str(best.cluster), "n": int(best.n),
    "reactive_z": float(best.reactive_z), "depth_rank": float(depth_rank),
    "accepted": is_reactive}
print(f"\n  strongest reactive cluster: {best.cluster} (n={int(best.n)}), "
      f"z={best.reactive_z:.3f}, depth rank={depth_rank:.2f}")
print(f"  ACCEPTED AS REACTIVE: {is_reactive}")
if not is_reactive:
    print("  (z<=0.5, or it is among the lowest-depth clusters — "
          "treated as technical, not reactive)")
    json.dump(OUT, open(f"results/08_{TAG}.json","w"), indent=1); sys.exit(0)

# ── 4. Neuroligins in the reactive population, with controls ──────
expr_idx = np.where(det >= MIN_EXPR)[0]
Xd = X[:, expr_idx]
Xd = (np.asarray(Xd.todense()) if sp.issparse(Xd) else np.asarray(Xd)).astype(np.float32)
names = a.var_names.values[expr_idx]
tc = a.obs._tc.values.astype(float)
e = np.quantile(tc, np.linspace(0,1,N_STRATA+1)); e[-1] += 1e-9
strata = np.clip(np.searchsorted(e, tc, side="right")-1, 0, N_STRATA-1)
grp = (a.obs.ac == best.cluster).values

def strat_one(vec):
    fcs, zs, ws = [], [], []
    for k in range(N_STRATA):
        s = strata == k; A, B = vec[grp & s], vec[~grp & s]
        if len(A) < MIN_STRAT or len(B) < MIN_STRAT: continue
        f = np.log2((np.expm1(A).mean()+1e-9)/(np.expm1(B).mean()+1e-9)); fcs.append(f)
        try: pk = mannwhitneyu(A, B, alternative="two-sided")[1]
        except ValueError: continue
        pk = min(max(pk, 1e-300), 1-1e-16)
        zs.append((np.sign(f) or 1.0)*snorm.isf(pk/2)); ws.append(np.sqrt(len(A)+len(B)))
    if not fcs or not zs: return np.nan, np.nan
    W = np.array(ws)
    return float(np.mean(fcs)), float(2*snorm.sf(abs(np.dot(zs,W)/np.sqrt(np.sum(W**2)))))

print(f"\n  Neuroligins in reactive cluster {best.cluster} vs rest "
      f"(depth-stratified):")
OUT["reactive_de"] = {}
# Below this detection rate a fold change is a ratio of near-zero means and
# takes absurd values (-15 log2 units on one dataset). Such a gene is not
# measurable here and we say so rather than reporting a number.
MIN_TESTABLE_DETECTION = 10.0

for s, g in NL.items():
    v = col(X, g)
    if v is None: continue
    dv = 100*float((col(cnt, g) > 0).mean())
    if dv < MIN_TESTABLE_DETECTION:
        print(f"    {s}: detected in {dv:.2f}% of astrocytes — below the "
              f"{MIN_TESTABLE_DETECTION:.0f}% floor, NOT TESTABLE in this dataset")
        OUT["reactive_de"][s] = {"log2fc": None, "pval": None,
                                 "detection_pct": round(dv, 2),
                                 "not_testable": True}
        continue
    fc, pv = strat_one(v)
    if fc != fc or pv != pv:
        print(f"    {s}: too few cells per depth stratum to test")
        OUT["reactive_de"][s] = {"log2fc": None, "pval": None,
                                 "detection_pct": round(dv, 2),
                                 "not_testable": True}
        continue
    # Detection-matched controls: same test, genes of the same sparsity.
    tgt = dv/100.0
    cand = [i for i, nm in enumerate(names)
            if abs(det[a.var_names.get_loc(nm)] - tgt) < DET_WIN and nm not in NL.values()]
    rng = np.random.default_rng(0)
    cfc = []
    if cand:
        for i in rng.choice(cand, size=min(N_CTRL, len(cand)), replace=False):
            f2, p2 = strat_one(Xd[:, int(i)])
            if f2 == f2: cfc.append(abs(f2))
    med = float(np.median(cfc)) if cfc else np.nan
    frac = float(np.mean([x >= abs(fc) for x in cfc])) if cfc and fc == fc else np.nan
    OUT["reactive_de"][s] = {"log2fc": None if fc != fc else round(fc,4),
                             "pval": None if pv != pv else pv,
                             "detection_pct": round(dv,2),
                             "control_median_abs_log2fc": None if med != med else round(med,4),
                             "frac_controls_exceeding": None if frac != frac else round(frac,3),
                             "n_controls": len(cfc)}
    verdict = ("n/a" if fc != fc else
               "EXCEEDS CONTROLS" if (frac == frac and frac < 0.05) else
               "not above detection-matched controls")
    print(f"    {s}: log2FC {fc:+.3f}  p {pv:.2e}  det {dv:5.1f}%  | "
          f"controls median |log2FC| {med:.3f}, {100*frac if frac==frac else float('nan'):.0f}% exceed  -> {verdict}")

json.dump(OUT, open(f"results/08_{TAG}.json","w"), indent=1)
print(f"\n  saved: results/08_{TAG}.json")
