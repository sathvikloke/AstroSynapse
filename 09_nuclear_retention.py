"""
STEP 9 — Nuclear retention of Nlgn1.

The whole premise of this study was an asymmetry: Nlgn1 is detected in nearly
every astrocyte, Nlgn2 and Nlgn3 in a quarter of them. Steps 4-8 showed that
no subtype, co-expression or Nlgn3-positive-cell result survives a
detection-matched control, which leaves the asymmetry itself as the only thing
in these data that needs explaining.

This step tests one explanation: that Nlgn1 transcripts are retained in the
nucleus, so single-NUCLEUS preparations over-represent Nlgn1 relative to
single-CELL preparations, and the asymmetry is substantially an artefact of
preparation rather than a fact about astrocyte biology.

Design:
  * Pool astrocyte detection rates over 5 single-nucleus and 4 single-cell
    datasets, so no single dataset's region, age or condition drives the
    contrast.
  * Score each gene by log2(nuclear detection / whole-cell detection).
  * Validate the score against transcripts whose localisation is known:
    nuclear-retained lncRNAs should rank high, Actb should be unremarkable.
  * Control each Neuroligin against genes matched on WHOLE-CELL detection.
    Matching on the cell arm is deliberate: matching on the nuclear arm would
    be circular, since nuclear detection is half of the ratio being tested.
  * Repeat with each dataset left out in turn.

Usage: python 09_nuclear_retention.py
"""
import os, sys, json, warnings, pickle
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp

warnings.filterwarnings("ignore"); sc.settings.verbosity = 0
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

NL = {"Nlgn1": "ENSMUSG00000063887", "Nlgn2": "ENSMUSG00000051790",
      "Nlgn3": "ENSMUSG00000031302"}
POS_CONTROLS = ["Malat1", "Neat1", "Meg3", "Snhg11"]   # nuclear-retained
NEG_CONTROLS = ["Actb"]                                 # cytoplasmic
DETECTION_FLOOR, MATCH_WINDOWS, MIN_BAND = 0.02, (0.03, 0.05, 0.08), 100

DATASETS = [
    ("primary",     "data/brain_atlas.h5ad",                      "nucleus"),
    ("brainaging",  "data/replication/brainaging_snrnaseq.h5ad",  "nucleus"),
    ("cerebellum",  "data/replication/cerebellum_611k.h5ad",      "nucleus"),
    ("sci",         "data/replication/sci_67k.h5ad",              "nucleus"),
    ("spinalatlas", "data/replication/spinalatlas_53k.h5ad",      "nucleus"),
    ("gbm",         "data/replication/gbm_94k.h5ad",              "cell"),
    ("hippocampus", "data/replication/hippocampus_126k.h5ad",     "cell"),
    ("zeisel",      "data/replication/zeisel_160k.h5ad",          "cell"),
    ("smartseq",    "data/replication/smartseq_cortex_hip.h5ad",  "cell"),
]
CACHE = "results/09_detection_cache.pkl"


def _integral(M, n=2000):
    b = M[:n]; v = b.data if sp.issparse(b) else np.asarray(b).ravel(); v = v[v != 0]
    return v.size == 0 or bool(np.allclose(v, np.round(v)))


def detection_rates():
    """Per-dataset astrocyte detection rate for every gene, from raw counts."""
    if os.path.exists(CACHE):
        return pickle.load(open(CACHE, "rb"))
    det, sym = {}, {}
    for tag, path, susp in DATASETS:
        if not os.path.exists(path):
            print(f"  {tag}: MISSING {path} — skipped"); continue
        big = os.path.getsize(path) > 4e9
        a = sc.read_h5ad(path, backed="r") if big else sc.read_h5ad(path)
        ctcol = next((c for c in ("cell_type", "celltype") if c in a.obs.columns), None)
        m = a.obs[ctcol].astype(str).str.lower().str.contains("astrocyt|bergmann").values
        a = a[m].to_memory() if a.isbacked else a[m].copy()
        if not _integral(a.X) and a.raw is not None and _integral(a.raw.X):
            r = a.raw.to_adata(); shared = [g for g in a.var_names if g in set(r.var_names)]
            v = a.var.loc[shared].copy(); o = a.obs.copy(); a = r[:, shared].copy(); a.obs = o
            for c in v.columns: a.var[c] = v[c].values
        det[tag] = (susp, pd.Series(np.asarray((a.X > 0).mean(axis=0)).ravel(),
                                    index=a.var_names))
        col = next((c for c in ("feature_name", "gene_symbol") if c in a.var.columns), None)
        if col:
            for i, nm in zip(a.var_names, a.var[col].astype(str)): sym.setdefault(nm, i)
        print(f"  {tag:<13s}{susp:<9s}{a.n_obs:>8,} astrocytes", flush=True)
    os.makedirs("results", exist_ok=True)
    pickle.dump((det, sym), open(CACHE, "wb"))
    return det, sym


def contrast(det, drop=None):
    nuc = [t for t, (s, _) in det.items() if s == "nucleus" and t != drop]
    cel = [t for t, (s, _) in det.items() if s == "cell"    and t != drop]
    if not nuc or not cel: return None
    genes = None
    for t in nuc + cel:
        genes = det[t][1].index if genes is None else genes.intersection(det[t][1].index)
    N = pd.concat([det[t][1][genes] for t in nuc], axis=1).mean(axis=1)
    C = pd.concat([det[t][1][genes] for t in cel], axis=1).mean(axis=1)
    k = (N > DETECTION_FLOOR) | (C > DETECTION_FLOOR)
    N, C = N[k], C[k]
    return N, C, np.log2((N + 1e-3) / (C + 1e-3))


def matched(N, C, LR, eid, exclude=()):
    """Fraction of whole-cell-detection-matched genes that are more nuclear."""
    tgt = C[eid]
    for w in MATCH_WINDOWS:
        band = LR[(C - tgt).abs() < w].drop([e for e in exclude if e in LR.index],
                                            errors="ignore")
        if len(band) >= MIN_BAND: break
    return float((band >= LR[eid]).mean()), len(band), float(np.median(band)), w


print("=" * 68); print("  STEP 9 — nuclear retention"); print("=" * 68)
det, sym = detection_rates()
N, C, LR = contrast(det)
nuc_n = sum(1 for _, (s, _) in det.items() if s == "nucleus")
cel_n = sum(1 for _, (s, _) in det.items() if s == "cell")
print(f"\n  {nuc_n} single-nucleus + {cel_n} single-cell datasets; {len(LR):,} genes")
print(f"  genome-wide median log2(nucleus/cell) = {np.median(LR):+.3f}")
print("  (most genes are detected LESS in nuclei, so a positive value is notable)")

OUT = {"n_nucleus_datasets": nuc_n, "n_cell_datasets": cel_n,
       "n_genes": int(len(LR)), "genome_median_log2": float(np.median(LR))}

print("\n  localisation controls (is the score measuring what we think?):")
OUT["controls"] = {}
for s in POS_CONTROLS + NEG_CONTROLS:
    eid = sym.get(s)
    if eid is None or eid not in LR.index:
        print(f"    {s:<9s} absent"); continue
    frac, n, med, w = matched(N, C, LR, eid)
    kind = "nuclear" if s in POS_CONTROLS else "cytoplasmic"
    OUT["controls"][s] = {"log2": round(float(LR[eid]), 3),
                          "pct_matched_more_nuclear": round(100*frac, 2), "expected": kind}
    print(f"    {s:<9s} ({kind:<11s}) nuc {100*N[eid]:5.1f}%  cell {100*C[eid]:5.1f}%  "
          f"log2 {LR[eid]:+5.2f}   {100*frac:5.1f}% of {n:,} matched genes more nuclear")

print("\n  Neuroligins, each against genes matched on whole-cell detection:")
OUT["isoforms"] = {}
for s, eid in NL.items():
    if eid not in LR.index: print(f"    {s}: absent"); continue
    frac, n, med, w = matched(N, C, LR, eid, exclude=NL.values())
    OUT["isoforms"][s] = {"nucleus_pct": round(100*float(N[eid]), 2),
                          "cell_pct": round(100*float(C[eid]), 2),
                          "log2": round(float(LR[eid]), 3),
                          "matched_median_log2": round(med, 3),
                          "n_matched": n, "match_window_pp": 100*w,
                          "pct_matched_more_nuclear": round(100*frac, 2),
                          "exceeds_controls": bool(frac < 0.05)}
    print(f"    {s}: nucleus {100*N[eid]:5.1f}%  cell {100*C[eid]:5.1f}%  log2 {LR[eid]:+5.2f}")
    print(f"        vs {n:,} genes within {100*w:.0f}pp of the same whole-cell detection: "
          f"median log2 {med:+.2f}, {100*frac:.1f}% more nuclear  -> "
          f"{'EXCEEDS CONTROLS' if frac < 0.05 else 'within controls'}")

print("\n  leave-one-dataset-out (% of matched genes more nuclear):")
OUT["leave_one_out"] = {}
for lab in ["(none)"] + sorted(det.keys()):
    r = contrast(det, None if lab == "(none)" else lab)
    if r is None: continue
    n2, c2, lr2 = r
    row = {}
    for s, eid in NL.items():
        if eid not in lr2.index: continue
        f2, _, _, _ = matched(n2, c2, lr2, eid, exclude=NL.values())
        row[s] = round(100*f2, 2)
    OUT["leave_one_out"][lab] = row
    print(f"    {lab:<14s} Nlgn1 {row.get('Nlgn1', float('nan')):5.1f}%   "
          f"Nlgn2 {row.get('Nlgn2', float('nan')):5.1f}%   "
          f"Nlgn3 {row.get('Nlgn3', float('nan')):5.1f}%")

worst = max(v.get("Nlgn1", 0) for v in OUT["leave_one_out"].values())
OUT["nlgn1_worst_case_pct"] = worst
print(f"\n  Nlgn1 worst case across leave-one-out: {worst:.1f}% "
      f"({'holds' if worst < 5 else 'FAILS'} at the 5% level)")
print("\n  NOTE: the two arms are different datasets, so region, age and condition")
print("  are not separable from preparation. A paired single-cell/single-nucleus")
print("  experiment on one tissue would be needed to close that gap.")
json.dump(OUT, open("results/09_nuclear_retention.json", "w"), indent=1)
pd.DataFrame({"nucleus_detection": N, "cell_detection": C, "log2_ratio": LR}).to_csv(
    "results/09_nuclear_enrichment_all_genes.csv")
print("\n  saved: results/09_nuclear_retention.json, "
      "results/09_nuclear_enrichment_all_genes.csv")

# ── Figure ────────────────────────────────────────────────────────
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
os.makedirs("figures", exist_ok=True)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))

ax[0].scatter(100*C, 100*N, s=1.5, c="#c9ccd1", alpha=0.35, rasterized=True, lw=0)
lim = [0, 100]; ax[0].plot(lim, lim, color="#888", lw=0.9, ls="--", zorder=2)
mark = {"Nlgn1": "#d1495b", "Nlgn2": "#2a9d8f", "Nlgn3": "#3d5a80"}
for s, eid in NL.items():
    if eid not in LR.index: continue
    ax[0].scatter(100*C[eid], 100*N[eid], s=110, c=mark[s], edgecolor="white",
                  lw=1.4, zorder=5)
    ax[0].annotate(s, (100*C[eid], 100*N[eid]), textcoords="offset points",
                   xytext=(9, -3), fontsize=11, weight="bold", color=mark[s])
for s in POS_CONTROLS + NEG_CONTROLS:
    eid = sym.get(s)
    if eid is None or eid not in LR.index: continue
    ax[0].scatter(100*C[eid], 100*N[eid], s=52, c="none", edgecolor="#333",
                  lw=1.3, zorder=4, marker="s")
    ax[0].annotate(s, (100*C[eid], 100*N[eid]), textcoords="offset points",
                   xytext=(7, 5), fontsize=8.5, color="#333")
ax[0].set_xlabel("detection in whole cells (%)"); ax[0].set_xlim(lim); ax[0].set_ylim(lim)
ax[0].set_ylabel("detection in nuclei (%)")
ax[0].set_title("Nuclear vs whole-cell detection\n"
                f"{len(LR):,} genes, {nuc_n} nucleus and {cel_n} cell datasets", fontsize=10)
ax[0].spines[["top", "right"]].set_visible(False)

# Right: Nlgn1 against its whole-cell-detection-matched controls.
eid = NL["Nlgn1"]; tgt = C[eid]
band = LR[(C - tgt).abs() < 0.03].drop([e for e in NL.values() if e in LR.index], errors="ignore")
ax[1].hist(band, bins=46, color="#c9ccd1", edgecolor="white", lw=0.4)
ax[1].axvline(float(np.median(band)), color="#555", ls="--", lw=1.3,
              label=f"matched median ({np.median(band):+.2f})")
ax[1].axvline(float(LR[eid]), color="#d1495b", lw=2.4,
              label=f"Nlgn1 ({LR[eid]:+.2f})")
frac, n, _, _ = matched(N, C, LR, eid, exclude=NL.values())
ax[1].set_xlabel(r"log$_2$(nuclear / whole-cell detection)")
ax[1].set_ylabel("genes")
ax[1].set_title(f"Nlgn1 vs {n:,} genes matched on whole-cell detection\n"
                f"{100*frac:.1f}% of matched genes are more nuclear", fontsize=10)
ax[1].legend(fontsize=8.5, frameon=False); ax[1].spines[["top", "right"]].set_visible(False)
plt.tight_layout(); plt.savefig("figures/09_nuclear_retention.png", dpi=190)
print("  saved: figures/09_nuclear_retention.png")
