"""Is the astrocyte-versus-neuron difference a splicing difference or a coverage
difference?

At a floor of 10 informative reads the per-sample median Psi in astrocytes is
exactly 0.0000, which is what a sample yields whenever it happens to contain no
inclusion reads at all.  Neurons transcribe Nlgn1 far more highly, so neuronal
samples carry more informative reads, so they are far more likely to register a
non-zero Psi at any fixed low floor.  That alone would produce the reported
difference with no difference in splicing whatsoever.

This script tests it three ways:
  1. compare informative depth between the two cohorts directly;
  2. subsample neuronal samples down to the astrocytic depth distribution and
     re-run the comparison;
  3. report what fraction of each cohort has literally zero inclusion reads.

Usage:  python3 -I 24_coverage_confound.py
"""
import csv, sys, json, os
from collections import defaultdict
import numpy as np
from scipy.optimize import nnls
from scipy.stats import mannwhitneyu

csv.field_size_limit(sys.maxsize)
S = "/private/tmp/claude-502/s/197291139343/scratchpad"
OUT = "results"
RNG = np.random.default_rng(20270102)
ORDER = ["J_cA1", "J_A1c", "J_A1A2", "J_cA2", "J_A2c", "J_cc"]
INC_A1 = ["J_cA1", "J_A1c", "J_A1A2"]
INC_A2 = ["J_cA2", "J_A2c", "J_A1A2"]
DESIGN = np.array([
    [0., 1., 0., 1.], [0., 1., 0., 0.], [0., 0., 0., 1.],
    [0., 0., 1., 0.], [0., 0., 1., 1.], [1., 0., 0., 0.]])
JUNC = {
    "mouse": {"path": f"{S}/sixjunc/mouse_siteA_full.tsv",
              "J": {"J_cA1": (26132804, 26133241), "J_A1c": (25912795, 26132743),
                    "J_A1A2": (25920238, 26132743), "J_cA2": (25920238, 26133241),
                    "J_A2c": (25912795, 25920177), "J_cc": (25912795, 26133241)}},
    "human": {"path": f"{S}/sixjunc/human_siteA_full.tsv",
              "J": {"J_cA1": (173605092, 173605533), "J_A1c": (173605594, 173807679),
                    "J_A1A2": (173605594, 173800292), "J_cA2": (173605092, 173800292),
                    "J_A2c": (173800353, 173807679), "J_cc": (173605092, 173807679)}},
}

def joint(y):
    x, _ = nnls(DESIGN, y)
    t = x.sum()
    return (None, None) if t <= 0 else (float((x[1]+x[3])/t), float((x[2]+x[3])/t))

def thin(c, keep):
    """Binomially thin every junction of a sample to a target total depth."""
    tot = sum(c.values())
    if tot <= keep:
        return dict(c)
    p = keep / tot
    return {k: int(RNG.binomial(v, p)) for k, v in c.items()}

def main():
    out = {}
    for species, cfg in JUNC.items():
        want = {v: k for k, v in cfg["J"].items()}
        per = defaultdict(lambda: dict.fromkeys(ORDER, 0))
        with open(cfg["path"], newline="", errors="replace") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                key = (int(r["start"]), int(r["end"]))
                if key not in want:
                    continue
                nm = want[key]
                for tok in (r["samples"] or "").strip(",").split(","):
                    if not tok:
                        continue
                    rid, cc = tok.split(":")
                    per[int(rid)][nm] += int(cc)
        meta = {int(k): v for k, v in
                json.load(open(f"{OUT}/19_curated_{species}.json"))["runs"].items()}
        bysample = defaultdict(lambda: dict.fromkeys(ORDER, 0))
        cellof = {}
        for rid, c in per.items():
            m = meta.get(rid)
            if not m:
                continue
            key = (m["cell"], m["sample_acc"])
            for k in ORDER:
                bysample[key][k] += c[k]
            cellof[key] = m["cell"]

        cohort = defaultdict(list)
        for key, c in bysample.items():
            if sum(c.values()) >= 10:
                cohort[cellof[key]].append(c)
        A, N = cohort["astrocyte"], cohort["neuron"]
        if len(A) < 3 or len(N) < 3:
            continue
        dA = np.array([sum(c.values()) for c in A], float)
        dN = np.array([sum(c.values()) for c in N], float)
        pd = float(mannwhitneyu(dA, dN, alternative="two-sided")[1])
        print(f"\n=== {species} (curated, floor 10) ===")
        print(f"  1. informative depth per sample")
        print(f"     astrocyte  n={len(A):>4}  median={np.median(dA):>8.1f}  "
              f"mean={dA.mean():>9.1f}  max={dA.max():>9.0f}")
        print(f"     neuron     n={len(N):>4}  median={np.median(dN):>8.1f}  "
              f"mean={dN.mean():>9.1f}  max={dN.max():>9.0f}")
        print(f"     depth difference  p = {pd:.3e}   "
              f"(neuron/astro median = {np.median(dN)/max(np.median(dA),1):.2f}x)")

        zA1_a = float(np.mean([sum(c[k] for k in INC_A1) == 0 for c in A]))
        zA1_n = float(np.mean([sum(c[k] for k in INC_A1) == 0 for c in N]))
        zA2_a = float(np.mean([sum(c[k] for k in INC_A2) == 0 for c in A]))
        zA2_n = float(np.mean([sum(c[k] for k in INC_A2) == 0 for c in N]))
        print(f"  2. fraction of samples with zero inclusion reads")
        print(f"     A1: astrocyte {zA1_a:.3f}   neuron {zA1_n:.3f}")
        print(f"     A2: astrocyte {zA2_a:.3f}   neuron {zA2_n:.3f}")

        # 3. depth-matched: thin neurons to the astrocyte depth distribution
        print(f"  3. depth-matched comparison (neurons thinned to astrocyte depths,"
              f" 200 draws)")
        p1s, p2s, m1s, m2s = [], [], [], []
        for _ in range(200):
            targets = RNG.choice(dA, size=len(N), replace=True)
            a1n, a2n = [], []
            for c, t in zip(N, targets):
                tc = thin(c, int(t))
                if sum(tc.values()) < 10:
                    continue
                v1, v2 = joint(np.array([float(tc[k]) for k in ORDER]))
                if v1 is not None:
                    a1n.append(v1); a2n.append(v2)
            a1a, a2a = [], []
            for c in A:
                v1, v2 = joint(np.array([float(c[k]) for k in ORDER]))
                if v1 is not None:
                    a1a.append(v1); a2a.append(v2)
            if len(a1n) >= 3:
                p1s.append(float(mannwhitneyu(a1a, a1n, alternative="two-sided")[1]))
                p2s.append(float(mannwhitneyu(a2a, a2n, alternative="two-sided")[1]))
                m1s.append(float(np.median(a1n))); m2s.append(float(np.median(a2n)))
        if p1s:
            print(f"     neuron median A1 after thinning: {np.median(m1s):.4f} "
                  f"(astrocyte {np.median(a1a):.4f})")
            print(f"     neuron median A2 after thinning: {np.median(m2s):.4f} "
                  f"(astrocyte {np.median(a2a):.4f})")
            print(f"     A1  p: median {np.median(p1s):.3e}  "
                  f"fraction of draws with p>0.05 = {np.mean(np.array(p1s)>0.05):.3f}")
            print(f"     A2  p: median {np.median(p2s):.3e}  "
                  f"fraction of draws with p>0.05 = {np.mean(np.array(p2s)>0.05):.3f}")
        out[species] = {
            "n_astro": len(A), "n_neuron": len(N),
            "median_depth_astro": float(np.median(dA)),
            "median_depth_neuron": float(np.median(dN)),
            "depth_p": pd,
            "zero_inclusion": {"A1_astro": zA1_a, "A1_neuron": zA1_n,
                               "A2_astro": zA2_a, "A2_neuron": zA2_n},
            "depth_matched": {
                "neuron_median_A1": float(np.median(m1s)) if m1s else None,
                "neuron_median_A2": float(np.median(m2s)) if m2s else None,
                "astro_median_A1": float(np.median(a1a)) if p1s else None,
                "astro_median_A2": float(np.median(a2a)) if p1s else None,
                "p_A1_median": float(np.median(p1s)) if p1s else None,
                "p_A2_median": float(np.median(p2s)) if p2s else None,
                "frac_p_A1_ns": float(np.mean(np.array(p1s) > 0.05)) if p1s else None,
                "frac_p_A2_ns": float(np.mean(np.array(p2s) > 0.05)) if p2s else None},
        }
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(f"{OUT}/24_coverage_confound.json", "w"), indent=1)
    print(f"\nwrote {OUT}/24_coverage_confound.json")

if __name__ == "__main__":
    main()
