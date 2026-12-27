"""How many real samples clear the depth floor the simulation implies?

22_simulate.py shows the coupled estimator is accurate to within 0.01 absolute
Psi for >=98% of replicates only at about 500 informative reads, and is wrong by
more than that in half of replicates at 50 reads.  The manuscript's per-sample
test uses a floor of 10.  This script re-runs the astrocyte-versus-neuron
comparison across a range of floors so the cost of the correct floor is visible.

Usage:  python3 -I 23_depth_floor.py
"""
import csv, sys, json, os
from collections import defaultdict
import numpy as np
from scipy.optimize import nnls
from scipy.stats import mannwhitneyu

csv.field_size_limit(sys.maxsize)
S = "/private/tmp/claude-502/s/197291139343/scratchpad"
OUT = "results"
ORDER = ["J_cA1", "J_A1c", "J_A1A2", "J_cA2", "J_A2c", "J_cc"]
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
    if t <= 0:
        return None, None
    return float((x[1] + x[3]) / t), float((x[2] + x[3]) / t)

def main():
    res = {}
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

        print(f"\n=== {species} (curated cohort) ===")
        print(f"  {'floor':>7s} {'astro n':>8s} {'neuron n':>9s} "
              f"{'astro A1':>9s} {'neuron A1':>10s} {'p (A1)':>11s} "
              f"{'astro A2':>9s} {'neuron A2':>10s} {'p (A2)':>11s}")
        rows = []
        for floor in (10, 50, 100, 200, 500, 1000, 2000):
            vals = defaultdict(lambda: {"A1": [], "A2": []})
            for key, c in bysample.items():
                if sum(c.values()) < floor:
                    continue
                a1, a2 = joint(np.array([float(c[k]) for k in ORDER]))
                if a1 is None:
                    continue
                vals[cellof[key]]["A1"].append(a1)
                vals[cellof[key]]["A2"].append(a2)
            a, n = vals["astrocyte"], vals["neuron"]
            na, nn = len(a["A1"]), len(n["A1"])
            if na >= 3 and nn >= 3:
                p1 = float(mannwhitneyu(a["A1"], n["A1"], alternative="two-sided")[1])
                p2 = float(mannwhitneyu(a["A2"], n["A2"], alternative="two-sided")[1])
            else:
                p1 = p2 = float("nan")
            ma1 = float(np.median(a["A1"])) if na else float("nan")
            mn1 = float(np.median(n["A1"])) if nn else float("nan")
            ma2 = float(np.median(a["A2"])) if na else float("nan")
            mn2 = float(np.median(n["A2"])) if nn else float("nan")
            print(f"  {floor:>7,} {na:>8,} {nn:>9,} {ma1:>9.4f} {mn1:>10.4f} "
                  f"{p1:>11.2e} {ma2:>9.4f} {mn2:>10.4f} {p2:>11.2e}")
            rows.append({"floor": floor, "n_astro": na, "n_neuron": nn,
                         "median_astro_A1": ma1, "median_neuron_A1": mn1, "p_A1": p1,
                         "median_astro_A2": ma2, "median_neuron_A2": mn2, "p_A2": p2})
        res[species] = rows
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(f"{OUT}/23_depth_floor.json", "w"), indent=1)
    print(f"\nwrote {OUT}/23_depth_floor.json")

if __name__ == "__main__":
    main()
