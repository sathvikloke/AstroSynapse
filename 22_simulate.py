"""Validate the coupled estimator against the independent-triplet estimator on
synthetic mixtures with known ground truth.

Four configurations are mixed at known proportions, reads are drawn from the six
junctions under a Poisson model, and both estimators are run on the result.  This
answers questions the real data cannot: how biased each estimator is, how that
bias depends on the abundance of the double-insert isoform, how depth and unequal
junction detection degrade each one, and below what depth an estimate should not
be reported at all.

Usage:  python3 -I 22_simulate.py
"""
import json, os
import numpy as np
from scipy.optimize import nnls

OUT = "results"
RNG = np.random.default_rng(20270101)
ORDER = ["J_cA1", "J_A1c", "J_A1A2", "J_cA2", "J_A2c", "J_cc"]
DESIGN = np.array([
    [0., 1., 0., 1.], [0., 1., 0., 0.], [0., 0., 0., 1.],
    [0., 0., 1., 0.], [0., 0., 1., 1.], [1., 0., 0., 0.]])

def simulate(x_true, depth, eff=None, rng=RNG):
    """Expected junction counts for abundances x_true at a given depth, with
    optional per-junction detection efficiencies, then Poisson noise."""
    lam = DESIGN @ np.asarray(x_true, float)
    lam = lam / lam.sum() * depth
    if eff is not None:
        lam = lam * np.asarray(eff, float)
    return rng.poisson(lam).astype(float)

def est_triplet(y):
    c = dict(zip(ORDER, y))
    inc1 = 0.5 * (c["J_cA1"] + c["J_A1c"])
    inc2 = 0.5 * (c["J_cA2"] + c["J_A2c"])
    a1 = inc1 / (inc1 + c["J_cc"]) if inc1 + c["J_cc"] > 0 else np.nan
    a2 = inc2 / (inc2 + c["J_cc"]) if inc2 + c["J_cc"] > 0 else np.nan
    return a1, a2

def est_joint(y):
    x, _ = nnls(DESIGN, y)
    t = x.sum()
    if t <= 0:
        return np.nan, np.nan, np.nan
    resid = float(np.linalg.norm(DESIGN @ x - y) / max(np.linalg.norm(y), 1e-9))
    return float((x[1] + x[3]) / t), float((x[2] + x[3]) / t), resid

def truth(x):
    x = np.asarray(x, float); t = x.sum()
    return (x[1] + x[3]) / t, (x[2] + x[3]) / t

def run(name, scenarios, depth, reps=400, eff=None):
    print(f"\n### {name}  (depth={depth}, {reps} replicates per scenario)")
    print(f"  {'scenario':<26s} {'true A1':>8s} {'trip A1':>9s} {'joint A1':>9s} "
          f"{'true A2':>8s} {'trip A2':>9s} {'joint A2':>9s}")
    rows = []
    for label, x in scenarios:
        tA1, tA2 = truth(x)
        T1, T2, J1, J2 = [], [], [], []
        for _ in range(reps):
            y = simulate(x, depth, eff)
            a1, a2 = est_triplet(y); b1, b2, _ = est_joint(y)
            T1.append(a1); T2.append(a2); J1.append(b1); J2.append(b2)
        m = lambda v: float(np.nanmean(v))
        print(f"  {label:<26s} {tA1:>8.4f} {m(T1):>9.4f} {m(J1):>9.4f} "
              f"{tA2:>8.4f} {m(T2):>9.4f} {m(J2):>9.4f}")
        rows.append({"scenario": label, "x_true": list(map(float, x)),
                     "true_A1": tA1, "true_A2": tA2,
                     "trip_A1": m(T1), "joint_A1": m(J1),
                     "trip_A2": m(T2), "joint_A2": m(J2),
                     "bias_trip_A1": m(T1) - tA1, "bias_joint_A1": m(J1) - tA1,
                     "bias_trip_A2": m(T2) - tA2, "bias_joint_A2": m(J2) - tA2})
    return rows

def main():
    out = {}

    # 1. the double-insert isoform is what the triplet estimator cannot see
    sc = [("no double insert",        [80, 10, 10, 0]),
          ("5% double insert",        [75, 10, 10, 5]),
          ("20% double insert",       [60, 10, 10, 20]),
          ("40% double insert",       [40, 10, 10, 40]),
          ("A2-only dominant",        [50, 5, 40, 5]),
          ("A1-only dominant",        [50, 40, 5, 5]),
          ("astrocyte-like (low)",    [970, 10, 15, 5]),
          ("neuron-like (high)",      [800, 60, 110, 30])]
    out["coupling"] = run("Effect of coupling on each estimator", sc, depth=20000)

    # 2. the A2-only path is missing from the triplet A1 denominator
    sc2 = [(f"A2-only = {p:>3d}% of pool", [100 - p - 10, 5, p, 5])
           for p in (0, 10, 20, 40, 60)]
    out["a2_only"] = run("Omitted A2-only molecules inflate triplet Psi_A1",
                         sc2, depth=20000)

    # 3. depth
    print("\n### Depth dependence (astrocyte-like truth, 400 replicates)")
    x = [970, 10, 15, 5]; tA1, tA2 = truth(x)
    print(f"  true A1={tA1:.4f}  true A2={tA2:.4f}")
    print(f"  {'depth':>8s} {'trip A1':>9s} {'joint A1':>9s} {'sd joint':>9s} "
          f"{'frac |err|>0.01':>16s}")
    depth_rows = []
    for d in (50, 100, 200, 500, 1000, 5000, 20000, 100000):
        T, J = [], []
        for _ in range(400):
            y = simulate(x, d)
            a1, _ = est_triplet(y); b1, _, _ = est_joint(y)
            T.append(a1); J.append(b1)
        J = np.array(J, float)
        frac = float(np.nanmean(np.abs(J - tA1) > 0.01))
        print(f"  {d:>8,} {float(np.nanmean(T)):>9.4f} {float(np.nanmean(J)):>9.4f} "
              f"{float(np.nanstd(J)):>9.4f} {frac:>16.3f}")
        depth_rows.append({"depth": d, "trip_A1": float(np.nanmean(T)),
                           "joint_A1": float(np.nanmean(J)),
                           "sd_joint_A1": float(np.nanstd(J)),
                           "frac_err_gt_0.01": frac})
    out["depth"] = {"x_true": x, "true_A1": tA1, "rows": depth_rows}

    # 4. unequal junction detection -- the A1 entry junction carries ~3x the reads
    #    of its exit junctions in both species; test whether that breaks either
    #    estimator when the underlying molecules are unchanged.
    eff = np.array([3.0, 1.0, 1.0, 1.0, 1.0, 1.0])
    out["imbalance"] = run("A1 entry junction over-detected 3x",
                           [("astrocyte-like (low)", [970, 10, 15, 5]),
                            ("neuron-like (high)",   [800, 60, 110, 30])],
                           depth=20000, eff=eff)

    # 5. reliability threshold from the residual
    print("\n### Residual as a reliability flag (neuron-like truth)")
    x = [800, 60, 110, 30]
    print(f"  {'depth':>8s} {'median resid':>13s} {'90th pct resid':>15s}")
    res_rows = []
    for d in (50, 200, 1000, 5000, 20000, 100000):
        R = []
        for _ in range(400):
            _, _, r = est_joint(simulate(x, d))
            if r == r:
                R.append(r)
        print(f"  {d:>8,} {float(np.median(R)):>13.4f} {float(np.percentile(R,90)):>15.4f}")
        res_rows.append({"depth": d, "median_resid": float(np.median(R)),
                         "p90_resid": float(np.percentile(R, 90))})
    out["residual"] = res_rows

    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(f"{OUT}/22_simulate.json", "w"), indent=1)
    print(f"\nwrote {OUT}/22_simulate.json")

if __name__ == "__main__":
    main()
