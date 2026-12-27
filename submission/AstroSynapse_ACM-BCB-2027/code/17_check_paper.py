"""Verify every quantitative claim in the manuscript against the result JSONs,
and assert that the claims the audit falsified are absent from the text.

Run after any re-analysis.  A failure means the manuscript and the data have
drifted apart.
"""
import json, sys

import os as _os

def _find(rel):
    """Locate a data or source file whether the script is run from the repository
    root or from the code/ directory of the packaged submission, where results/
    sits beside code/ and the manuscript sits under source/."""
    here = _os.path.dirname(_os.path.abspath(__file__))
    for base in (_os.getcwd(), here, _os.path.dirname(here)):
        for sub in ("", "source"):
            cand = _os.path.join(base, sub, rel)
            if _os.path.exists(cand):
                return cand
    return rel


def _outdir(name):
    """Pick the existing output directory, preferring the packaged layout."""
    here = _os.path.dirname(_os.path.abspath(__file__))
    for base in (_os.getcwd(), here, _os.path.dirname(here)):
        for sub in ("", "source"):
            cand = _os.path.join(base, sub, name)
            if _os.path.isdir(cand):
                return cand
    _os.makedirs(name, exist_ok=True)
    return name


G = json.load(open(_find("results/21_joint_estimator.json")))
SIM = json.load(open(_find("results/22_simulate.json")))
DEP = json.load(open(_find("results/23_depth_floor.json")))
CON = json.load(open(_find("results/24_coverage_confound.json")))
FLW = json.load(open(_find("results/20_flow_conservation.json")))
CUR = {s: json.load(open(_find(f"results/19_curated_{s}.json")))["summary"]
       for s in ("mouse", "human")}
tex = open(_find("splicing_paper.tex")).read()
# line wrapping in the source must not hide a phrase from the checks
import re as _re
flat = _re.sub(r"\s+", " ", tex)
ok = bad = 0

def chk(label, claimed, actual, tol=0.0006):
    global ok, bad
    good = abs(claimed - actual) <= tol
    print(f"  {'OK ' if good else 'BAD'}  {label:<48s} paper={claimed:<10} data={actual:.4f}")
    ok, bad = (ok + 1, bad) if good else (ok, bad + 1)

def present(s):
    global ok, bad
    good = _re.sub(r"\s+", " ", s) in flat
    print(f"  {'OK ' if good else 'BAD'}  present: {s[:60]}")
    ok, bad = (ok + 1, bad) if good else (ok, bad + 1)

def absent(s):
    global ok, bad
    good = _re.sub(r"\s+", " ", s) not in flat
    print(f"  {'OK ' if good else 'BAD'}  absent : {s[:60]}")
    ok, bad = (ok + 1, bad) if good else (ok, bad + 1)

print("=== headline Psi values (curated cohort, coupled estimator) ===")
mc = G["mouse/curated"]["by_cell"]; hc = G["human/curated"]["by_cell"]
chk("mouse A1 astrocyte", 0.029, mc["astrocyte"]["pooled"]["A1_joint"], 0.0006)
chk("mouse A1 neuron",    0.091, mc["neuron"]["pooled"]["A1_joint"], 0.0006)
chk("human A1 astrocyte", 0.007, hc["astrocyte"]["pooled"]["A1_joint"], 0.0006)
chk("human A1 neuron",    0.177, hc["neuron"]["pooled"]["A1_joint"], 0.0006)

print("\n=== the four-way grid ===")
mo = G["mouse/original"]["by_cell"]; ho = G["human/original"]["by_cell"]
chk("mouse astro A1 triplet",  0.0224, mo["astrocyte"]["pooled"]["A1_trip"])
chk("mouse astro A1 coupled",  0.0293, mo["astrocyte"]["pooled"]["A1_joint"])
chk("mouse neuron A1 triplet", 0.0935, mo["neuron"]["pooled"]["A1_trip"])
chk("human astro A1 original", 0.0185, ho["astrocyte"]["pooled"]["A1_trip"])
chk("human astro A1 curated",  0.0043, hc["astrocyte"]["pooled"]["A1_trip"])
chk("human neuron A1 original",0.0840, ho["neuron"]["pooled"]["A1_trip"])
chk("human neuron A1 curated", 0.1802, hc["neuron"]["pooled"]["A1_trip"])
r_mouse_t = mo["neuron"]["pooled"]["A1_trip"] / mo["astrocyte"]["pooled"]["A1_trip"]
r_mouse_j = mo["neuron"]["pooled"]["A1_joint"] / mo["astrocyte"]["pooled"]["A1_joint"]
r_hum_t = hc["neuron"]["pooled"]["A1_trip"] / hc["astrocyte"]["pooled"]["A1_trip"]
r_hum_j = hc["neuron"]["pooled"]["A1_joint"] / hc["astrocyte"]["pooled"]["A1_joint"]
chk("mouse ratio, triplet", 4.2, r_mouse_t, 0.05)
chk("mouse ratio, coupled", 3.2, r_mouse_j, 0.05)
chk("human ratio, curated triplet", 42.0, r_hum_t, 0.05)
chk("human ratio, curated coupled", 25.2, r_hum_j, 0.05)

print("\n=== cohort curation ===")
hn = CUR["human"]["neuron"]; mn = CUR["mouse"]["neuron"]
hpct = 100 * hn["rejected"]["any"] / (hn["n_runs"] + hn["rejected"]["any"])
mpct = 100 * mn["rejected"]["any"] / (mn["n_runs"] + mn["rejected"]["any"])
chk("human neuron % excluded", 87, hpct, 0.5)
chk("mouse neuron % excluded", 2, mpct, 0.5)
chk("human neuron iPSC/organoid runs", 1313, hn["rejected"]["pluripotent"], 0)
chk("human oligodendrocyte runs retained", 0, CUR["human"]["oligo"]["n_runs"], 0)
chk("human astrocyte runs retained", 97, CUR["human"]["astrocyte"]["n_runs"], 0)
chk("human astrocyte studies", 5, CUR["human"]["astrocyte"]["n_studies"], 0)
chk("human microglia runs", 6, CUR["human"]["microglia"]["n_runs"], 0)

print("\n=== simulation ===")
d40 = [r for r in SIM["coupling"] if r["scenario"] == "40% double insert"][0]
chk("40% double insert, true A1", 0.50, d40["true_A1"], 0.001)
chk("40% double insert, triplet", 0.429, d40["trip_A1"], 0.001)
a0 = [r for r in SIM["a2_only"] if "  0%" in r["scenario"]][0]
a60 = [r for r in SIM["a2_only"] if " 60%" in r["scenario"]][0]
chk("A2-only 0%, triplet A1", 0.077, a0["trip_A1"], 0.001)
chk("A2-only 60%, triplet A1", 0.200, a60["trip_A1"], 0.001)
dep = {r["depth"]: r for r in SIM["depth"]["rows"]}
chk("accuracy at depth 500",  1 - 0.98, dep[500]["frac_err_gt_0.01"], 0.01)
chk("accuracy at depth 200",  1 - 0.90, dep[200]["frac_err_gt_0.01"], 0.01)
chk("accuracy at depth 50",   1 - 0.51, dep[50]["frac_err_gt_0.01"], 0.01)
imb = {r["scenario"]: r for r in SIM["imbalance"]}
chk("3x imbalance, astro triplet", 0.0276, imb["astrocyte-like (low)"]["trip_A1"])
chk("3x imbalance, astro coupled", 0.0333, imb["astrocyte-like (low)"]["joint_A1"])
chk("3x imbalance, neuron triplet", 0.1710, imb["neuron-like (high)"]["trip_A1"])
chk("3x imbalance, neuron coupled", 0.1858, imb["neuron-like (high)"]["joint_A1"])

print("\n=== depth floor ===")
f500 = [r for r in DEP["mouse"] if r["floor"] == 500][0]
f100 = [r for r in DEP["mouse"] if r["floor"] == 100][0]
chk("mouse samples at floor 500", 0, f500["n_astro"] + f500["n_neuron"], 0)
chk("mouse astrocytes at floor 100", 0, f100["n_astro"], 0)
h500 = [r for r in DEP["human"] if r["floor"] == 500][0]
chk("human samples at floor 500", 0, h500["n_astro"] + h500["n_neuron"], 0)

print("\n=== depth confound and matching ===")
cm, ch = CON["mouse"], CON["human"]
chk("mouse median astro depth", 16, cm["median_depth_astro"], 0.5)
chk("mouse neuron/astro depth ratio", 2.5,
    cm["median_depth_neuron"] / cm["median_depth_astro"], 0.05)
chk("mouse depth-difference p", 2.5e-13, cm["depth_p"], 1e-14)
chk("human depth-difference p", 1.2e-4, ch["depth_p"], 1e-5)
chk("human median astro depth", 41, ch["median_depth_astro"], 0.6)
chk("human neuron/astro depth ratio", 0.50,
    ch["median_depth_neuron"] / ch["median_depth_astro"], 0.01)
chk("mouse zero-inclusion fraction, astro A1", 0.70, cm["zero_inclusion"]["A1_astro"], 0.01)
chk("mouse matched neuron median A1", 0.0682, cm["depth_matched"]["neuron_median_A1"], 0.002)
chk("human matched neuron median A1", 0.1743, ch["depth_matched"]["neuron_median_A1"], 0.002)
chk("human matched astro median A1", 0.0068, ch["depth_matched"]["astro_median_A1"], 0.002)
chk("mouse draws failing p<0.05", 0.0, cm["depth_matched"]["frac_p_A1_ns"], 0.0)
chk("human draws failing p<0.05", 0.0, ch["depth_matched"]["frac_p_A1_ns"], 0.0)

print("\n=== index horizon ===")
HZ = json.load(open(_find("results/28_index_horizon.json")))
chk("srav3h snapshot ceiling", 10230240, HZ["compilations"]["srav3h"]["max_run_accession"], 0)
chk("accessions past snapshot", 216356, HZ["accessions_past_snapshot"], 0)
chk("audit runs reachable", 0, sum(1 for v in HZ["audit_runs"].values() if v["in_srav3h"]), 0)
chk("audit runs accounted for", 6, len(HZ["audit_runs"]), 0)
present("SRR10230240")
present("SRP229967")
present("216{,}356")
for j, v in HZ["motifs"].items():
    chk(f"{j} donor motif GT", 1, 1 if v["donor"] == "GT" else 0, 0)

print("\n=== study robustness ===")
ROB = json.load(open(_find("results/27_study_robustness.json")))
for sp, n in (("mouse", 76), ("human", 26)):
    r = ROB[sp]
    chk(f"{sp} leave-one-out tests", n, r["n_loo"], 0)
    chk(f"{sp} of which significant", n, r["n_loo_significant"], 0)
chk("mouse worst leave-one-out p", 8.2e-14,
    ROB["mouse"]["worst_leave_one_out"]["p"], 1e-15)
chk("human worst leave-one-out p", 2.8e-3,
    ROB["human"]["worst_leave_one_out"]["p"], 1e-4)
ws = {x["study"]: x for x in ROB["mouse"]["within_study"]}
chk("within SRP066489 p", 3.7e-3, ws["SRP066489"]["p"], 1e-4)
chk("within SRP066728 p", 6.0e-4, ws["SRP066728"]["p"], 1e-5)
cs = ROB["condition_split"]
chk("SRP066489 vehicle arm p", 1.5e-2, cs["SRP066489/vehicle"]["p"], 1e-3)
chk("SRP066728 PS2APP arm p", 5.7e-3, cs["SRP066728/PS2APP"]["p"], 1e-4)

print("\n=== flow conservation ===")
chk("control cassette exons", 185, FLW["n_cassettes"], 0)
chk("regression slope", 0.045, FLW["slope"], 0.002)
chk("slope standard error", 0.075, FLW["slope_se"], 0.002)
chk("R squared", 0.002, FLW["r2"], 0.001)

print("\n=== claims the audit falsified must be gone ===")
for s in ["never across non-neuronal cell types",
          "They did not profile",
          "no cell-type difference whatsoever",
          "excluding an artifact of the pipeline",
          "Single-cell data cannot supply it",
          "in \\emph{every} non-neuronal",
          "High A-site inclusion is a property of neurons"]:
    absent(s)

# The withdrawn human oligodendrocyte value may appear once, and only in the
# sentence that withdraws it.
_n = tex.count("0.0005")
_w = "value an earlier draft of this work reported for them is withdrawn" in flat
print(f"  {'OK ' if _n == 1 and _w else 'BAD'}  0.0005 appears only where it is withdrawn "
      f"(count={_n}, withdrawal sentence present={_w})")
ok, bad = (ok + 1, bad) if (_n == 1 and _w) else (ok, bad + 1)

print("\n=== precedence must be stated ===")
present("essentially absent from NLGN1 in astrocytes")
present("reproduce it rather than claim it")
present("GSE115746")

print(f"\n{ok} passed, {bad} failed")
sys.exit(1 if bad else 0)
