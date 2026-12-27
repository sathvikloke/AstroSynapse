"""Emit every LaTeX table body in the revised manuscript from the result JSON.
No number in the paper is transcribed by hand."""
import json, os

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


T = _outdir("tables")
J = json.load(open(_find("results/21_joint_estimator.json")))
SIM = json.load(open(_find("results/22_simulate.json")))
DEPTH = json.load(open(_find("results/23_depth_floor.json")))
CONF = json.load(open(_find("results/24_coverage_confound.json")))
FLOW = json.load(open(_find("results/20_flow_conservation.json")))
CUR = {s: json.load(open(_find(f"results/19_curated_{s}.json")))["summary"]
       for s in ("mouse", "human")}
CELLS = ["astrocyte", "neuron", "microglia", "oligo", "opc", "endothel"]
NICE = {"astrocyte": "Astrocyte", "neuron": "Neuron", "microglia": "Microglia",
        "oligo": "Oligodendrocyte", "opc": "OPC", "endothel": "Endothelial"}

def esc(t):
    """Escape LaTeX specials in free text.  Scenario labels carry literal '%',
    which silently comments out the rest of the row and leaves the table
    unterminated."""
    return (str(t).replace("\\", "\\textbackslash{}").replace("%", "\\%")
            .replace("_", "\\_").replace("&", "\\&").replace("#", "\\#"))


def w(name, lines):
    # \bottomrule is emitted here rather than in the document body.  A file
    # pulled in with \input must not end on a dangling \\: the \\ scans past the
    # file boundary for its optional argument, and the \bottomrule that would
    # follow it in the body then raises "Misplaced \noalign".  Closing the rule
    # inside the file avoids the boundary entirely.
    lines = list(lines) + ["\\bottomrule"]
    open(f"{T}/{name}.tex", "w").write("\n".join(lines) + "\n")
    print(f"  wrote {T}/{name}.tex ({len(lines)-1} rows)")

# --- cohort curation -------------------------------------------------------
rows = []
for sp in ("mouse", "human"):
    s = CUR[sp]
    for i, c in enumerate(CELLS):
        v = s[c]; r = v["rejected"]
        excl = r.get("any", 0)
        tot = v["n_runs"] + excl
        pct = 100.0 * excl / tot if tot else 0.0
        lead = f"\\emph{{{sp}}}" if i == 0 else ""
        rows.append(f"{lead} & {NICE[c]} & {v['n_runs']:,} & {v['n_samples']:,} & "
                    f"{v['n_studies']:,} & {r.get('tumour',0):,} & "
                    f"{r.get('cell_line',0):,} & {r.get('pluripotent',0):,} & "
                    f"{pct:.0f}\\% \\\\")
    if sp == "mouse":
        rows.append("\\midrule")
w("cohorts", rows)

# --- four-way grid ---------------------------------------------------------
rows = []
for sp in ("mouse", "human"):
    for i, (coh, est) in enumerate([("original", "trip"), ("original", "joint"),
                                    ("curated", "trip"), ("curated", "joint")]):
        bc = J[f"{sp}/{coh}"]["by_cell"]
        a, n = bc.get("astrocyte"), bc.get("neuron")
        f = lambda d, k: (f"{d['pooled'][k]:.4f}" if d and d["pooled"][k] is not None
                          else "--")
        ratio = "--"
        if a and n and a["pooled"][f"A1_{est}"]:
            ratio = f"{n['pooled'][f'A1_{est}']/a['pooled'][f'A1_{est}']:.1f}"
        lead = f"\\emph{{{sp}}}" if i == 0 else ""
        nm = "triplet" if est == "trip" else "coupled"
        rows.append(f"{lead} & {coh} & {nm} & {f(a,f'A1_{est}')} & {f(n,f'A1_{est}')} "
                    f"& {ratio} & {f(a,f'A2_{est}')} & {f(n,f'A2_{est}')} & "
                    f"{a['n_samples'] if a else 0:,} & {n['n_samples'] if n else 0:,} \\\\")
    if sp == "mouse":
        rows.append("\\midrule")
w("grid", rows)

# --- simulation bias -------------------------------------------------------
rows = []
for r in SIM["coupling"]:
    rows.append(f"{esc(r['scenario'])} & {r['true_A1']:.4f} & {r['trip_A1']:.4f} & "
                f"{r['bias_trip_A1']:+.4f} & {r['joint_A1']:.4f} & "
                f"{r['bias_joint_A1']:+.4f} \\\\")
w("sim_coupling", rows)

rows = []
for r in SIM["a2_only"]:
    rows.append(f"{esc(r['scenario'])} & {r['true_A1']:.4f} & {r['trip_A1']:.4f} & "
                f"{r['bias_trip_A1']:+.4f} & {r['joint_A1']:.4f} & "
                f"{r['bias_joint_A1']:+.4f} \\\\")
w("sim_a2only", rows)

rows = []
for r in SIM["depth"]["rows"]:
    rows.append(f"{r['depth']:,} & {r['joint_A1']:.4f} & {r['sd_joint_A1']:.4f} & "
                f"{r['frac_err_gt_0.01']:.3f} \\\\")
w("sim_depth", rows)

# --- depth floor survival --------------------------------------------------
rows = []
for sp in ("mouse", "human"):
    for i, r in enumerate(DEPTH[sp]):
        g = lambda v: ("--" if v != v else f"{v:.4f}")
        gp = lambda v: ("--" if v != v else f"{v:.1e}")
        lead = f"\\emph{{{sp}}}" if i == 0 else ""
        rows.append(f"{lead} & {r['floor']:,} & {r['n_astro']:,} & {r['n_neuron']:,} & "
                    f"{g(r['median_astro_A1'])} & {g(r['median_neuron_A1'])} & "
                    f"{gp(r['p_A1'])} & {gp(r['p_A2'])} \\\\")
    if sp == "mouse":
        rows.append("\\midrule")
w("depth_floor", rows)

# --- depth-matched control -------------------------------------------------
rows = []
for sp in ("mouse", "human"):
    c = CONF.get(sp)
    if not c:
        continue
    dm = c["depth_matched"]
    rows.append(f"\\emph{{{sp}}} & {c['n_astro']:,} & {c['n_neuron']:,} & "
                f"{c['median_depth_astro']:.0f} & {c['median_depth_neuron']:.0f} & "
                f"{c['median_depth_neuron']/c['median_depth_astro']:.2f} & "
                f"{dm['astro_median_A1']:.4f} & {dm['neuron_median_A1']:.4f} & "
                f"{dm['p_A1_median']:.1e} & {dm['frac_p_A1_ns']:.2f} \\\\")
w("depth_matched", rows)

# --- study robustness ------------------------------------------------------
ROB = json.load(open(_find("results/27_study_robustness.json")))
rows = []
for sp in ("mouse", "human"):
    r = ROB[sp]
    def row(label, d):
        return (f"{label} & {d['n_astro']:,} & {d['n_neuron']:,} & "
                f"{d['median_astro']:.4f} & {d['median_neuron']:.4f} & "
                f"{d['p']:.1e} \\\\")
    rows.append(f"\\emph{{{sp}}} & " + row("all studies", r["all"])[2:].lstrip())
    rows[-1] = (f"\\emph{{{sp}}} & all studies & {r['all']['n_astro']:,} & "
                f"{r['all']['n_neuron']:,} & {r['all']['median_astro']:.4f} & "
                f"{r['all']['median_neuron']:.4f} & {r['all']['p']:.1e} \\\\")
    wo = r["worst_leave_one_out"]
    rows.append(f" & worst leave-one-out & {wo['n_astro']:,} & {wo['n_neuron']:,} & "
                f"{wo['median_astro']:.4f} & {wo['median_neuron']:.4f} & "
                f"{wo['p']:.1e} \\\\")
    for ws in r["within_study"]:
        rows.append(f" & within {ws['study']} & {ws['n_astro']:,} & {ws['n_neuron']:,} & "
                    f"{ws['median_astro']:.4f} & {ws['median_neuron']:.4f} & "
                    f"{ws['p']:.1e} \\\\")
    if sp == "mouse":
        for k, v in ROB["condition_split"].items():
            if not v:
                continue
            arm = k.split("/")[1]
            rows.append(f" & {esc(arm)} arm only & {v['n_astro']:,} & {v['n_neuron']:,} & "
                        f"{v['median_astro']:.4f} & {v['median_neuron']:.4f} & "
                        f"{v['p']:.1e} \\\\")
        rows.append("\\midrule")
w("robustness", rows)

# --- flow conservation -----------------------------------------------------
rows = [f"Cassette exons analysed & {FLOW['n_cassettes']:,} \\\\",
        f"Regression slope $b$ & ${FLOW['slope']:+.3f} \\pm {FLOW['slope_se']:.3f}$ \\\\",
        f"$R^2$ & {FLOW['r2']:.3f} \\\\"]
w("flow", rows)
print("all tables written")
