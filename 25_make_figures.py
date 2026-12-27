"""Regenerate every figure in the revised manuscript from the result JSON."""
import json, os, math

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

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

FIG = _outdir("figures")
plt.rcParams.update({"font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 300,
                     "figure.dpi": 150, "axes.titlesize": 9,
                     "axes.labelsize": 8, "legend.fontsize": 7})
C_AST, C_NEU, C_ORIG, C_CORR = "#2a7fb8", "#d1495b", "#9e9e9e", "#2a7fb8"

J = json.load(open(_find("results/21_joint_estimator.json")))
SIM = json.load(open(_find("results/22_simulate.json")))
DEPTH = json.load(open(_find("results/23_depth_floor.json")))
CONF = json.load(open(_find("results/24_coverage_confound.json")))
FLOW = json.load(open(_find("results/20_flow_conservation.json")))
CUR = {s: json.load(open(_find(f"results/19_curated_{s}.json")))["summary"]
       for s in ("mouse", "human")}

# ---------------------------------------------------------------- Figure 1
def fig1():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.1, 2.5),
                                 gridspec_kw={"width_ratios": [1.15, 1]})
    # four configurations
    cfgs = [("$-$A", [0, 0]), ("A1", [1, 0]), ("A2", [0, 1]), ("A1A2", [1, 1])]
    y = 3.2
    for label, (a1, a2) in cfgs:
        ax.add_patch(Rectangle((0.0, y), 0.9, 0.42, fc="#d7d7d7", ec="k", lw=0.5))
        ax.add_patch(Rectangle((3.9, y), 0.9, 0.42, fc="#d7d7d7", ec="k", lw=0.5))
        ax.plot([0.9, 3.9], [y + 0.21, y + 0.21], "k-", lw=0.6, zorder=0)
        if a1:
            ax.add_patch(Rectangle((1.45, y), 0.6, 0.42, fc=C_NEU, ec="k", lw=0.5))
            ax.text(1.75, y + 0.21, "A1", ha="center", va="center",
                    color="w", fontsize=6.5, weight="bold")
        if a2:
            ax.add_patch(Rectangle((2.75, y), 0.6, 0.42, fc=C_AST, ec="k", lw=0.5))
            ax.text(3.05, y + 0.21, "A2", ha="center", va="center",
                    color="w", fontsize=6.5, weight="bold")
        ax.text(-0.25, y + 0.21, label, ha="right", va="center", fontsize=8)
        y -= 0.78
    ax.text(0.45, 3.85, "constitutive", ha="center", fontsize=6.5)
    ax.text(4.35, 3.85, "constitutive", ha="center", fontsize=6.5)
    ax.set_xlim(-1.0, 5.1); ax.set_ylim(0.6, 4.2); ax.axis("off")
    ax.set_title("Four configurations of the NLGN1 A site", loc="left", pad=12)

    # the six junctions and which configurations generate them
    rows = [("$J_{cA1}$", "$x_1 + x_{12}$"), ("$J_{A1c}$", "$x_1$"),
            ("$J_{A1A2}$", "$x_{12}$"), ("$J_{cA2}$", "$x_2$"),
            ("$J_{A2c}$", "$x_2 + x_{12}$"), ("$J_{cc}$", "$x_0$")]
    mouse = J["mouse/curated"]["by_cell"]["neuron"]["junctions"]
    human = J["human/curated"]["by_cell"]["neuron"]["junctions"]
    keys = ["J_cA1", "J_A1c", "J_A1A2", "J_cA2", "J_A2c", "J_cc"]
    bx.axis("off")
    bx.set_xlim(0, 1.06); bx.set_ylim(-0.04, 1.02)
    bx.text(0.00, 0.95, "junction", fontsize=7.5, weight="bold")
    bx.text(0.23, 0.95, "from", fontsize=7.5, weight="bold")
    bx.text(0.74, 0.95, "mouse", fontsize=7.5, weight="bold", ha="right")
    bx.text(1.04, 0.95, "human", fontsize=7.5, weight="bold", ha="right")
    for i, ((nm, gen), k) in enumerate(zip(rows, keys)):
        yy = 0.80 - i * 0.145
        bx.text(0.00, yy, nm, fontsize=8)
        bx.text(0.23, yy, gen, fontsize=8)
        bx.text(0.74, yy, f"{mouse[k]:,}", fontsize=7.5, ha="right")
        bx.text(1.04, yy, f"{human[k]:,}", fontsize=7.5, ha="right")
    bx.set_title("Six junctions resolve them (neuron cohort reads)", loc="left",
                 pad=12)
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig1_model.png", bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- Figure 2
def fig2():
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.6), sharey=False)
    cells = ["astrocyte", "neuron", "microglia", "oligo", "opc", "endothel"]
    short = ["astro", "neuron", "micro", "oligo", "OPC", "endo"]
    for ax, sp in zip(axes, ("mouse", "human")):
        s = CUR[sp]
        kept = np.array([s[c]["n_runs"] for c in cells], float)
        tum = np.array([s[c]["rejected"].get("tumour", 0) for c in cells], float)
        line = np.array([s[c]["rejected"].get("cell_line", 0) for c in cells], float)
        plu = np.array([s[c]["rejected"].get("pluripotent", 0) for c in cells], float)
        tot = kept + tum + line + plu
        tot[tot == 0] = 1
        x = np.arange(len(cells))
        b = np.zeros(len(cells))
        for v, col, lab in ((kept, "#3b7a57", "retained"),
                            (tum, "#d1495b", "tumour"),
                            (line, "#e8a33d", "cell line"),
                            (plu, "#6a5acd", "iPSC / organoid")):
            ax.bar(x, 100 * v / tot, bottom=b, color=col, width=0.74,
                   label=lab, edgecolor="white", linewidth=0.4)
            b += 100 * v / tot
        ax.set_xticks(x); ax.set_xticklabels(short, rotation=35, ha="right")
        ax.set_ylim(0, 100); ax.set_ylabel("% of matched runs" if sp == "mouse" else "")
        ax.set_title(f"{sp}: composition of the metadata-matched cohort", loc="left")
        for xi, c in zip(x, cells):
            ax.text(xi, 101.5, f"{s[c]['n_runs']:,}", ha="center", fontsize=5.8,
                    rotation=0, color="#333")
    axes[1].legend(loc="lower right", frameon=False, ncol=1)
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig2_cohorts.png", bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- Figure 3
def fig3():
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(7.1, 2.3))
    cp = SIM["coupling"]
    sel = [r for r in cp if "double insert" in r["scenario"]]
    frac = [0, 5, 20, 40]
    ax.plot(frac, [r["true_A1"] for r in sel], "k--", lw=1, label="truth")
    ax.plot(frac, [r["trip_A1"] for r in sel], "o-", color=C_ORIG, ms=3.5,
            label="independent triplets")
    ax.plot(frac, [r["joint_A1"] for r in sel], "s-", color=C_CORR, ms=3.5,
            label="coupled (six junction)")
    ax.set_xlabel("double-insert isoform (% of pool)")
    ax.set_ylabel(r"estimated $\Psi_{A1}$")
    ax.set_title("Coupling", loc="left"); ax.legend(frameon=False, loc="upper left")

    a2 = SIM["a2_only"]
    xs = [0, 10, 20, 40, 60]
    bx.axhline(0.10, color="k", ls="--", lw=1, label="truth (0.10)")
    bx.plot(xs, [r["trip_A1"] for r in a2], "o-", color=C_ORIG, ms=3.5)
    bx.plot(xs, [r["joint_A1"] for r in a2], "s-", color=C_CORR, ms=3.5)
    bx.set_xlabel("A2-only molecules (% of pool)")
    bx.set_ylabel(r"estimated $\Psi_{A1}$")
    bx.set_title("Omitted denominator", loc="left"); bx.legend(frameon=False)

    d = SIM["depth"]
    dep = [r["depth"] for r in d["rows"]]
    bx2 = cx
    bx2.plot(dep, [r["frac_err_gt_0.01"] for r in d["rows"]], "o-",
             color="#333", ms=3.5)
    bx2.axhline(0.05, color=C_NEU, ls=":", lw=1)
    bx2.axvline(500, color=C_NEU, ls=":", lw=1)
    bx2.set_xscale("log"); bx2.set_xlabel("informative reads per sample")
    bx2.set_ylabel(r"P$(|\hat\Psi-\Psi|>0.01)$")
    bx2.set_title("Depth", loc="left")
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig3_estimator.png", bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- Figure 4
def fig4():
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.4))
    for ax, sp in zip(axes, ("mouse", "human")):
        rows = DEPTH[sp]
        fl = [r["floor"] for r in rows]
        ax.plot(fl, [r["n_astro"] for r in rows], "o-", color=C_AST, ms=3.5,
                label="astrocyte samples")
        ax.plot(fl, [r["n_neuron"] for r in rows], "s-", color=C_NEU, ms=3.5,
                label="neuron samples")
        ax.axvline(500, color="#333", ls=":", lw=1)
        ax.text(520, max(r["n_neuron"] for r in rows) * 0.30,
                "depth required\nfor 0.01 accuracy", fontsize=6, color="#333")
        ax.set_xscale("log"); ax.set_yscale("symlog", linthresh=1)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("depth floor (informative reads)")
        ax.set_ylabel("samples passing" if sp == "mouse" else "")
        ax.set_title(f"{sp}: cohort survival against depth floor", loc="left")
    axes[0].legend(frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig4_depth.png", bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- Figure 5
def fig5():
    fig, axes = plt.subplots(1, 3, figsize=(7.1, 2.5),
                             gridspec_kw={"width_ratios": [1, 1, 0.95]})
    labels = ["original\ntriplet", "original\ncoupled", "curated\ntriplet",
              "curated\ncoupled"]
    for ax, site in zip(axes[:2], ("A1", "A2")):
        w = 0.36
        x = np.arange(4)
        for off, cell, col in ((-w / 2, "astrocyte", C_AST), (w / 2, "neuron", C_NEU)):
            vals = []
            for coh in ("original", "curated"):
                for est in ("trip", "joint"):
                    v = J[f"mouse/{coh}"]["by_cell"].get(cell)
                    vals.append(v["pooled"][f"{site}_{est}"] if v else np.nan)
            vals = [vals[0], vals[1], vals[2], vals[3]]
            ax.bar(x + off, vals, width=w, color=col, label=cell,
                   edgecolor="white", linewidth=0.4)
        ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=6.3)
        ax.set_ylabel(r"pooled $\Psi$" if site == "A1" else "")
        ax.set_title(f"mouse NLGN1 {site}", loc="left")
    axes[0].legend(frameon=False)

    # depth-matched control, both species
    cx = axes[2]
    groups, av, nv = [], [], []
    for sp in ("mouse", "human"):
        c = CONF.get(sp)
        if not c:
            continue
        for site in ("A1", "A2"):
            groups.append(f"{sp[0].upper()} {site}")
            av.append(c["depth_matched"][f"astro_median_{site}"])
            nv.append(c["depth_matched"][f"neuron_median_{site}"])
    x = np.arange(len(groups)); w = 0.36
    cx.bar(x - w / 2, av, width=w, color=C_AST, label="astrocyte",
           edgecolor="white", linewidth=0.4)
    cx.bar(x + w / 2, nv, width=w, color=C_NEU, label="neuron (depth-matched)",
           edgecolor="white", linewidth=0.4)
    cx.set_xticks(x); cx.set_xticklabels(groups, fontsize=7)
    cx.set_ylabel(r"median per-sample $\Psi$")
    cx.set_title("After depth matching", loc="left")
    cx.legend(frameon=False, fontsize=6.3)
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig5_corrected.png", bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- Figure 6
def fig6():
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    cs = FLOW["cassettes"]
    R = np.array([abs(math.log2(c["reads_left"] / c["reads_right"])) for c in cs])
    ax.hist(R, bins=np.linspace(0, 8, 33), color="#b8b8b8", edgecolor="white",
            linewidth=0.4)
    top = ax.get_ylim()[1]
    for v, lab, col in ((abs(math.log2(163961 / 47812)), "mouse A1", C_NEU),
                        (abs(math.log2(95978 / 117528)), "mouse A2", C_AST)):
        ax.axvline(v, color=col, lw=1.3)
        ax.annotate(lab, xy=(v, top * 0.97), xytext=(v + 0.35, top * 0.97),
                    fontsize=6.5, color=col, va="top", ha="left")
    ax.set_ylim(0, top * 1.05)
    ax.set_xlabel(r"$|\log_2$ (entry reads / exit reads)$|$")
    ax.set_ylabel(f"cassette exons (n={len(R)})")
    ax.set_title("Flow conservation at cassette exons", loc="left")
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig6_flow.png", bbox_inches="tight")
    plt.close(fig)

for f in (fig1, fig2, fig3, fig4, fig5, fig6):
    f(); print(f"  {f.__name__} ok")
print("figures written to", FIG)
