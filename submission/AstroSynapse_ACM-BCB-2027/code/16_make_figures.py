"""Figures for the splicing paper, drawn from results/14 and results/13."""

import os as _os
# Resolve paths against the package root (the parent of code/) so this runs from
# anywhere in the package, not only from the original repository layout.
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
def _p(rel):
    if not isinstance(rel, str): return rel
    if rel.startswith(("tables/", "figures/")): return _os.path.join(_ROOT, "source", rel)
    if rel.endswith(".tex") and "/" not in rel:  return _os.path.join(_ROOT, "source", rel)
    return _os.path.join(_ROOT, rel)
_builtin_open = open
def open(f, *a, **k): return _builtin_open(_p(f), *a, **k)
_mk = _os.makedirs
_os.makedirs = lambda d, **k: _mk(_p(d), **k)
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

M = json.load(open("results/14_paper_stats.json"))
H = json.load(open("results/13_human_psi.json"))
plt.rcParams.update({"font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 200})
AST, NEU = "#C44E52", "#4C72B0"

# ---- Figure 1: the panel, astrocyte vs neuron at seven splice sites ----
ORDER = [("Nlgn1_A1","$\\it{Nlgn1}$ A1"), ("Nlgn1_siteA","$\\it{Nlgn1}$ A2"),
         ("Nlgn2_siteA","$\\it{Nlgn2}$ A"), ("Nlgn3_siteA","$\\it{Nlgn3}$ A"),
         ("Nrxn1_SS4","$\\it{Nrxn1}$ SS4"), ("Nrxn2_SS4","$\\it{Nrxn2}$ SS4"),
         ("Nrxn3_SS4","$\\it{Nrxn3}$ SS4")]
fig, ax = plt.subplots(figsize=(7.0, 3.1))
x = np.arange(len(ORDER)); w = 0.36
a = [M[k]["by_cell"]["astrocyte"]["psi"] for k,_ in ORDER]
n = [M[k]["by_cell"]["neuron"]["psi"]    for k,_ in ORDER]
ax.bar(x-w/2, a, w, label="Astrocyte", color=AST)
ax.bar(x+w/2, n, w, label="Neuron",    color=NEU)
for i,(k,_) in enumerate(ORDER):
    p = M[k]["astro_vs_neuron"]["per_sample_mwu_p"]
    star = ("n.s." if p > 0.05 else "*" if p > 0.01 else
            "**" if p > 1e-10 else "***")
    ax.text(i, max(a[i], n[i]) + 0.035, star, ha="center", fontsize=7.5,
            color="#444" if star == "n.s." else "black")
ax.set_xticks(x); ax.set_xticklabels([l for _,l in ORDER], fontsize=8)
ax.set_ylabel("$\\Psi$ (inclusion)"); ax.set_ylim(0, 1.06)
ax.legend(frameon=False, fontsize=8, loc="upper left")
ax.set_title("Inclusion at neuroligin and neurexin splice sites, mouse purified cell types",
             fontsize=9, pad=8)
fig.tight_layout(); fig.savefig("figures/fig1_panel.png", bbox_inches="tight"); plt.close(fig)

# ---- Figure 2: all cell types, both NLGN1 inserts, both species ----
CELLS = [("astrocyte","Astrocyte"), ("neuron","Neuron"), ("microglia","Microglia"),
         ("oligo","Oligodend."), ("opc","OPC"), ("endothel","Endothelial")]
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
for ax, (mk, hk, title) in zip(axes, [("Nlgn1_A1","NLGN1_A1","A1 insert"),
                                      ("Nlgn1_siteA","NLGN1_A2","A2 insert")]):
    xs = np.arange(len(CELLS)); w = 0.36
    mv = [M[mk]["by_cell"].get(c, {}).get("psi", np.nan) for c,_ in CELLS]
    hv = [H[hk]["by_cell"].get(c, {}).get("psi", np.nan) for c,_ in CELLS]
    ax.bar(xs-w/2, mv, w, label="Mouse", color="#55A868")
    ax.bar(xs+w/2, hv, w, label="Human", color="#8172B2")
    # annotate n so the reader can see which bars rest on very few samples
    mn = [M[mk]["by_cell"].get(c, {}).get("n_samples", 0) for c,_ in CELLS]
    hn = [H[hk]["by_cell"].get(c, {}).get("n_samples", 0) for c,_ in CELLS]
    top = np.nanmax(mv + hv)
    for i in range(len(CELLS)):
        for off, nn, col in ((-w/2, mn[i], "#2F6B45"), (w/2, hn[i], "#564A7A")):
            ax.text(xs[i]+off, top*0.035, str(nn), ha="center", va="bottom",
                    fontsize=5.6, color=col, rotation=90)
    ax.set_xticks(xs); ax.set_xticklabels([l for _,l in CELLS], rotation=38,
                                          ha="right", fontsize=7.5)
    ax.set_title(title, fontsize=9)
axes[0].set_ylabel("$\\Psi$ (inclusion)")
axes[0].legend(frameon=False, fontsize=8)
fig.suptitle("NLGN1 A-site inclusion across cell types and species", fontsize=9, y=1.02)
fig.tight_layout(); fig.savefig("figures/fig2_celltypes.png", bbox_inches="tight"); plt.close(fig)

# ---- Figure 3: why long reads miss the A site ----
GS, GE = 173396284, 174294372          # human NLGN1, hg38
A1, A2 = 173605534, 173800293
LR_S, LR_E = 174275314, 174281621      # Yang et al. transcript models
fig, ax = plt.subplots(figsize=(7.0, 1.75))
ax.add_patch(plt.Rectangle((GS, 0.42), GE-GS, 0.16, color="#D8D8D8"))
ax.text((GS+GE)/2, 0.66, f"$\\it{{NLGN1}}$, {(GE-GS)/1000:.0f} kb (hg38 chr3)",
        ha="center", fontsize=8.5)
for pos, lab in [(A1,"A1"), (A2,"A2")]:
    ax.plot([pos,pos], [0.38,0.62], color=AST, lw=2.2)
    ax.text(pos, 0.27, lab, ha="center", fontsize=8.5, color=AST, weight="bold")
ax.add_patch(plt.Rectangle((LR_S, 0.40), max(LR_E-LR_S, 5000), 0.20, color=NEU))
ax.annotate("long-read models\nland here (3$'$ fragments)", xy=((LR_S+LR_E)/2, 0.62),
            xytext=((LR_S+LR_E)/2, 0.95), ha="center", fontsize=8, color=NEU,
            arrowprops=dict(arrowstyle="->", color=NEU, lw=1.1))
ax.annotate("", xy=(A2, 0.18), xytext=(LR_S, 0.18),
            arrowprops=dict(arrowstyle="<->", color="#666", lw=0.9))
ax.text((A2+LR_S)/2, 0.07, f"{(LR_S-A2)/1000:.0f} kb", ha="center",
        fontsize=7.5, color="#666")
ax.set_xlim(GS-30000, GE+30000); ax.set_ylim(0, 1.18); ax.axis("off")
fig.tight_layout(); fig.savefig("figures/fig3_longread_gap.png", bbox_inches="tight"); plt.close(fig)
print("wrote figures/fig1_panel.png, fig2_celltypes.png, fig3_longread_gap.png")
