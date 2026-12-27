"""Emit the paper's LaTeX tables straight from the results JSON, so no number in
the manuscript is transcribed by hand."""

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
import json, os
M = json.load(open("results/14_paper_stats.json"))
H = json.load(open("results/13_human_psi.json"))
os.makedirs("tables", exist_ok=True)

LABEL = {"Nlgn1_A1":("\\emph{Nlgn1}","A1"), "Nlgn1_siteA":("\\emph{Nlgn1}","A2"),
         "Nlgn2_siteA":("\\emph{Nlgn2}","A"), "Nlgn3_siteA":("\\emph{Nlgn3}","A"),
         "Nrxn1_SS4":("\\emph{Nrxn1}","SS4"), "Nrxn2_SS4":("\\emph{Nrxn2}","SS4"),
         "Nrxn3_SS4":("\\emph{Nrxn3}","SS4")}
ORDER = ["Nlgn1_A1","Nlgn1_siteA","Nlgn2_siteA","Nlgn3_siteA",
         "Nrxn1_SS4","Nrxn2_SS4","Nrxn3_SS4"]

def sci(p):
    if p == 0: return "$<10^{-300}$"
    if p > 0.01: return f"{p:.2f}"
    e = 0
    while p < 1: p *= 10; e -= 1
    return f"${p:.1f}\\times10^{{{e}}}$"

# Table 1: the mouse panel
with open("tables/panel_mouse.tex","w") as f:
    for k in ORDER:
        r = M.get(k)
        if not r: continue
        g, site = LABEL[k]
        A, N = r["by_cell"]["astrocyte"], r["by_cell"]["neuron"]
        av = r["astro_vs_neuron"]
        f.write(f"{g} & {site} & {A['psi']:.3f} & {A['median_psi']:.3f} & {A['n_samples']} & "
                f"{N['psi']:.3f} & {N['median_psi']:.3f} & {N['n_samples']} & "
                f"{av['odds_ratio']:.3f} & {sci(av['per_sample_mwu_p'])} \\\\\n")

# Table 2: all cell types, the two Nlgn1 inserts
CELLS = [("astrocyte","Astrocyte"),("neuron","Neuron"),("microglia","Microglia"),
         ("oligo","Oligodendrocyte"),("opc","OPC"),("endothel","Endothelial")]
with open("tables/celltypes_mouse.tex","w") as f:
    for key, lab in CELLS:
        cells = []
        for k in ["Nlgn1_A1","Nlgn1_siteA"]:
            b = M[k]["by_cell"].get(key)
            cells.append(f"{b['psi']:.3f} & {b['n_samples']}" if b else "--- & ---")
        f.write(f"{lab} & " + " & ".join(cells) + " \\\\\n")

# Table 3: human replication beside mouse
with open("tables/human.tex","w") as f:
    for hk, mk, site in [("NLGN1_A1","Nlgn1_A1","A1"),("NLGN1_A2","Nlgn1_siteA","A2")]:
        h, m = H[hk], M[mk]
        hA, hN = h["by_cell"]["astrocyte"], h["by_cell"]["neuron"]
        mA, mN = m["by_cell"]["astrocyte"], m["by_cell"]["neuron"]
        f.write(f"{site} & {mA['psi']:.3f} & {mN['psi']:.3f} & "
                f"{hA['psi']:.3f} & {hN['psi']:.3f} & "
                f"{hA['n_samples']}/{hA['n_studies']} & {hN['n_samples']}/{hN['n_studies']} & "
                f"{h['astro_vs_neuron']['odds_ratio']:.3f} & "
                f"{sci(h['astro_vs_neuron']['p'])} \\\\\n")

# Table 4: within-study paired comparisons
with open("tables/within_study.tex","w") as f:
    for k in ["Nlgn1_A1","Nlgn1_siteA","Nrxn1_SS4"]:
        g, site = LABEL[k]
        for s, d in sorted(M[k]["within_study"].items()):
            f.write(f"{g} {site} & {s} & {d['astro_median']:.3f} & {d['astro_n']} & "
                    f"{d['neuron_median']:.3f} & {d['neuron_n']} \\\\\n")

# A table file must not END with "\\\\": at the file boundary, \\'s lookahead for an
# optional [length] argument spills into the parent file and makes the following
# \bottomrule (a \noalign) "misplaced". Closing the rule here avoids that.
for t in ["panel_mouse","celltypes_mouse","human","within_study"]:
    with open(f"tables/{t}.tex","a") as f:
        f.write("\\bottomrule\n")

for t in ["panel_mouse","celltypes_mouse","human","within_study"]:
    print(f"--- tables/{t}.tex ---")
    print(open(f"tables/{t}.tex").read())
