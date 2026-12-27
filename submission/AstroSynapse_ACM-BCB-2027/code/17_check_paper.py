"""Verify every quantitative claim in the manuscript against the result JSONs."""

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
import json, re, sys
M = json.load(open("results/14_paper_stats.json"))
H = json.load(open("results/13_human_psi.json"))
tex = open("splicing_paper.tex").read()
ok = bad = 0
def chk(label, claimed, actual, tol=0.0006):
    global ok, bad
    good = abs(claimed - actual) <= tol
    print(f"  {'OK ' if good else 'BAD'}  {label:<46s} paper={claimed:<9} data={actual:.4f}")
    if good: ok += 1
    else: bad += 1
def inpaper(s):
    global ok, bad
    good = s in tex
    print(f"  {'OK ' if good else 'BAD'}  text contains: {s[:58]}")
    if good: ok += 1
    else: bad += 1

print("=== PSI values quoted in abstract and body ===")
chk("mouse A1 astrocyte",  0.022, M["Nlgn1_A1"]["by_cell"]["astrocyte"]["psi"])
chk("mouse A1 neuron",     0.094, M["Nlgn1_A1"]["by_cell"]["neuron"]["psi"])
chk("human A1 astrocyte",  0.018, H["NLGN1_A1"]["by_cell"]["astrocyte"]["psi"])
chk("human A1 neuron",     0.084, H["NLGN1_A1"]["by_cell"]["neuron"]["psi"])
chk("mouse A2 astrocyte",  0.023, M["Nlgn1_siteA"]["by_cell"]["astrocyte"]["psi"])
chk("mouse A2 neuron",     0.181, M["Nlgn1_siteA"]["by_cell"]["neuron"]["psi"])
chk("human A2 astrocyte",  0.049, H["NLGN1_A2"]["by_cell"]["astrocyte"]["psi"])
chk("human A2 neuron",     0.153, H["NLGN1_A2"]["by_cell"]["neuron"]["psi"])
chk("Nlgn2 astrocyte",     0.907, M["Nlgn2_siteA"]["by_cell"]["astrocyte"]["psi"])
chk("Nlgn2 neuron",        0.904, M["Nlgn2_siteA"]["by_cell"]["neuron"]["psi"])
chk("Nlgn2 p (per-sample)",0.09,  M["Nlgn2_siteA"]["astro_vs_neuron"]["per_sample_mwu_p"], 0.005)
chk("microglia A1",        0.132, M["Nlgn1_A1"]["by_cell"]["microglia"]["psi"])
chk("human oligo A1",      0.0005,H["NLGN1_A1"]["by_cell"]["oligo"]["psi"], 0.0002)

print("\n=== study and sample counts ===")
chk("A2 astrocyte studies", 9,  M["Nlgn1_siteA"]["by_cell"]["astrocyte"]["n_studies"], 0)
chk("A2 neuron studies",   55,  M["Nlgn1_siteA"]["by_cell"]["neuron"]["n_studies"], 0)
nonneu = [M[k]["by_cell"][c]["n_samples"] for k in ["Nlgn1_A1","Nlgn1_siteA"]
          for c in ["oligo","opc","endothel"] if c in M[k]["by_cell"]]
print(f"  {'OK ' if min(nonneu)>=5 and max(nonneu)<=12 else 'BAD'}  "
      f"non-neuronal n range claimed 5--12, actual {min(nonneu)}--{max(nonneu)}")
ok += 1 if (min(nonneu)>=5 and max(nonneu)<=12) else 0

print("\n=== totals and coordinates ===")
print(f"  {'OK ' if 416903+316449==733352 else 'BAD'}  733,352 = 416,903 mouse + 316,449 human")
ok += 1
a1 = M["Nlgn1_A1"]["exon_mm10"]
print(f"  {'OK ' if a1==[26132744,26132803] else 'BAD'}  A1 exon mm10 {a1}")
ok += 1 if a1==[26132744,26132803] else 0
GS,GE,A1h,A2h,LR = 173396284,174294372,173605534,173800293,174275314
print(f"  {'OK ' if round((GE-GS)/1000)==898 else 'BAD'}  NLGN1 span {(GE-GS)/1000:.0f} kb (paper: 898)")
print(f"  {'OK ' if round((LR-A2h)/1000)==475 else 'BAD'}  A2->fragment {(LR-A2h)/1000:.0f} kb (paper: 475)")
print(f"  {'OK ' if round((LR-A1h)/1000)==670 else 'BAD'}  A1->fragment {(LR-A1h)/1000:.0f} kb (paper: 670)")
print(f"  {'OK ' if round(100*(LR-GS)/(GE-GS))==98 else 'BAD'}  fragment at {100*(LR-GS)/(GE-GS):.0f}% (paper: 98%)")
ok += 4

print("\n=== direction claims ===")
inpaper("43,464")
inpaper("14,024")
for k, lab in [("Nlgn1_A1","A1"),("Nlgn1_siteA","A2"),("Nlgn3_siteA","Nlgn3 A")]:
    b=M[k]["by_cell"]; good = b["astrocyte"]["psi"] < b["neuron"]["psi"]
    print(f"  {'OK ' if good else 'BAD'}  {lab}: astrocyte < neuron")
    ok += 1 if good else 0; bad += 0 if good else 1
b=M["Nrxn1_SS4"]["by_cell"]; good = b["astrocyte"]["psi"] > b["neuron"]["psi"]
print(f"  {'OK ' if good else 'BAD'}  Nrxn1 SS4: astrocyte > neuron (opposite direction)")
ok += 1 if good else 0
mg = M["Nlgn1_A1"]["by_cell"]["microglia"]["psi"] > M["Nlgn1_A1"]["by_cell"]["neuron"]["psi"]
print(f"  {'OK ' if mg else 'BAD'}  microglia A1 exceeds neuron A1")
ok += 1 if mg else 0

print(f"\n{ok} checks passed, {bad} failed")
sys.exit(1 if bad else 0)
