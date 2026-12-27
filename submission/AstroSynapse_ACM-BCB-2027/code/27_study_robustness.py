"""Is the contrast driven by any single study, genotype or treatment arm?

Two of the studies an external audit flagged -- SRP066489 (LPS versus vehicle)
and SRP066728 (PS2APP versus non-transgenic, two ages) -- are not contaminated.
They are well-labelled sorted-cell studies that happen to contain more than one
condition, and between them they supply a large share of the mouse astrocyte
cohort.  The question they raise is not whether to exclude them but whether the
result depends on them, so this script answers that directly:

  1. leave-one-study-out: drop each contributing study in turn and re-test;
  2. within-study: restrict to studies that purified BOTH cell types under one
     protocol, which removes every between-study confound at once;
  3. condition split: for the two flagged studies, split on the metadata field
     that distinguishes their arms and report each arm separately.

Usage:  python3 -I 27_study_robustness.py
"""
import csv, sys, json, os, re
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
FLOOR = 10

def joint(c):
    x, _ = nnls(DESIGN, np.array([float(c[k]) for k in ORDER]))
    t = x.sum()
    return (None, None) if t <= 0 else (float((x[1] + x[3]) / t),
                                        float((x[2] + x[3]) / t))

def load(species):
    cfg = JUNC[species]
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
    info = {}
    for rid, c in per.items():
        m = meta.get(rid)
        if not m:
            continue
        key = (m["cell"], m["sample_acc"])
        for k in ORDER:
            bysample[key][k] += c[k]
        info[key] = m
    return [(info[k]["cell"], info[k]["study"], c)
            for k, c in bysample.items() if sum(c.values()) >= FLOOR]

def test(rows, site=0):
    vals = defaultdict(list)
    for cell, study, c in rows:
        v = joint(c)[site]
        if v is not None:
            vals[cell].append(v)
    a, n = vals["astrocyte"], vals["neuron"]
    if len(a) < 3 or len(n) < 3:
        return None
    p = float(mannwhitneyu(a, n, alternative="two-sided")[1])
    return {"n_astro": len(a), "n_neuron": len(n), "p": p,
            "median_astro": float(np.median(a)), "median_neuron": float(np.median(n))}

def main():
    out = {}
    for species in ("mouse", "human"):
        rows = load(species)
        print(f"\n=== {species} ===")
        base = test(rows)
        print(f"  all studies: astro {base['median_astro']:.4f} (n={base['n_astro']}) "
              f"vs neuron {base['median_neuron']:.4f} (n={base['n_neuron']})  "
              f"p={base['p']:.2e}")

        studies = sorted({s for _, s, _ in rows})
        print(f"\n  leave-one-study-out over {len(studies)} studies")
        worst, loo = None, []
        for st in studies:
            r = test([x for x in rows if x[1] != st])
            if not r:
                continue
            loo.append({"dropped": st, **r})
            if worst is None or r["p"] > worst["p"]:
                worst = {"dropped": st, **r}
        print(f"    worst case: dropping {worst['dropped']} gives p={worst['p']:.2e} "
              f"(astro n={worst['n_astro']}, neuron n={worst['n_neuron']})")
        nsig = sum(1 for r in loo if r["p"] < 0.05)
        print(f"    {nsig}/{len(loo)} leave-one-out tests remain significant at p<0.05")

        bystudy = defaultdict(set)
        for cell, st, _ in rows:
            bystudy[st].add(cell)
        both = [st for st, cs in bystudy.items()
                if "astrocyte" in cs and "neuron" in cs]
        print(f"\n  within-study (both cell types, one protocol): {len(both)} studies")
        ws = []
        for st in sorted(both):
            r = test([x for x in rows if x[1] == st])
            if not r:
                continue
            ws.append({"study": st, **r})
            print(f"    {st}: astro {r['median_astro']:.4f} (n={r['n_astro']}) vs "
                  f"neuron {r['median_neuron']:.4f} (n={r['n_neuron']})  p={r['p']:.2e}")
        out[species] = {"all": base, "leave_one_out": loo,
                        "worst_leave_one_out": worst,
                        "n_loo_significant": nsig, "n_loo": len(loo),
                        "within_study": ws}

    # condition split for the two flagged mouse studies
    print("\n=== condition split, flagged mouse studies ===")
    FIELDS = ["sample_title", "sample_attributes", "sample_description",
              "sample_name", "experiment_title", "library_name", "design_description"]
    arms = {"SRP066489": [("lps", r"treatment;;lps"), ("vehicle", r"treatment;;vehicle")],
            "SRP066728": [("PS2APP", r"genotype;;PS2APP"), ("non-Tg", r"genotype;;non-Tg")]}
    txt_of = {}
    with open(f"{S}/srav1m_samples.tsv", newline="", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if (r.get("study") or "") in arms:
                try:
                    txt_of[int(r["rail_id"])] = " | ".join((r.get(f) or "") for f in FIELDS)
                except (TypeError, ValueError):
                    pass
    meta = {int(k): v for k, v in
            json.load(open(f"{OUT}/19_curated_mouse.json"))["runs"].items()}
    cfg = JUNC["mouse"]; want = {v: k for k, v in cfg["J"].items()}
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
    split = {}
    for study, conds in arms.items():
        for label, pat in conds:
            agg = defaultdict(lambda: dict.fromkeys(ORDER, 0))
            for rid, c in per.items():
                m = meta.get(rid)
                if not m or m["study"] != study:
                    continue
                if not re.search(pat, txt_of.get(rid, ""), re.I):
                    continue
                key = (m["cell"], m["sample_acc"])
                for k in ORDER:
                    agg[key][k] += c[k]
            rows = [(k[0], study, c) for k, c in agg.items()
                    if sum(c.values()) >= FLOOR]
            r = test(rows)
            split[f"{study}/{label}"] = r
            if r:
                print(f"  {study} {label:<8s}: astro {r['median_astro']:.4f} "
                      f"(n={r['n_astro']}) vs neuron {r['median_neuron']:.4f} "
                      f"(n={r['n_neuron']})  p={r['p']:.2e}")
            else:
                print(f"  {study} {label:<8s}: too few samples to test")
    out["condition_split"] = split
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(f"{OUT}/27_study_robustness.json", "w"), indent=1)
    print(f"\nwrote {OUT}/27_study_robustness.json")

if __name__ == "__main__":
    main()
