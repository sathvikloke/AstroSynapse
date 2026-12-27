"""Recompute every statistic the paper reports: pooled PSI, per-sample medians,
study counts, and within-study paired astrocyte/neuron comparisons (mouse)."""
import csv, sys, json, os, glob, re
import numpy as np
from collections import defaultdict
from scipy.stats import fisher_exact, mannwhitneyu
csv.field_size_limit(sys.maxsize)
S     = "/private/tmp/claude-502/s/197291139343/scratchpad"
CACHE = os.path.join(S, "snaptron_cache")
CELLS = ["astrocyte","neuron","microglia","oligo","opc","endothel"]

meta = {r["rail_id"]: r for r in json.load(open(f"{S}/celltype_samples.json"))}

def triplet(path, ex_s, ex_e):
    up, dn, sk = [], [], []
    for r in csv.DictReader(open(path), delimiter="\t"):
        s, e, cov = int(r["start"]), int(r["end"]), int(r["coverage_sum"])
        sid = int(r["snaptron_id"])
        if   e == ex_s - 1:         up.append((cov, s, e, sid))
        elif s == ex_e + 1:         dn.append((cov, s, e, sid))
        elif s < ex_s and e > ex_e: sk.append((cov, s, e, sid))
    if not (up and dn and sk): return None
    up.sort(reverse=True); dn.sort(reverse=True)
    left, right = up[0][1], dn[0][2]
    match = [x for x in sk if x[1] == left and x[2] == right]
    if not match: return None
    return {"inc": [up[0][3], dn[0][3]], "skip": [max(match)[3]]}

def find_cache(ex_s, ex_e):
    """The cache file whose fetched window brackets this exon. Windows are
    normally the exon padded by 9 kb, but A1 was fetched under its own name with
    the exon coordinates themselves, so allow a few bases of slack."""
    best = None
    for p in glob.glob(os.path.join(CACHE, "*.tsv")):
        m = re.search(r"chr[\dXY]+_(\d+)_(\d+)\.tsv$", os.path.basename(p))
        if not m: continue
        lo, hi = int(m.group(1)), int(m.group(2))
        if lo - 5 <= ex_s and ex_e <= hi + 5:
            if best is None or (hi - lo) < best[1]: best = (p, hi - lo)
    return best[0] if best else None

psi = json.load(open("results/12_splice_psi.json"))
out = {}
for name, rec in psi.items():
    ex_s, ex_e = rec["mm10"]
    tp = None
    for pa in (0,1,2,3,-1,-2):
        for pb in (0,1,2,3,-1,-2):
            path = find_cache(ex_s - pa, ex_e + pb)
            if path:
                tp = triplet(path, ex_s - pa, ex_e + pb)
                if tp: break
        if tp: break
    if not tp:
        print(f"  !! {name}: triplet not recovered from cache"); continue
    want = {j:"inc" for j in tp["inc"]}
    for j in tp["skip"]: want[j] = "skip"
    per = defaultdict(lambda: {"inc":0,"skip":0})
    for r in csv.DictReader(open(path), delimiter="\t"):
        sid = int(r["snaptron_id"])
        if sid not in want: continue
        for tok in r["samples"].strip(",").split(","):
            if not tok: continue
            rid, cc = tok.split(":")
            per[int(rid)][want[sid]] += int(cc)
    agg = defaultdict(lambda: {"inc":0.0,"skip":0.0})
    samp = defaultdict(list); studies = defaultdict(set); bystudy = defaultdict(dict)
    for rid, d in per.items():
        m = meta.get(rid)
        if not m or not m.get("pure"): continue
        # a cassette exon is spanned by TWO inclusion junctions but only ONE
        # skipping junction, so inclusion is averaged, not summed. Script 12
        # summed it and therefore overstated every PSI it reported.
        inc = d["inc"] / 2.0; skip = d["skip"]; c = m["cell"]
        agg[c]["inc"] += inc; agg[c]["skip"] += skip
        t = inc + skip
        if t >= 10:
            samp[c].append(inc/t); studies[c].add(m["study"])
            bystudy[m["study"]].setdefault(c, []).append(inc/t)
    row = {"exon_mm10": [ex_s, ex_e], "by_cell": {}}
    for c in CELLS:
        v = agg.get(c)
        if not v or v["inc"]+v["skip"] < 30: continue
        t = v["inc"]+v["skip"]
        row["by_cell"][c] = {"psi": v["inc"]/t, "inc": v["inc"], "skip": v["skip"],
            "n_samples": len(samp.get(c,[])), "n_studies": len(studies.get(c,[])),
            "median_psi": float(np.median(samp[c])) if samp.get(c) else None}
    A, N = row["by_cell"].get("astrocyte"), row["by_cell"].get("neuron")
    if A and N:
        orr, p = fisher_exact([[round(A["inc"]),round(A["skip"])],
                               [round(N["inc"]),round(N["skip"])]])
        row["astro_vs_neuron"] = {"odds_ratio": orr, "p": p}
        if samp["astrocyte"] and samp["neuron"]:
            _, pu = mannwhitneyu(samp["astrocyte"], samp["neuron"], alternative="two-sided")
            row["astro_vs_neuron"]["per_sample_mwu_p"] = float(pu)
    row["within_study"] = {s: {"astro_median": float(np.median(d["astrocyte"])),
          "astro_n": len(d["astrocyte"]), "neuron_median": float(np.median(d["neuron"])),
          "neuron_n": len(d["neuron"])}
        for s, d in bystudy.items() if "astrocyte" in d and "neuron" in d}
    out[name] = row
    print(f"=== {name}  exon mm10 {ex_s:,}-{ex_e:,} ===")
    for c in CELLS:
        b = row["by_cell"].get(c)
        if not b: continue
        md = f"{b['median_psi']:.3f}" if b["median_psi"] is not None else "  -  "
        print(f"  {c:<11s} PSI={b['psi']:.4f} median={md} n={b['n_samples']:>4} studies={b['n_studies']:>2}")
    if "astro_vs_neuron" in row:
        a = row["astro_vs_neuron"]
        extra = f"  per-sample MWU p={a['per_sample_mwu_p']:.2e}" if "per_sample_mwu_p" in a else ""
        print(f"  >> OR={a['odds_ratio']:.4f} p={a['p']:.3e}{extra}")
    for s, d in sorted(row["within_study"].items()):
        print(f"    within {s}: astro {d['astro_median']:.3f} (n={d['astro_n']})"
              f"  neuron {d['neuron_median']:.3f} (n={d['neuron_n']})")
    print()
json.dump(out, open("results/14_paper_stats.json","w"), indent=1)
print("wrote results/14_paper_stats.json")
