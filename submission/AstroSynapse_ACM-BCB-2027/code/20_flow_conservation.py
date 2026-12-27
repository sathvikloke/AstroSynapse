"""Flow conservation at cassette exons: measure how junction detection depends on
intron length.

Every RNA molecule that splices INTO an internal cassette exon must also splice
OUT of it.  The two flanking inclusion junctions therefore carry the same number
of molecules by construction, and any systematic difference between their read
counts is a property of detection, not of biology.  That makes each cassette exon
a self-contained, paired control: the ratio of its two inclusion-junction counts
isolates detection efficiency with the molecule count divided out.

We enumerate cassette exons directly from the junction graph -- no external exon
annotation -- and regress the log ratio of flanking junction counts on the log
ratio of their intron lengths.

Usage:  python3 -I 20_flow_conservation.py
"""
import csv, sys, glob, os, json, math
import numpy as np
from collections import defaultdict

csv.field_size_limit(sys.maxsize)
PANEL = "/private/tmp/claude-502/s/197291139343/scratchpad/genepanel"
OUT = "results"

MIN_READS   = 50      # per junction, pooled over the compilation
MIN_SAMPLES = 20      # per junction, number of contributing samples
MIN_EXON    = 20      # cassette exon length bounds (bp)
MAX_EXON    = 500
DOMINANCE   = 0.80    # a flanking junction must carry this share of its boundary

def load(path):
    """annotated junctions only, keyed (start,end) -> (reads, samples)"""
    J = {}
    with open(path, newline="", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                s, e = int(r["start"]), int(r["end"])
                cov = int(r["coverage_sum"]); ns = int(r["samples_count"])
            except (TypeError, ValueError, KeyError):
                continue
            if cov < MIN_READS or ns < MIN_SAMPLES:
                continue
            # annotated junctions only: an unannotated junction pair can bracket
            # a 20-500 bp gap by coincidence without being a real cassette exon,
            # and such pairs dominate the tail of the ratio distribution.
            if r.get("annotated") != "1":
                continue
            J[(s, e)] = (cov, ns, r.get("chromosome", ""), r.get("strand", "?"))
    return J

def cassettes(J):
    """Find (left intron, right intron, skipping intron) triplets."""
    by_start = defaultdict(list)       # junctions leaving a given donor coord
    by_end   = defaultdict(list)
    for (s, e) in J:
        by_start[s].append(e)
        by_end[e].append(s)
    out = []
    for (s1, e1), (cov1, ns1, chrom, strand) in J.items():
        # candidate exon starts at e1+1; find a junction starting at exon end+1
        for s2 in sorted(by_start):
            exon_len = s2 - e1 - 1
            if exon_len < MIN_EXON:
                continue
            if exon_len > MAX_EXON:
                break
            for e2 in by_start[s2]:
                if e2 <= e1:
                    continue
                if (s1, e2) not in J:            # need the skipping junction
                    continue
                cov2, ns2, _, _ = J[(s2, e2)]
                covS, nsS, _, _ = J[(s1, e2)]
                # dominance: the left junction must be the main way into e1+1,
                # the right junction the main way out of s2-1
                left_tot  = sum(J[(x, e1)][0] for x in by_end[e1])
                right_tot = sum(J[(s2, x)][0] for x in by_start[s2])
                if cov1 < DOMINANCE * left_tot or cov2 < DOMINANCE * right_tot:
                    continue
                out.append({
                    "chrom": chrom, "strand": strand,
                    "exon": [e1 + 1, s2 - 1], "exon_len": exon_len,
                    "L_left": e1 - s1 + 1, "L_right": e2 - s2 + 1,
                    "L_skip": e2 - s1 + 1,
                    "reads_left": cov1, "reads_right": cov2, "reads_skip": covS,
                    "ns_left": ns1, "ns_right": ns2, "ns_skip": nsS,
                })
    return out

def main():
    allc, seen = [], set()
    for path in sorted(glob.glob(os.path.join(PANEL, "*.tsv"))):
        gene = os.path.basename(path)[:-4]
        J = load(path)
        cs = cassettes(J)
        fresh = []
        for c in cs:
            key = (c["chrom"], tuple(c["exon"]), c["L_left"], c["L_right"])
            if key in seen:
                continue
            seen.add(key); c["gene"] = gene; fresh.append(c)
        allc += fresh
        print(f"  {gene:<10s} {len(J):>6,} junctions -> {len(fresh):>4} new cassette exons")
    print(f"\n{len(allc):,} distinct cassette exons from {len(glob.glob(os.path.join(PANEL,'*.tsv')))} genes")

    D = np.array([math.log2(c["L_left"] / c["L_right"]) for c in allc])
    R = np.array([math.log2(c["reads_left"] / c["reads_right"]) for c in allc])

    # ordinary least squares, R ~ a + b*D
    b, a = np.polyfit(D, R, 1)
    pred = a + b * D
    ss_res = float(np.sum((R - pred) ** 2)); ss_tot = float(np.sum((R - R.mean()) ** 2))
    r2 = 1 - ss_res / ss_tot
    n = len(D)
    se_b = math.sqrt(ss_res / (n - 2) / float(np.sum((D - D.mean()) ** 2)))
    print(f"\nflow-conservation regression  log2(reads_L/reads_R) ~ a + b*log2(L_L/L_R)")
    print(f"  slope b = {b:+.4f} +/- {se_b:.4f}   (t = {b/se_b:+.1f})")
    print(f"  intercept a = {a:+.4f}")
    print(f"  R^2 = {r2:.3f}   n = {n:,}")
    print(f"\n  interpretation: a junction whose intron is 2x longer than its")
    print(f"  partner's is detected with {2**b:.3f}x the reads, all else equal.")

    # stratified view
    print(f"\n  {'|log2 length ratio|':<22s} {'n':>6s} {'median log2 read ratio':>24s}")
    edges = [(0, 0.5), (0.5, 1.5), (1.5, 3), (3, 5), (5, 20)]
    strat = []
    for lo, hi in edges:
        m = (np.abs(D) >= lo) & (np.abs(D) < hi)
        if m.sum() < 5:
            continue
        # sign-align: does the LONGER intron lose reads?
        signed = np.where(D[m] > 0, R[m], -R[m])   # + means longer-intron side has MORE reads
        print(f"  {lo:>5.1f} - {hi:<5.1f}            {int(m.sum()):>6,} {float(np.median(signed)):>24.3f}")
        strat.append({"lo": lo, "hi": hi, "n": int(m.sum()),
                      "median_signed_log2": float(np.median(signed))})

    os.makedirs(OUT, exist_ok=True)
    json.dump({"n_cassettes": n, "slope": float(b), "slope_se": float(se_b),
               "intercept": float(a), "r2": float(r2), "strata": strat,
               "cassettes": allc}, open(f"{OUT}/20_flow_conservation.json", "w"))
    print(f"\nwrote {OUT}/20_flow_conservation.json")

if __name__ == "__main__":
    main()
