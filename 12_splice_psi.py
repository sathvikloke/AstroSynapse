"""SUPERSEDED by 21_joint_estimator.py -- kept only for provenance.

Two defects, both of which affected numbers in earlier drafts:

  1. Inclusion counts were summed rather than averaged.  A cassette exon is
     spanned by TWO inclusion junctions and skipped by ONE skipping junction,
     so inclusion must be halved before the ratio is taken.  Summing inflated
     every Psi this script reported by nearly a factor of two.  Fixed below.
  2. More fundamentally, NLGN1 A1 and A2 are adjacent and coupled, so neither
     can be quantified as an independent cassette-exon triplet at all.  That is
     not fixable here; use 21_joint_estimator.py.

Do not use this script for any reported number.
"""
import json, urllib.request, csv, sys, os, time, argparse, subprocess
import numpy as np
from collections import defaultdict
from scipy.stats import fisher_exact
csv.field_size_limit(sys.maxsize)

SCRATCH = "/private/tmp/claude-502/s/197291139343/scratchpad"
CACHE   = os.path.join(SCRATCH, "snaptron_cache")
os.makedirs(CACHE, exist_ok=True)

# peptide inserts located by protein alignment across coding transcripts
TARGETS = [
    ("Nlgn1_siteA", "Nlgn1", "GPLTKKHTDDLGDNDGAEDE"),
    ("Nlgn2_siteA", "Nlgn2", "GPLTKKRDEATLNPPDT"),
    ("Nlgn3_siteA", "Nlgn3", "VKRISKECARKPNKKICRKG"),
    ("Nrxn1_SS4",   "Nrxn1", "GNNDNERLAIARQRIPYRLGRVVDEWLLDK"),
    ("Nrxn2_SS4",   "Nrxn2", "GNFDNERLAIARQRIPYRLGRVVDEWLLDK"),
    ("Nrxn3_SS4",   "Nrxn3", "GNTDNERLQMVKQKIPFKYNRPVEEWLQEK"),
]
CELLS = ["astrocyte", "neuron", "microglia", "oligo", "opc", "endothel"]


def rest(url, accept="application/json", tries=3):
    for k in range(tries):
        try:
            r = urllib.request.Request(url, headers={
                "Content-Type": "application/json", "Accept": accept,
                "User-Agent": "research-script/1.0"})
            d = urllib.request.urlopen(r, timeout=180).read()
            return json.loads(d) if accept == "application/json" else d.decode().strip()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(2 * (k + 1))


def protein_seq(tid):
    """Protein sequence; ask for JSON and read .seq so text/plain quirks can't leak."""
    d = rest(f"https://rest.ensembl.org/sequence/id/{tid}?type=protein")
    return d["seq"] if isinstance(d, dict) else None


def find_insert(gene, pep):
    """Locate pep in whichever coding transcript carries it; return (ENSMUSP, p1, p2)."""
    sym = rest(f"https://rest.ensembl.org/lookup/symbol/mus_musculus/{gene}?expand=1")
    txs = [t for t in sym["Transcript"] if t.get("biotype") == "protein_coding"]
    txs.sort(key=lambda t: -(t["end"] - t["start"]))
    for t in txs:
        try:
            s = protein_seq(t["id"])
        except Exception:
            continue
        if not s:
            continue
        i = s.find(pep)
        if i >= 0:
            d = rest(f"https://rest.ensembl.org/lookup/id/{t['id']}?expand=1")
            tr = d.get("Translation")
            if tr:
                return tr["id"], i + 1, i + len(pep), sym["seq_region_name"], sym["strand"]
        time.sleep(0.2)
    return None


def to_mm10(chrom, s, e, strand):
    d = rest(f"https://rest.ensembl.org/map/mouse/GRCm39/{chrom}:{s}..{e}:{strand}"
             f"/GRCm38?content-type=application/json")
    m = d.get("mappings", [])
    return (m[0]["mapped"]["start"], m[0]["mapped"]["end"]) if m else None


def snaptron(chrom, lo, hi):
    key = os.path.join(CACHE, f"chr{chrom}_{lo}_{hi}.tsv")
    if not os.path.exists(key) or os.path.getsize(key) < 100:
        # curl, not urllib: Snaptron presents a self-signed cert in its chain that
        # Python's bundle rejects while the system store accepts it.
        url = f"https://snaptron.cs.jhu.edu/srav1m/snaptron?regions=chr{chrom}:{lo}-{hi}"
        r = subprocess.run(["curl", "-sS", "--max-time", "600", url, "-o", key],
                           capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(key):
            raise RuntimeError(f"snaptron fetch failed: {r.stderr[:200]}")
    return key


def triplet(path, ex_s, ex_e):
    """Recover the cassette triplet: inclusion junctions must share the flanking
    exon boundaries of the skipping junction, else the event is not a clean cassette."""
    up, dn, sk = [], [], []
    for r in csv.DictReader(open(path), delimiter="\t"):
        s, e, cov = int(r["start"]), int(r["end"]), int(r["coverage_sum"])
        sid = int(r["snaptron_id"])
        if e == ex_s - 1:      up.append((cov, s, e, sid))
        elif s == ex_e + 1:    dn.append((cov, s, e, sid))
        elif s < ex_s and e > ex_e: sk.append((cov, s, e, sid))
    if not (up and dn and sk):
        return None
    up.sort(reverse=True); dn.sort(reverse=True)
    left, right = up[0][1], dn[0][2]
    match = [x for x in sk if x[1] == left and x[2] == right]
    if not match:
        return None
    return {"inc": [up[0][3], dn[0][3]], "skip": [max(match)[3]],
            "coords": (left, ex_s, ex_e, right)}


def counts(path, ids):
    per = defaultdict(lambda: {"inc": 0, "skip": 0})
    inv = {}
    for lab, lst in ids.items():
        for i in lst:
            inv[i] = lab
    for r in csv.DictReader(open(path), delimiter="\t"):
        sid = int(r["snaptron_id"])
        if sid not in inv:
            continue
        lab = inv[sid]
        for tok in r["samples"].strip(",").split(","):
            if not tok:
                continue
            rid, c = tok.split(":")
            per[int(rid)][lab] += int(c)
    return per


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-reads", type=int, default=10)
    ap.add_argument("--out", default="results/12_splice_psi.json")
    a = ap.parse_args()

    meta = {m["rail_id"]: m for m in
            json.load(open(os.path.join(SCRATCH, "celltype_samples.json")))}
    results = {}
    for name, gene, pep in TARGETS:
        print(f"\n=== {name} ({gene}) ===", flush=True)
        loc = find_insert(gene, pep)
        if not loc:
            print("  peptide not found in any coding transcript"); continue
        prot, p1, p2, chrom, strand = loc
        mp = rest(f"https://rest.ensembl.org/map/translation/{prot}/{p1}..{p2}"
                  f"?content-type=application/json").get("mappings", [])
        if not mp:
            print("  protein->genome mapping failed"); continue
        blk = max(mp, key=lambda m: m["end"] - m["start"])   # the cassette exon
        g38 = to_mm10(chrom, blk["start"], blk["end"], strand)
        if not g38:
            print("  liftover failed"); continue
        ex_s, ex_e = g38
        # The CDS block can fall short of the exon at either edge, because the
        # insert's first/last codon may straddle the splice boundary. Try small
        # pads on both ends and keep the first combination giving a clean triplet.
        path = snaptron(chrom, ex_s - 9000, ex_e + 9000)
        tp = None
        for pa in (0, 1, 2, 3):
            for pb in (0, 1, 2, 3):
                tp = triplet(path, ex_s - pa, ex_e + pb)
                if tp:
                    ex_s -= pa; ex_e += pb
                    break
            if tp:
                break
        print(f"  mm10 chr{chrom}:{ex_s:,}-{ex_e:,} ({ex_e-ex_s+1} bp)")
        if not tp:
            print("  no clean cassette triplet; skipping"); continue
        L, s0, e0, R = tp["coords"]
        print(f"  triplet: skip chr{chrom}:{L:,}-{R:,} | inc {L:,}-{s0-1:,} + {e0+1:,}-{R:,}")
        per = counts(path, tp)

        agg = defaultdict(lambda: {"inc": 0, "skip": 0})
        sample_psi = defaultdict(list)
        for rid, d in per.items():
            m = meta.get(rid)
            if not m or not m["pure"]:
                continue
            # two inclusion junctions flank one exon, one skipping junction
            # bridges it, so inclusion is averaged rather than summed
            agg[m["cell"]]["inc"] += d["inc"] / 2.0
            agg[m["cell"]]["skip"] += d["skip"]
            t = d["inc"] + d["skip"]
            if t >= a.min_reads:
                sample_psi[m["cell"]].append(d["inc"] / t)
        row = {"gene": gene, "peptide": pep, "mm10": [ex_s, ex_e], "by_cell": {}}
        for c in CELLS:
            v = agg.get(c)
            if not v:
                continue
            t = v["inc"] + v["skip"]
            if t < 50:
                continue
            sp = sample_psi.get(c, [])
            row["by_cell"][c] = {"inc": v["inc"], "skip": v["skip"], "psi": v["inc"] / t,
                                 "n_samples": len(sp),
                                 "median_sample_psi": float(np.median(sp)) if sp else None}
            print(f"    {c:<10s} inc={v['inc']:>7,} skip={v['skip']:>8,} "
                  f"PSI={v['inc']/t:.4f}  (n={len(sp)} samples)")
        if "astrocyte" in row["by_cell"] and "neuron" in row["by_cell"]:
            A, N = row["by_cell"]["astrocyte"], row["by_cell"]["neuron"]
            orr, p = fisher_exact([[A["inc"], A["skip"]], [N["inc"], N["skip"]]])
            row["astro_vs_neuron"] = {"odds_ratio": orr, "p": p}
            print(f"    >> astrocyte vs neuron: OR={orr:.4f}, p={p:.3e}")
        results[name] = row

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(results, open(a.out, "w"), indent=1)
    print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
