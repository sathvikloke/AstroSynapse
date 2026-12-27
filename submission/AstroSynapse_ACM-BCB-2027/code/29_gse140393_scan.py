"""Quantify the six NLGN1 A-site junctions in GSE140393 directly from reads.

GSE140393 (SRP229967) is past the srav3h snapshot -- see 28_index_horizon.py --
so Snaptron cannot supply its junction counts. This script gets them without an
aligner: for each of the six junctions it builds the 2*K-mer that a spliced read
must contain (K bases of the upstream exon followed by K of the downstream one),
and counts reads containing it. The flanks come from GRCh38 and are embedded
below; all six junctions carry canonical GT..AG motifs, verified at the UCSC
hg38 API, so the construction is unambiguous.

Why this is a fair comparison across junctions: a 50 bp read spanning a junction
is counted only with at least K bases on each side, so 2*(50-K)-1 - 2*(K-1) of
the 49 possible offsets qualify -- the same fraction for every junction, so the
detection loss cancels in any ratio and in Psi.

The six runs are three matched pairs: NEUN+ neurons and PAX6+ astrocytes from
the same temporal neocortex of one donor. That is the within-donor human
control the archive does not contain.

Downloads resume through dropped connections, each file is checked against the
byte count ENA reports and for gzip integrity before it is scanned, and each is
deleted once scanned, so peak disk is one file (~3.4 GB).

Usage:  python3 -I 29_gse140393_scan.py [workdir]
Resumable: already-scanned runs are skipped on a re-run.
"""
import json, os, re, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))

def _find(rel):
    for base in (os.getcwd(), HERE, os.path.dirname(HERE)):
        p = os.path.join(base, rel)
        if os.path.exists(p):
            return p
    return os.path.join(HERE, rel)

WORK = sys.argv[1] if len(sys.argv) > 1 else \
    "/private/tmp/claude-502/s/197291139343/scratchpad/gse140393_dl"
OUT = _find("results")
STATE = os.path.join(OUT, "29_gse140393.json")
K = 15

FLANK = {  # GRCh38 chr3, 50 bp ending at / starting at the named coordinate
 "donor_173605091": "CCAGAGCGAAGACTGCCTATATTTAAATATATATGTCCCGACTGAGGATG",
 "donor_173605593": "ATCCAAGGAATGTGCCAGAAAGCCCGGCAAGAAAATATGTAGAAAAGGAG",
 "donor_173800352": "AAAGAAACAGACAGATGATTTAGGTGATAATGACGGTGCTGAAGATGAAG",
 "acc_173605534":   "TAAAAAGAATATCCAAGGAATGTGCCAGAAAGCCCGGCAAGAAAATATGT",
 "acc_173800293":   "GTCCCCTTACAAAGAAACAGACAGATGATTTAGGTGATAATGACGGTGCT",
 "acc_173807680":   "ATATTCGGGACAGTGGGGGTCCCAAACCAGTGATGGTGTATATCCATGGT",
}
JUNC = {  # junction -> (intron start, intron end), 1-based inclusive
 "J_cA1": (173605092, 173605533), "J_A1c":  (173605594, 173807679),
 "J_A1A2": (173605594, 173800292), "J_cA2": (173605092, 173800292),
 "J_A2c": (173800353, 173807679), "J_cc":   (173605092, 173807679),
}
ORDER = ["J_cA1", "J_A1c", "J_A1A2", "J_cA2", "J_A2c", "J_cc"]
SAMPLES = {  # run -> (GSM, cell type, donor)
 "SRR10446596": ("GSM4160556", "neuron",    "10662"),
 "SRR10446598": ("GSM4160558", "astrocyte", "10662"),
 "SRR10446599": ("GSM4160559", "neuron",    "10355"),
 "SRR10446601": ("GSM4160561", "astrocyte", "10355"),
 "SRR10446602": ("GSM4160562", "neuron",    "10997"),
 "SRR10446604": ("GSM4160564", "astrocyte", "10997"),
}

def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

def build_probes():
    probes, meta = [], {}
    for name, (s, e) in JUNC.items():
        p = FLANK[f"donor_{s-1}"][-K:] + FLANK[f"acc_{e+1}"][:K]
        assert len(p) == 2 * K
        for seq in (p, rc(p)):
            if seq in meta:
                raise SystemExit(f"probe collision at {name}")
            probes.append(seq)
            meta[seq] = name
    return probes, meta

def ena_files():
    """run -> [(url, expected_bytes), ...] for both mates."""
    url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP229967"
           "&result=read_run&fields=run_accession,fastq_ftp,fastq_bytes&format=tsv")
    txt = subprocess.run(["curl", "-s", "--max-time", "120", url],
                         capture_output=True, text=True, check=True).stdout
    out = {}
    for line in txt.splitlines()[1:]:
        f = line.split("\t")
        if len(f) < 3 or f[0] not in SAMPLES:
            continue
        urls = [u if u.startswith("http") else "https://" + u for u in f[1].split(";")]
        sizes = [int(b) for b in f[2].split(";")]
        out[f[0]] = list(zip(urls, sizes))
    return out

def fetch(url, path, expect, log):
    """Resume until the local file matches the byte count ENA reports."""
    stall = 0
    for attempt in range(1, 4001):
        have = os.path.getsize(path) if os.path.exists(path) else 0
        if have >= expect:
            return have == expect
        subprocess.run(["curl", "-s", "--max-time", "600", "--retry", "5",
                        "--retry-all-errors", "--retry-delay", "2",
                        "-C", "-", url, "-o", path],
                       capture_output=True)
        now = os.path.getsize(path) if os.path.exists(path) else 0
        if now <= have:
            stall += 1
            if stall > 60:
                log(f"    giving up after 60 stalled attempts at {now:,}/{expect:,}")
                return False
            time.sleep(min(30, 2 * stall))
        else:
            stall = 0
            if attempt % 20 == 0:
                log(f"    {now:,}/{expect:,} bytes ({100*now/expect:.1f}%)")
    return False

def scan(path, probes_file, log):
    """Decompress and count probe hits. Returns (counts, reads) or None."""
    integrity = subprocess.run(f"gzip -t {path!r}", shell=True, capture_output=True)
    if integrity.returncode != 0:
        log("    FAILED gzip integrity check")
        return None
    cmd = (f"gzip -dc {path!r} | awk 'NR%4==2' | tee >(wc -l >&3) "
           f"| grep -F -o -f {probes_file!r} | sort | uniq -c")
    r = subprocess.run(["bash", "-c", f"exec 3>{path!r}.nreads; {cmd}"],
                       capture_output=True, text=True)
    if r.returncode not in (0, 1):
        log(f"    scan failed rc={r.returncode}: {r.stderr[:200]}")
        return None
    hits = {}
    for line in r.stdout.splitlines():
        parts = line.split()
        if len(parts) == 2:
            hits[parts[1]] = int(parts[0])
    try:
        reads = int(open(f"{path}.nreads").read().strip())
    except Exception:
        reads = 0
    os.remove(f"{path}.nreads")
    return hits, reads

def main():
    os.makedirs(WORK, exist_ok=True)
    os.makedirs(OUT, exist_ok=True)
    probes, meta = build_probes()
    probes_file = os.path.join(WORK, "probes.txt")
    open(probes_file, "w").write("\n".join(probes) + "\n")

    logf = open(os.path.join(WORK, "scan.log"), "a", buffering=1)
    def log(m):
        line = f"[{time.strftime('%H:%M:%S')}] {m}"
        print(line, flush=True)
        logf.write(line + "\n")

    state = json.load(open(STATE)) if os.path.exists(STATE) else {
        "K": K, "read_length": 50, "runs": {},
        "note": "counts are reads containing a junction-spanning 30-mer, both strands",
    }
    files = ena_files()
    log(f"{len(files)} runs to fetch, {len(probes)} probes, K={K}")

    for run in sorted(SAMPLES):
        if run in state["runs"] and state["runs"][run].get("complete"):
            log(f"{run}: already done, skipping")
            continue
        gsm, cell, donor = SAMPLES[run]
        counts = dict.fromkeys(ORDER, 0)
        reads = 0
        okall = True
        for url, expect in files.get(run, []):
            path = os.path.join(WORK, os.path.basename(url))
            log(f"{run} ({cell}, donor {donor}) <- {os.path.basename(url)} "
                f"{expect/1e9:.2f} GB")
            if not fetch(url, path, expect, log):
                log("    incomplete, abandoning this run")
                okall = False
                break
            res = scan(path, probes_file, log)
            if res is None:
                okall = False
                os.remove(path)
                break
            hits, n = res
            for probe, c in hits.items():
                counts[meta[probe]] += c
            reads += n
            os.remove(path)
            log(f"    scanned {n:,} reads; running totals "
                + " ".join(f"{k}={counts[k]}" for k in ORDER))
        state["runs"][run] = {"gsm": gsm, "cell": cell, "donor": donor,
                              "counts": counts, "reads": reads, "complete": okall}
        json.dump(state, open(STATE, "w"), indent=1)
        log(f"{run}: {'done' if okall else 'INCOMPLETE'}  {counts}")

    log("all runs attempted; wrote " + STATE)

if __name__ == "__main__":
    main()
