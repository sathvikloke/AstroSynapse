"""Rebuild the cell-type cohorts with explicit exclusion of tumour tissue, cancer
cell lines and pluripotent/organoid material, and with runs collapsed to distinct
biological samples.

Supersedes the cohort definitions inside 11_classify_srav1m_samples.py and
13_human_psi.py.  Three defects in those definitions are corrected here:

  1. `astrocyt` matched the substring inside "astrocytoma", so glioma and
     astrocytoma libraries entered the astrocyte cohort.  307 of 1,340 human
     astrocyte matches came in this way.
  2. `\bMBP\b` was intended as myelin basic protein but also matches "MBP" used
     as megabase-pairs in read-length and assembly descriptions.  749 of 1,383
     human oligodendrocyte matches came in only via that token, and every one of
     them also carried bp/kbp/Mbp units.
  3. Nothing excluded cancer cell lines, tumour tissue, iPSC/ESC derivatives or
     organoids, so 58% of the human astrocyte cohort and 80% of the human neuron
     cohort were one of those.

Runs are also collapsed to `sample_acc`, because a single biological sample
contributing many runs was previously counted many times.

Usage:  python3 -I 19_curate_cohorts.py <samples.tsv> <mouse|human>
"""
import csv, sys, re, json, os
from collections import defaultdict

csv.field_size_limit(sys.maxsize)
OUT = "results"

SAMPLE_FIELDS = ["sample_title", "sample_attributes", "sample_description",
                 "sample_name", "experiment_title", "library_name",
                 "design_description"]

# Cell-type patterns.  `astrocyt` is guarded with a negative lookahead so that
# "astrocytoma" no longer matches, and bare MBP has been removed from the
# oligodendrocyte pattern entirely -- PLP/MOG/oligodendrocyt are specific, MBP
# is not.
CTYPE = [
    ("astrocyte", r"astrocyt(?!oma)|\bGLAST\b|\bACSA\b|aldh1l1"),
    ("neuron",    r"\bneuron(?!al tumou?r)|neuronal|\bNeuN\b|rbfox3|camk2a|\bGAD(1|2|67|65)\b"),
    ("microglia", r"microglia|\bCX3CR1\b|\bIba1\b|tmem119"),
    ("oligo",     r"oligodendrocyt(?!oma)|\bPLP1?\b|\bMOG\b"),
    ("opc",       r"\bOPC\b|oligodendrocyte precursor|\bPDGFRA\b|\bNG2\b|\bCSPG4\b"),
    ("endothel",  r"endothelial|\bCD31\b|pecam"),
]

PURE = re.compile(r"immunopan|\bFACS\b|sorted|purif|isolat|panning|MACS|magnetic bead|"
                  r"\bACSA-?2\b|ribotag|\bTRAP\b|cultur", re.I)
BULK = re.compile(r"whole brain|whole-brain|homogenat|total brain|bulk tissue", re.I)

# Exclusions.  Each is reported separately so the cost of every filter is visible.
EXCL = [
    ("tumour", re.compile(
        r"tumou?r|carcinoma|glioma|glioblastoma|astrocytoma|oligodendroglioma|"
        r"neuroblastoma|medulloblastoma|\bcancer\b|melanoma|metasta|sarcoma|"
        r"leukemia|leukaemia|lymphoma|\bGBM\b|malignan|neoplas", re.I)),
    # "cell_line" with an underscore is a BioSample attribute key and is how
    # SRA records a line most often; matching only "cell line" and "cell-line"
    # let four glioma-line runs from SRP188177 into the human cohort.
    ("cell_line", re.compile(
        r"cell[ _-]line|\bCCLE\b|\bU-?251\b|\bU-?373\b|\bU-?87\b|\bT98G\b|"
        r"\bA172\b|\bDKMG\b|\bSH-?SY5Y\b|\bHEK ?293\b|\bHeLa\b|immortali", re.I)),
    ("pluripotent", re.compile(
        r"\biPSC?s?\b|\biPS cells?\b|induced pluripotent|embryonic stem|\bESC\b|"
        r"organoid|spheroid|neur(al|onal) stem cell|\bNSCs?\b|neurosphere", re.I)),
]

def main(path, label):
    kept = {}                       # rail_id -> record
    per_cell_runs = defaultdict(set)
    rejected = defaultdict(lambda: defaultdict(int))
    n = 0
    with open(path, newline="", errors="replace") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        try:
            for r in rd:
                n += 1
                txt = " | ".join((r.get(f) or "") for f in SAMPLE_FIELDS)
                if not txt.strip():
                    continue
                hits = [c for c, p in CTYPE if re.search(p, txt, re.I)]
                if len(hits) != 1:
                    continue
                cell = hits[0]
                if BULK.search(txt):
                    rejected[cell]["bulk"] += 1
                    continue
                if not PURE.search(txt):
                    rejected[cell]["not_purified"] += 1
                    continue
                bad = [tag for tag, pat in EXCL if pat.search(txt)]
                if bad:
                    for tag in bad:
                        rejected[cell][tag] += 1
                    # count each excluded run once as well, since a run can match
                    # more than one exclusion and summing the three would
                    # overstate how much material the filters remove
                    rejected[cell]["any"] += 1
                    continue
                try:
                    rid = int(r["rail_id"])
                except (TypeError, ValueError):
                    continue
                kept[rid] = {
                    "cell": cell,
                    "study": r.get("study") or "",
                    "sample_acc": r.get("sample_acc") or f"rail{rid}",
                    "layout": (r.get("library_layout") or "").lower(),
                    "spot_length": r.get("spot_length") or "",
                    "platform": r.get("platform_model") or "",
                }
                per_cell_runs[cell].add(rid)
        except Exception as e:
            print(f"  (stopped at row {n}: {type(e).__name__})")

    # collapse runs to distinct biological samples
    by_sample = defaultdict(list)
    for rid, v in kept.items():
        by_sample[(v["cell"], v["sample_acc"])].append(rid)

    print(f"scanned {n:,} {label} runs; {len(kept):,} runs survive curation")
    print(f"{'cell':<11s} {'runs':>7s} {'samples':>8s} {'studies':>8s}   rejected (tumour/line/pluri/bulk/unpurified)")
    summary = {}
    for cell, _ in CTYPE:
        runs = per_cell_runs[cell]
        samples = {k[1] for k in by_sample if k[0] == cell}
        studies = {kept[r]["study"] for r in runs}
        rj = rejected[cell]
        print(f"{cell:<11s} {len(runs):>7,} {len(samples):>8,} {len(studies):>8,}   "
              f"{rj['tumour']:>5,}/{rj['cell_line']:>5,}/{rj['pluripotent']:>5,}/"
              f"{rj['bulk']:>5,}/{rj['not_purified']:>6,}")
        summary[cell] = {"n_runs": len(runs), "n_samples": len(samples),
                         "n_studies": len(studies), "rejected": dict(rj)}

    os.makedirs(OUT, exist_ok=True)
    dest = os.path.join(OUT, f"19_curated_{label}.json")
    json.dump({"summary": summary,
               "runs": {str(k): v for k, v in kept.items()}},
              open(dest, "w"))
    print(f"wrote {dest}")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
