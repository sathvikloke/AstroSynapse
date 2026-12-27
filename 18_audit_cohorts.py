"""Audit the cell-type cohorts for misclassification.

Re-derives the cohorts exactly as scripts 11/13 do, then asks of each one:
how much of it is tumour tissue, immortalised lines or iPSC product, and how
much got in through a keyword that means something else in context
("astrocytoma" contains "astrocyt"; "mbp" is also megabase pairs; "isolation"
also describes RNA extraction). Reports per study, since contamination arrives
a study at a time.

usage: python3 -I 18_audit_cohorts.py <samples.tsv> <species-label>
"""
import csv, sys, re, json
from collections import defaultdict, Counter
csv.field_size_limit(sys.maxsize)
TSV, LABEL = sys.argv[1], sys.argv[2]

SAMPLE_FIELDS = ["sample_title","sample_attributes","sample_description",
                 "sample_name","experiment_title","library_name","design_description"]
CTYPE = [("astrocyte", r"astrocyt|\bGLAST\b|\bACSA\b|aldh1l1"),
         ("neuron",    r"\bneuron|neuronal|\bNeuN\b|rbfox3|camk2a|\bGAD(1|2|67|65)\b"),
         ("microglia", r"microglia|\bCX3CR1\b|\bIba1\b|tmem119"),
         ("oligo",     r"oligodendrocyt|\bMBP\b|\bPLP1?\b|\bMOG\b"),
         ("opc",       r"\bOPC\b|oligodendrocyte precursor|\bPDGFRA\b|\bNG2\b|\bCSPG4\b"),
         ("endothel",  r"endothelial|\bCD31\b|pecam")]
PURE = re.compile(r"immunopan|\bFACS\b|sorted|purif|isolat|panning|MACS|magnetic bead|"
                  r"\bACSA-?2\b|ribotag|\bTRAP\b|cultur", re.I)
BULK = re.compile(r"whole brain|whole-brain|homogenat|total brain|bulk tissue", re.I)

# --- what the classifier never looked for -------------------------------
TUMOUR = re.compile(r"tumou?r|carcinoma|glioma|glioblastoma|astrocytoma|"
                    r"oligodendroglioma|neuroblastoma|medulloblastoma|\bcancer\b|"
                    r"melanoma|metasta|sarcoma|leukemia|leukaemia|lymphoma|"
                    r"\bGBM\b|malignan|neoplas", re.I)
LINE   = re.compile(r"cell line|cell-line|\bCCLE\b|\bU-?251\b|\bU-?373\b|\bU-?87\b|"
                    r"\bSH-?SY5Y\b|\bHEK ?293\b|\bHeLa\b|\bT98G\b|\bA172\b|immortali", re.I)
IPSC   = re.compile(r"\biPSC?s?\b|\biPS cells?\b|induced pluripotent|"
                    r"embryonic stem|\bESC\b|organoid|spheroid|differentiat", re.I)
# "mbp" as megabase pairs rather than myelin basic protein
MB     = re.compile(r"\d\s*(mbp|kbp|bp)\b|megabase|\bmbp\b(?!\s*(\+|positive|protein))", re.I)

rows, n = [], 0
with open(TSV, newline="", errors="replace") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        n += 1
        txt = " | ".join((r.get(f) or "") for f in SAMPLE_FIELDS)
        if not txt.strip(): continue
        hits = [c for c, p in CTYPE if re.search(p, txt, re.I)]
        if len(hits) != 1 or BULK.search(txt): continue
        try: rid = int(r["rail_id"])
        except: continue
        cell = hits[0]
        # did it match only because of a word that means something else?
        only_tumour_word = False
        if cell == "astrocyte":
            stripped = re.sub(r"astrocytoma", "X", txt, flags=re.I)
            only_tumour_word = not re.search(CTYPE[0][1], stripped, re.I)
        only_mbp = False
        if cell == "oligo":
            stripped = re.sub(r"\bMBP\b", "X", txt, flags=re.I)
            only_mbp = not re.search(CTYPE[3][1], stripped, re.I)
        rows.append({
            "rail_id": rid, "cell": cell, "pure": bool(PURE.search(txt)),
            "study": r.get("study") or r.get("study_acc") or "",
            "sample": r.get("sample") or r.get("sample_acc") or "",
            "tumour": bool(TUMOUR.search(txt)), "line": bool(LINE.search(txt)),
            "ipsc": bool(IPSC.search(txt)), "only_tumour_word": only_tumour_word,
            "only_mbp": only_mbp, "mb_units": bool(MB.search(txt)),
            "title": (r.get("sample_title") or "")[:70],
        })

print(f"### {LABEL}: scanned {n:,} samples, {len(rows):,} single-cell-type matches\n")
hdr = f"{'cell type':<11s} {'n':>6s} {'tumour':>7s} {'line':>6s} {'iPSC/org':>9s} {'any':>6s}"
print(hdr); print("-" * len(hdr))
for cell in ["astrocyte","neuron","microglia","oligo","opc","endothel"]:
    g = [r for r in rows if r["cell"] == cell]
    if not g: continue
    t = sum(r["tumour"] for r in g); l = sum(r["line"] for r in g)
    i = sum(r["ipsc"] for r in g)
    a = sum(r["tumour"] or r["line"] or r["ipsc"] for r in g)
    pct = lambda x: f"{100*x/len(g):.0f}%"
    print(f"{cell:<11s} {len(g):>6,} {pct(t):>7s} {pct(l):>6s} {pct(i):>9s} {pct(a):>6s}")

for cell in ["astrocyte","oligo","opc"]:
    g = [r for r in rows if r["cell"] == cell]
    if not g: continue
    print(f"\n--- {cell}: studies contributing most, flagged ---")
    by = defaultdict(list)
    for r in g: by[r["study"]].append(r)
    for study, rs in sorted(by.items(), key=lambda kv: -len(kv[1]))[:8]:
        f = sum(r["tumour"] or r["line"] or r["ipsc"] for r in rs)
        mark = "  <-- FLAGGED" if f > len(rs) / 2 else ""
        ex = next((r["title"] for r in rs if r["title"]), "")
        print(f"  {study:<12s} n={len(rs):<5,} flagged={f:<5,}{mark}")
        if ex: print(f"       e.g. {ex}")
    if cell == "astrocyte":
        k = sum(r["only_tumour_word"] for r in g)
        print(f"  matched ONLY via the substring in 'astrocytoma': {k:,} of {len(g):,}")
    if cell == "oligo":
        k = sum(r["only_mbp"] for r in g)
        m = sum(r["only_mbp"] and r["mb_units"] for r in g)
        print(f"  matched ONLY via \\bMBP\\b: {k:,} of {len(g):,}; of those, "
              f"text also uses bp/megabase units: {m:,}")

print("\n--- one sample, many runs? ---")
for cell in ["astrocyte","neuron","oligo"]:
    g = [r for r in rows if r["cell"] == cell and r["sample"]]
    if not g: continue
    c = Counter(r["sample"] for r in g)
    print(f"  {cell:<11s} {len(g):>6,} runs -> {len(c):>6,} distinct sample accessions"
          f"   (largest: {c.most_common(1)[0][1]} runs)")

json.dump(rows, open(f"results/18_audit_{LABEL}.json", "w"))
print(f"\nwrote results/18_audit_{LABEL}.json")
