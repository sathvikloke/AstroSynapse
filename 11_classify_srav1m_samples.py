"""Classify srav1m samples by purified CNS cell type, from SAMPLE-level metadata only.

Study-level text ("a study about astrocytes") must not classify a whole-brain
sample, so study_title / study_abstract / study_description are deliberately
excluded from the matched fields.
"""
import csv, sys, re, json
csv.field_size_limit(sys.maxsize)
PATH="/private/tmp/claude-502/s/197291139343/scratchpad/srav1m_samples.tsv"
SAMPLE_FIELDS=["sample_title","sample_attributes","sample_description",
               "sample_name","experiment_title","library_name","design_description"]
CTYPE=[("astrocyte", r"astrocyt|\bGLAST\b|\bACSA\b|aldh1l1"),
       ("neuron",    r"\bneuron|neuronal|\bNeuN\b|rbfox3|camk2a|\bGAD(1|2|67|65)\b"),
       ("microglia", r"microglia|\bCX3CR1\b|\bIba1\b|tmem119"),
       ("oligo",     r"oligodendrocyt|\bMBP\b|\bPLP1?\b|\bMOG\b"),
       ("opc",       r"\bOPC\b|oligodendrocyte precursor|\bPDGFRA\b|\bNG2\b|\bCSPG4\b"),
       ("endothel",  r"endothelial|\bCD31\b|pecam")]
PURE=re.compile(r"immunopan|\bFACS\b|sorted|purif|isolat|panning|MACS|magnetic bead|"
                r"\bACSA-?2\b|ribotag|\bTRAP\b|cultur", re.I)
BULK=re.compile(r"whole brain|whole-brain|homogenat|total brain|bulk tissue", re.I)
out=[]
n=0
with open(PATH, newline="") as fh:
    rd=csv.DictReader(fh, delimiter="\t")
    for r in rd:
        n+=1
        txt=" | ".join((r.get(f) or "") for f in SAMPLE_FIELDS)
        if not txt.strip(): continue
        hits=[c for c,pat in CTYPE if re.search(pat, txt, re.I)]
        if len(hits)!=1: continue              # ambiguous or none -> skip
        if BULK.search(txt): continue
        pure = bool(PURE.search(txt))
        try: rid=int(r["rail_id"])
        except: continue
        out.append({"rail_id":rid,"cell":hits[0],"pure":pure,
                    "study":r.get("study") or r.get("study_acc") or "",
                    "title":(r.get("sample_title") or "")[:90]})
print(f"scanned {n:,} samples; {len(out):,} single-cell-type matches", flush=True)
json.dump(out, open("/private/tmp/claude-502/s/197291139343/scratchpad/celltype_samples.json","w"))
from collections import Counter
print("\nby cell type (pure = purification keyword present):")
c1=Counter((o["cell"],o["pure"]) for o in out)
for cell in ["astrocyte","neuron","microglia","oligo","opc","endothel"]:
    print(f"  {cell:<11s} pure={c1.get((cell,True),0):>6,}   unmarked={c1.get((cell,False),0):>6,}")
