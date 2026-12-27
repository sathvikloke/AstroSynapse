"""Human replication: NLGN1 A1/A2 PSI by purified cell type (srav3h)."""
import csv, sys, re, json, os
import numpy as np
from collections import defaultdict
from scipy.stats import fisher_exact
csv.field_size_limit(sys.maxsize)
S="/private/tmp/claude-502/s/197291139343/scratchpad"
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
meta={}
n=0
with open(f"{S}/srav3h_samples.tsv", newline="", errors="replace") as fh:
    rd=csv.DictReader(fh, delimiter="\t")
    try:
        for r in rd:
            n+=1
            txt=" | ".join((r.get(f) or "") for f in SAMPLE_FIELDS)
            if not txt.strip(): continue
            hits=[c for c,p in CTYPE if re.search(p,txt,re.I)]
            if len(hits)!=1 or BULK.search(txt): continue
            try: rid=int(r["rail_id"])
            except: continue
            meta[rid]={"cell":hits[0],"pure":bool(PURE.search(txt)),
                       "study":r.get("study") or r.get("study_acc") or ""}
    except Exception as e:
        print(f"  (stopped reading at row {n}: {type(e).__name__} — partial download)")
print(f"scanned {n:,} human samples; {len(meta):,} single-cell-type matches")
c=defaultdict(int)
for v in meta.values(): c[(v["cell"],v["pure"])]+=1
for cell in ["astrocyte","neuron","microglia","oligo","opc","endothel"]:
    print(f"  {cell:<11s} pure={c[(cell,True)]:>5,}  unmarked={c[(cell,False)]:>5,}")

# A1 and A2 share the donor at 173,605,092 and acceptor at 173,807,679
EV={"NLGN1_A2":{"inc":[156306687,156310404],"skip":[156306693]},
    "NLGN1_A1":{"inc":[156306639,156306749],"skip":[156306693]}}
out={}
for name,ids in EV.items():
    want={i:"inc" for i in ids["inc"]}
    for i in ids["skip"]: want[i]="skip"
    per=defaultdict(lambda:{"inc":0,"skip":0})
    for r in csv.DictReader(open(f"{S}/h_cache/{name}.tsv"),delimiter="\t"):
        sid=int(r["snaptron_id"])
        if sid not in want: continue
        for tok in r["samples"].strip(",").split(","):
            if not tok: continue
            rid,cc=tok.split(":"); per[int(rid)][want[sid]]+=int(cc)
    agg=defaultdict(lambda:{"inc":0,"skip":0}); sp=defaultdict(list); st=defaultdict(set)
    for rid,d in per.items():
        m=meta.get(rid)
        if not m or not m["pure"]: continue
        # two inclusion junctions flank one exon -> halve to compare with one skip path
        inc=d["inc"]/2.0; skip=d["skip"]
        agg[m["cell"]]["inc"]+=inc; agg[m["cell"]]["skip"]+=skip
        t=inc+skip
        if t>=10: sp[m["cell"]].append(inc/t); st[m["cell"]].add(m["study"])
    print(f"\n=== {name} (human, hg38) ===")
    row={"by_cell":{}}
    for cell in ["astrocyte","neuron","microglia","oligo","opc","endothel"]:
        v=agg.get(cell)
        if not v: continue
        t=v["inc"]+v["skip"]
        if t<30: continue
        med=float(np.median(sp[cell])) if sp.get(cell) else None
        row["by_cell"][cell]={"inc":v["inc"],"skip":v["skip"],"psi":v["inc"]/t,
                              "n_samples":len(sp.get(cell,[])),"n_studies":len(st.get(cell,[]))}
        ms=f"{med:.3f}" if med is not None else "  -  "
        print(f"  {cell:<10s} inc={v['inc']:>9,.0f} skip={v['skip']:>9,.0f} PSI={v['inc']/t:.4f}"
              f"  median={ms}  n={len(sp.get(cell,[]))} samples / {len(st.get(cell,[]))} studies")
    if "astrocyte" in row["by_cell"] and "neuron" in row["by_cell"]:
        A,N=row["by_cell"]["astrocyte"],row["by_cell"]["neuron"]
        orr,p=fisher_exact([[round(A["inc"]),round(A["skip"])],[round(N["inc"]),round(N["skip"])]])
        row["astro_vs_neuron"]={"odds_ratio":orr,"p":p}
        print(f"  >> astrocyte vs neuron: OR={orr:.4f}, p={p:.3e}")
    out[name]=row
json.dump(out,open("results/13_human_psi.json","w"),indent=1)
print("\nwrote results/13_human_psi.json")
