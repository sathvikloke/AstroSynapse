"""Emit the replication and leave-one-out tables for the paper."""
import json, glob, os
import pandas as pd

os.makedirs("tables", exist_ok=True)
META = {  # tag -> (display name, region, platform, prep, condition)
 "primary_biccn_m1":    ("BICCN M1 (primary)", "Motor cortex", "10x v3",     "nuclei", "normal"),
 "fad_1_17m":           ("5XFAD",              "Hypothalamus", "10x v3",     "nuclei", "Alzheimer's"),
 "cerebellum_611k":     ("Cerebellum atlas",   "Cerebellum",   "10x v3",     "nuclei", "normal"),
 "brainaging_snrnaseq": ("Brain aging",        "Whole brain",  "10x v3",     "nuclei", "normal"),
 "sci_67k":             ("Spinal cord injury", "Spinal cord",  "10x v2",     "nuclei", "injury"),
 "spinalatlas_53k":     ("Spinal cord atlas",  "Spinal cord",  "Drop-seq",   "nuclei", "normal"),
 "hippocampus_126k":    ("Hippocampus",        "Hippocampus",  "10x v2",     "cells",  "normal"),
 "zeisel_160k":         ("Nervous system",     "CNS",          "10x v1",     "cells",  "normal"),
 "gbm_94k":             ("Glioblastoma",       "Cortex",       "10x v3",     "cells",  "glioblastoma"),
 "smartseq_cortex_hip": ("SMART-seq cortex",   "Cortex/hipp.", "SMART-seq",  "cells",  "normal"),
 "cortex_22k":          ("Cortex taxonomy",    "Cortex",       "SMART-seq",  "cells",  "normal"),
}
rows = []
for f in glob.glob("results/08_*.json"):
    d = json.load(open(f)); t = d["tag"]
    if t not in META or not (d.get("detection") or {}).get("Nlgn1"): continue
    nm, reg, plat, prep, cond = META[t]
    det, rp = d["detection"], (d.get("reactive_population") or {})
    rows.append({"name": nm, "region": reg, "plat": plat, "prep": prep, "cond": cond,
                 "n": d["n_astrocytes"], "depth": d.get("median_counts") or 0,
                 "n1": det["Nlgn1"], "n2": det["Nlgn2"], "n3": det["Nlgn3"],
                 "react": "yes" if rp.get("accepted") else ("--" if not rp else "no"),
                 "order": list(META).index(t)})
df = pd.DataFrame(rows).sort_values(["prep", "order"], ascending=[False, True])

L = [r"\begin{table*}[t]", r"\centering",
     r"\caption{Neuroligin detection across eleven mouse datasets. Depth is the median "
     r"count per astrocyte; SMART-seq values are read counts and are not comparable to "
     r"UMI counts, so they are omitted. ``Reactive'' states whether a reactive-astrocyte "
     r"population met our marker-prevalence criterion. Nlgn1 is near-ubiquitous in every "
     r"single-nucleus dataset and much sparser in whole cells at comparable depth; "
     r"Nlgn2 and Nlgn3 show no such gap.}",
     r"\label{tab:replication}", r"\small",
     r"\begin{tabular}{llllrrrrrl}", r"\toprule",
     r"Dataset & Region & Platform & Condition & Astrocytes & Depth & "
     r"Nlgn1 & Nlgn2 & Nlgn3 & Reactive \\", r"\midrule"]
for prep in ("nuclei", "cells"):
    part = df[df.prep == prep]
    if part.empty: continue
    L.append(r"\multicolumn{10}{l}{\textit{Single " + prep + r"}} \\")
    for _, r in part.iterrows():
        dep = "--" if r.plat == "SMART-seq" else f"{r.depth:,.0f}"
        L.append(f"\\quad {r['name']} & {r.region} & {r.plat} & {r.cond} & "
                 f"{r.n:,} & {dep} & {r.n1:.1f}\\% & {r.n2:.1f}\\% & {r.n3:.1f}\\% & {r.react} \\\\")
L += [r"\bottomrule", r"\end{tabular}", r"\end{table*}"]
open("tables/table3_replication.tex", "w").write("\n".join(L) + "\n")

nr = json.load(open("results/09_nuclear_retention.json"))
K = [r"\begin{table}[t]", r"\centering",
     r"\caption{Leave-one-dataset-out for the nuclear-retention result. Each row drops one "
     r"dataset and repeats the test; values are the percentage of whole-cell-detection-matched "
     r"genes that are more nuclear than the isoform. Nlgn1 stays below 5\% throughout.}",
     r"\label{tab:loo}", r"\small", r"\begin{tabular}{lrrr}", r"\toprule",
     r"Dataset dropped & Nlgn1 & Nlgn2 & Nlgn3 \\", r"\midrule"]
for lab, v in nr["leave_one_out"].items():
    nice = "none" if lab == "(none)" else lab
    K.append(f"{nice} & {v.get('Nlgn1', float('nan')):.1f}\\% & "
             f"{v.get('Nlgn2', float('nan')):.1f}\\% & {v.get('Nlgn3', float('nan')):.1f}\\% \\\\")
K += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
open("tables/table4_leave_one_out.tex", "w").write("\n".join(K) + "\n")

iso = nr["isoforms"]
N = [r"\newcommand{\nucNlgnOne}{" + f"{iso['Nlgn1']['log2']:+.2f}" + "}",
     r"\newcommand{\nucNlgnOnePct}{" + f"{iso['Nlgn1']['pct_matched_more_nuclear']:.1f}" + r"\%}",
     r"\newcommand{\nucNlgnOneNuc}{" + f"{iso['Nlgn1']['nucleus_pct']:.1f}" + r"\%}",
     r"\newcommand{\nucNlgnOneCell}{" + f"{iso['Nlgn1']['cell_pct']:.1f}" + r"\%}",
     r"\newcommand{\nucGenes}{" + f"{nr['n_genes']:,}".replace(",", "{,}") + "}",
     r"\newcommand{\nucMedian}{" + f"{nr['genome_median_log2']:+.2f}" + "}",
     r"\newcommand{\nucWorst}{" + f"{nr['nlgn1_worst_case_pct']:.1f}" + r"\%}"]
open("tables/nuclear_numbers.tex", "w").write("\n".join(N) + "\n")
print(f"wrote tables/table3_replication.tex ({len(df)} datasets)")
print("wrote tables/table4_leave_one_out.tex, tables/nuclear_numbers.tex")
