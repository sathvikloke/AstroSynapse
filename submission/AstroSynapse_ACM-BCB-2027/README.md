# Coupled Exons, Contaminated Cohorts and Insufficient Depth

ACM-BCB 2027, Research Track. Submission package.

## Contents

```
splicing_paper.pdf        the manuscript, 10 pages (ACM-BCB allows 8-10)
source/                   LaTeX source; builds the PDF above
  splicing_paper.tex      acmart sigconf, anonymised
  splicing_refs.bib       13 references, each verified at source
  tables/                 8 generated tables, \input by the manuscript
  figures/                6 generated figures
code/                     the analysis, 11 scripts
results/                  9 JSON result files the scripts emit
```

## Building

```
cd source && tectonic -X compile splicing_paper.tex --outdir .
```

Rebuilding from `source/` gives a PDF whose content streams are identical to
`splicing_paper.pdf` (69 of 71 decompressed streams match exactly; the two that
differ are the cross-reference table and the PDF's randomly generated document
ID).

## Reproducing the numbers

`code/` regenerates every table and figure from the JSON in `results/`:

```
cd code
python3 -I 26_make_tables.py        # the 8 tables
python3 -I 25_make_figures.py       # the 6 figures
python3 -I 22_simulate.py           # the synthetic-mixture study, self-contained
python3 -I 17_check_paper.py        # 86 assertions tying the prose to the JSON
```

`17_check_paper.py` is the one to run first. It asserts that every number in the
manuscript matches the result files, and that eight claims falsified during
revision are absent from the text. It should print `86 passed, 0 failed`.

Needs numpy, scipy and matplotlib. Scripts locate `results/` relative to
themselves, so they run from any directory.

The remaining scripts (`19`-`21`, `23`, `24`, `27`, `28`) recompute the results from
Snaptron junction tables and SRA metadata, which are too large to package
(~3 GB). Each script's docstring gives the exact queries. Nothing in the
analysis aligns reads; it is entirely a reanalysis of the public Snaptron
`srav1m` and `srav3h` compilations.

## What this paper claims, and does not

The mouse NLGN1 A1 cell-type result is **not new**. Oku et al. (2020, eLife
9:e58668) reported it from single-cell data, and we cite them for it. We
reproduce it. The contributions here are the pipeline audit, the coupled
six-junction estimator, the cohort curation, the depth analysis, and the human
replication plus the A2 insert by cell type.
