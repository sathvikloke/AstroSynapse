# Coupled Exons, Contaminated Cohorts and Insufficient Depth

ACM-BCB 2027 Research Track submission package.

`splicing_paper.pdf` — 9 pages, acmart `sigconf`, double-blind (`anonymous` +
`\blindtrue`). The call requires 8–10 pages including references.

## Layout

```
splicing_paper.pdf     the manuscript
source/                splicing_paper.tex, splicing_refs.bib, figures/, tables/
code/                  the analysis, scripts 17 and 19-26
results/               the JSON every number is read from
```

Build: `tectonic -X compile source/splicing_paper.tex`. Everything the build
needs is inside `source/`.

## What the paper claims

Three routine choices in archive-scale junction reanalysis — how cell-type
cohorts are drawn from sample metadata, how Ψ is computed when cassette exons
are adjacent, and what depth counts as sufficient — each move the answer by more
than the biological effect, and two of the three move it in opposite directions.
NLGN1 splice site A is the worked case.

After all three corrections the biological contrast survives: astrocytes include
both A-site inserts several-fold less often than neurons, in mouse (Ψ_A1 0.029
vs 0.091) and human (0.007 vs 0.106).

## Precedence

**The mouse A1 result is not new.** Oku et al. 2020 (doi:10.7554/eLife.58668)
reported from GSE115746 that A1 "was essentially absent from NLGN1 in astrocytes
and oligodendrocyte precursor cells", and their Methods describe the same
six-junction least-squares estimator we adopt. The paper says so in
§1.2 and §5.2. New here: the quantification of what each pipeline decision
costs, the simulation characterisation, the depth analysis, the human cohort,
and A2 by cell type.

## Reproducing

```bash
python3 -I code/19_curate_cohorts.py <srav1m_samples.tsv> mouse
python3 -I code/19_curate_cohorts.py <srav3h_samples.tsv> human
python3 -I code/20_flow_conservation.py      # needs the gene-panel TSVs
python3 -I code/21_joint_estimator.py        # needs the metadata TSVs
python3 -I code/22_simulate.py               # self-contained
python3 -I code/23_depth_floor.py
python3 -I code/24_coverage_confound.py
python3 -I code/25_make_figures.py
python3 -I code/26_make_tables.py
python3 -I code/17_check_paper.py            # 61 assertions, must print 0 failed
```

Scripts 19, 21, 23 and 24 need the Snaptron sample-metadata TSVs (`srav1m`,
`srav3h`) and the junction windows; 20 needs the per-gene junction TSVs. 22, 25,
26 and 17 run from the JSON in `results/` alone. 17 and 25/26 resolve their
paths whether run from the package root or from `code/`.

`17_check_paper.py` verifies every number in the manuscript against
`results/`, and asserts that eight specific claims an audit falsified are absent
from the text. It passes 61/61.

## Known limitations, stated in the paper

- One measurement modality; the A1 junction flow imbalance (3.4× mouse, 3.1×
  human, 85th percentile of 185 control cassette exons) means absolute Ψ_A1 may
  be ~2× too high. The cell-type ratio is unaffected.
- Cell-type labels remain metadata-derived after curation.
- Human microglia (6 runs), oligodendrocytes (0) and OPCs (0) are reported as
  unavailable, not as measurements.
- No functional data.

## Outstanding before submission

- Third author's full name, affiliation and email (`Mishka [SURNAME TBD]` in
  `source/splicing_paper.tex`). ACM-BCB requires a final author list at
  full-paper submission.
- Abstract registration 19 March 2027; full paper 26 March 2027.
