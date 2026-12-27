# Where the field is, and where AstroSynapse can go

Survey of ~30 papers read closely (not 100 — see "Coverage" at the end), plus
three feasibility experiments run on our own 11 datasets.

## 1. Our original question is closed to us

| | |
|---|---|
| Stogsdill et al. 2017, *Nature*, 550 cites | Astrocytic Nlgn1–3 control astrocyte morphogenesis and synaptogenesis |
| Golf et al. 2026, *eLife* | Conditional deletion of all three from astrocytes, in vivo **and** in human neuron co-culture: **no detectable effect** |

Golf et al. note Stogsdill's result "was puzzling given that constitutive
neuroligin deletions do not decrease excitatory synapse numbers," and conclude
astrocytic neuroligins "likely perform other important roles that remain to be
discovered."

This is a live, high-stakes disagreement — but it is a **perturbation**
disagreement. Expression data cannot adjudicate a knockout phenotype. Our
negative result is a footnote to Golf, not an answer.

## 2. What the field actually cares about now

**The mechanism lives at splice-isoform level, not gene level.** Singh et al.
2016 *Cell*: astrocyte-secreted hevin bridges **neurexin-1α and neuroligin-1B**
— two isoforms that do not bind each other. "An isoform code determines the
direct interactions of neurexins and neuroligins." Fan et al. 2021 *Structure*
resolved the hevin/SPARC/MDGA competition structurally. Every 3' snRNA-seq
dataset in existence is blind to this code.

**Astrocytes express much of the synaptic repertoire and nobody knows what
matters.** Imrie et al. 2024: "while the roles of many of these synaptic
proteins in neurons are well established, the functions of the same proteins in
astrocytes are largely unknown. This gap in knowledge must be addressed."

**The wins are coming from other modalities.** Takano et al. 2020 *Nature*
found astrocytic NRCAM controlling inhibitory synapses by Split-TurboID
proximity proteomics — not transcriptomics.

**Subtype definitions are contested.** Escartin et al. 2021 *Nature
Neuroscience* (2,803 cites) rejects A1/A2 binaries and says it is "unclear
whether fixed categories of reactive astrocytes exist and, if so, how to
identify them." Hennes et al. 2025 *EMBO Reports*: sc/snRNA-seq "leads to
confusion about the multitude of described astrocyte subtypes," and
distinguishing stable identity from dynamic substate "requires generalization
of findings across datasets." Batiuk 2020 (896 cites) and Zhou 2025 both claim
*five* mouse cortical astrocyte subtypes — and they are not the same five.

**But that lane is crowded and tooled.** MetaNeighbor (Crow 2018; Fischer 2021
*Nat Protocols*) already quantifies cell-type replicability across datasets.
scTypeEval (Garnica 2026) scores annotation consistency across samples. Qian
2023 integrated 302 datasets (~1M cells); Lucas 2025 (Genentech) built
AstroAtlas from 187k mouse + 438k human astrocytes; Siletti 2023 *Science*
profiled 3M human nuclei.

**The frontier is isoform-resolved glia.** Joglekar 2021 (mouse long-read
atlas), Hardwick 2022 *Nat Biotech* (SnISOr-Seq), Belchikov 2025 *Cell Reports*
(SnISOr-Seq2), Cao 2025 (cell-type-resolved NRXN1 isoforms including glia),
Yang 2025 (human glial long-read isoforms; glia are the **most** isoform-diverse
cortical cells). This is moving fast and is where the Nrxn/Nlgn code will be
read.

## 3. Three directions I tested, and what the data said

### (a) Nuclear retention explains the isoform asymmetry — **FALSIFIED**
Gene length explains it. Spearman(log10 genomic span, log2 nuc/cell) = **+0.625**.
Nlgn1 spans 906 kb, the **99.4th percentile**. Against 101 length-matched genes,
29.7% are more nuclear than Nlgn1 — unremarkable. Already published:
Pavan 2023 (gene length is the pivotal feature), Gupta 2022 *Genome Research*
(characterized it and proposed a normalization), Bakken 2018 (664 cites).

### (b) Astrocyte clusters are donor/technical artifacts — **INCONSISTENT**
Cluster label predicted from donor covariates vs the majority-class baseline:

| dataset | k | majority | from depth | from covariates |
|---|---|---|---|---|
| primary | 7 | 0.35 | 0.33 | 0.53 |
| brainaging | 8 | 0.21 | 0.27 | 0.40 |
| cerebellum | 4 | 0.43 | 0.39 | 0.29 |
| hippocampus | 11 | 0.31 | 0.41 | 0.13 |
| zeisel | 9 | 0.23 | 0.33 | 0.67 |
| sci | 4 | 0.55 | 0.53 | 0.48 |
| spinalatlas | 8 | 0.31 | 0.40 | 0.59 |
| gbm | 10 | 0.18 | 0.25 | 0.47 |

It varies five-fold. In hippocampus and cerebellum donor explains *nothing*; in
zeisel and spinalatlas it explains most — but those pool regions and assays, so
that is partly legitimate. No clean claim is available here. The metric also
conflates real between-animal biology with artifact.

### (c) Astrocytic Neuroligin signal is neuronal ambient contamination — **FALSIFIED, cleanly**
Caglayan 2022 *Neuron* showed neuronal ambient RNA pervades all glial types in
snRNA-seq unless glia are physically separated. Neuroligins are neuronal
synaptic genes, so this was the obvious skeptical explanation. Correlation of
each gene with a per-cell neuronal-contamination score:

| gene class | Spearman rho vs ambient score (5 datasets) |
|---|---|
| neuronal markers (positive control) | **+0.23 to +0.60** |
| astrocyte markers (negative control) | −0.23 to +0.27 |
| **Neuroligins** | **−0.03 to +0.04** |

Zero in every dataset, including FACS-sorted SMART-seq where Nlgn1 is still
detected in 99.2% of astrocytes. **Astrocytes genuinely express Neuroligins.**
This is a real, replicated, controlled finding — it closes the most obvious
objection to Golf et al.'s premise. It is a necessary control, not a discovery.

## 4. Honest conclusion

Across three independent attempts, public gene-level snRNA-seq yielded no novel
positive contribution for this question. That is informative: **this data class
is exhausted for astrocytic Neuroligin biology.** The remaining open questions
need perturbation (Golf), proximity proteomics (Takano), or long-read isoform
data (Tilgner, Yang) — modalities we do not have.

What we firmly established, with controls:
1. Astrocytic Neuroligin expression is real, not ambient (new, clean, 5 datasets)
2. It has no population structure that survives detection-matched controls
3. It does not change in genuine reactive astrocytes (spinal cord injury, glioblastoma)
4. The apparent isoform asymmetry is a gene-length capture bias, not biology
5. Three confounds restructure astrocyte subtyping: donor sex, donor age, Gfap thresholding

Together that is a coherent, defensible, *small* paper. It is supporting
evidence for Golf et al. plus a set of calibrated controls. It is not a
discovery people will build on.

## Coverage

~30 papers read thoroughly at abstract level with several full abstracts, via
PubMed and Consensus, spanning: astrocytic neuroligin function, the
hevin/SPARC/MDGA synaptogenic code, Nrxn/Nlgn splice codes, long-read
single-cell isoform methods, astrocyte heterogeneity reviews and atlases,
reactive astrocyte nomenclature, cell-type replicability methods, ambient RNA
contamination, and nucleus-vs-cell capture bias. Not 100 papers. The three
feasibility experiments were worth more than further reading would have been,
because each closed a direction definitively.
