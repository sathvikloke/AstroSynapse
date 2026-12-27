# Pilot: astrocytes express Nlgn1 without the synaptogenic insert A

Fully computational. No new sequencing. Built from public mouse RNA-seq via
Snaptron precomputed splice junctions (no read alignment required).

## The question

Oku et al. 2020 (*eLife*) showed that **insert A1** in Neuroligin-1 increases
heparan-sulphate binding to neurexin, neurexin recruitment, presynaptic
differentiation and synaptic transmission. They profiled insert A across
*neuron* types and found enrichment in GABAergic neurons. Nobody asked what
astrocytes express.

That matters because Golf et al. 2026 (*eLife*) deleted all three neuroligins
from astrocytes and found no synaptic phenotype, contradicting Stogsdill 2017
(*Nature*, 550 cites). Golf concluded astrocytic neuroligins "likely perform
other important roles that remain to be discovered."

**Hypothesis: astrocytic Nlgn1 lacks the inserts that make Nlgn1 synaptogenic.**
If so, the null deletion phenotype has a mechanistic explanation — astrocytes
make the non-engaging isoform.

## Gene structure, verified at the protein level

Aligning the Nlgn1 protein isoforms (ENSMUST00000193603, 843 aa vs
ENSMUST00000191835, 814 aa) gives exactly two inserts:

| insert | protein position | sequence | genomic (mm10) | structure |
|---|---|---|---|---|
| **site A** | 165–184 (20 aa) | `GPLTKKHTDDLGDNDGAEDE` | chr3:25,920,178–25,920,237 | 60 bp cassette exon |
| **site B** | 298–306 (9 aa) | `GNRWSNSTK` | chr3:25,439,866–25,439,892 | 27 bp alternative 3′ splice site |

Site B contains the N-X-S/T glycosylation sequon, consistent with the known
glycan-dependent biology of site B. (An earlier guess that the 60 bp exon was
site B was wrong; the protein alignment settles it.)

Site A forms a clean cassette triplet in Snaptron, all three junctions
annotated and deeply covered:
- skipping chr3:25,912,795–26,133,241 (32,875 samples)
- inclusion-upstream chr3:25,912,795–25,920,177 (24,897 samples)
- inclusion-downstream chr3:25,920,238–26,133,241 (9,139 samples)

## Sample classification

416,903 srav1m mouse samples scanned. Cell type assigned from **sample-level**
metadata only (study-level text excluded, so "a study about astrocytes" cannot
label a whole-brain sample); samples matching more than one cell type, or
matching whole-brain/homogenate wording, were dropped.

## Result: Nlgn1 site A

Pooled junction reads, purified samples:

| cell type | inclusion | skipping | total | **PSI** |
|---|---|---|---|---|
| neuron | 10,922 | 24,736 | 35,658 | **0.306** |
| microglia | 384 | 2,615 | 2,999 | 0.128 |
| **astrocyte** | **102** | **2,143** | **2,245** | **0.045** |

Fisher exact astrocyte vs neuron: **OR = 0.108, p = 3.8 × 10⁻²⁰⁵**.
Astrocyte inclusion against the neuronal rate: binomial p = 1.3 × 10⁻²¹⁴.

Per-sample medians (≥10 junction reads): astrocyte 0.000 (n=99), neuron 0.288
(n=619), microglia 0.085 (n=80), oligodendrocyte 0.000 (n=9).

### Confounds checked

- **Study batch.** 9 independent studies contribute astrocyte samples. Per-study
  medians: 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.026, 0.068, 0.233 —
  eight of nine at or near zero. Not one lab's artifact.
- **Cell culture.** Acutely isolated (n=87) median 0.000; cultured (n=12) median
  0.000. Identical.
- **Within-study control — the strongest one.** Two studies purified astrocytes
  *and* neurons in parallel, same prep and pipeline:
  - SRP066489: astrocytes 0.000 (n=5) vs neurons 0.227 (n=10)
  - SRP066728: astrocytes 0.000 (n=7) vs neurons 0.182 (n=7)
- **Contamination direction.** Neuronal contamination of a purified astrocyte
  sample would pull astrocyte PSI *up* toward neuronal values, so it works
  against this result rather than producing it.

## Result: Nlgn1 site B

| cell type | +insert B | −insert B | **PSI_B** |
|---|---|---|---|
| neuron | 25,470 | 1,775 | 0.935 |
| microglia | 2,871 | 246 | 0.921 |
| **astrocyte** | **1,727** | **508** | **0.773** |

Fisher OR = 0.237, p = 5.0 × 10⁻¹²⁰. Real, but a far smaller effect than site A
(0.77 vs 0.93, against a ~7-fold difference at site A). Site A is the headline.

## Novelty

PubMed yields **two** papers for neuroligin AND astrocyte AND splicing, and
neither is about it (Rudenko 2017, a review; Sugita 2001, neurexin–dystroglycan).
The specific question is unaddressed.

**The one real risk:** Zhang et al. 2014 *J Neurosci* (5,204 cites) built a
cell-type splicing database from acutely purified cortical cell types — their
samples are probably in our set, and a Nlgn1 entry may sit in their
supplementary tables. They highlighted PKM2, not Nlgn1, and both Stogsdill
(2017), Oku (2020) and Golf (2026) postdate them, so nobody connected it to
neuroligin function. **This must be checked before writing.** Even if present,
the contribution shifts from "we found a splicing difference" to "we show
astrocytic Nlgn1 is the low-synaptogenic isoform, which explains the null
deletion phenotype" — which is the part that matters.

## What this would claim

Astrocytes express Nlgn1 almost entirely without insert A, the insert Oku 2020
showed drives neurexin recruitment and synaptogenic activity. Astrocytic Nlgn1
is therefore predicted to be the weakly synaptogenic isoform — a mechanistic
reconciliation of Stogsdill 2017 (expression is real) with Golf 2026 (deletion
does nothing), and a concrete answer to the "other important roles" question:
whatever astrocytic Nlgn1 does, it is unlikely to be neurexin-dependent
synaptogenesis.

Fits the 'senders and readers' isoform-code framework of Gomez et al. 2021
(*Nat Rev Neurosci*), with astrocytes as a distinct reader.

## Next steps

1. Check Zhang 2014 supplementary tables for Nlgn1 (**blocking**)
2. Extend to Nlgn2, Nlgn3, Nrxn1–3 splice sites — same pipeline
3. Replicate in human (Snaptron srav3h / gtexv2) with purified human astrocytes
4. Single-cell long-read confirmation (Joglekar 2021 mouse atlas; Michielsen 2026
   human neurons-vs-glia long-read data)
5. Sanity-check PSI against an independent quantifier on a few SRA runs

---

# Extension: the full neuroligin / neurexin splice panel

Run by `12_splice_psi.py`, which locates each insert peptide in the reference
protein, maps it to the genome, lifts to mm10, recovers the cassette-exon
junction triplet from Snaptron, and pools reads per cell type.

## Zhang 2014 cleared

According to PubMed, Zhang et al. 2014 ([DOI](https://doi.org/10.1523/JNEUROSCI.1860-14.2014))
contains **zero** mentions of neuroligin or Nlgn anywhere in the full text; the
only adhesion molecule named is L1CAM, used as a purification reagent. Only
Table 1 is referenced. Their `countit` pipeline computed genome-wide inclusion
scores, so a Nlgn1 value would have existed in their output, but it was never
reported or discussed — they highlighted PKM2.

Decisively: **their data (GSE52564 / SRP033200) is not in srav1m at all**, so
our result is fully independent of theirs. Our 14 astrocyte studies are
different labs entirely — lifespan profiling, regional profiling, endfeet
translatome, BDNF/TrkB.T1 morphogenesis, LPS inflammation, PS2APP, XBP1, ALS
models, in vitro models. Their data remains available as external validation.

## Results, all six targets

| target | astrocyte | neuron | odds ratio | p |
|---|---|---|---|---|
| **Nlgn1 site A** | **0.045** | **0.306** | **0.108** | 3.8 × 10⁻²⁰⁵ |
| Nlgn2 site A | 0.951 | 0.950 | 1.033 | **0.68 (n.s.)** |
| Nlgn3 site A | 0.087 | 0.179 | 0.436 | 2.0 × 10⁻⁴¹ |
| Nrxn1 SS4 | 0.873 | 0.650 | 3.704 | ≈ 0 |
| Nrxn2 SS4 | 0.703 | 0.618 | 1.465 | 6.9 × 10⁻¹⁴⁸ |
| Nrxn3 SS4 | 0.877 | 0.927 | 0.560 | 2.1 × 10⁻³² |

**Nlgn2 site A is the internal negative control and it works.** Constitutively
included at ~0.95 in every cell type, p = 0.68 astrocyte vs neuron. The pipeline
does not manufacture cell-type differences.

Nlgn1 site A is the largest effect in the panel by an order of magnitude.
Nlgn3 site A moves the same direction at half the magnitude.

## An important correction to the framing

Full cell-type breakdown for Nlgn1 site A:

| cell type | PSI |
|---|---|
| neuron | 0.306 |
| microglia | 0.128 |
| endothelial | 0.078 |
| **astrocyte** | **0.045** |
| OPC | 0.039 |
| oligodendrocyte | 0.009 |

Every non-neuronal type is low. **Site A inclusion is a neuronal feature, not an
astrocyte-specific deficit.** The defensible claim is therefore: *astrocytic
Nlgn1, like that of other non-neuronal cells, is predominantly the insert-A-less
isoform, while neurons alone include site A at appreciable rates.*

That still explains Golf et al. 2026 — astrocytes make the isoform Oku et al.
2020 showed is the weakly synaptogenic one — but it does not support any claim
that astrocytes are special among glia in this respect. Do not overstate it.

## Caveats

- Neuronal contamination of purified astrocyte samples would raise astrocyte
  PSI, so the true astrocytic value may be below 0.045. Conservative.
- The neurexin SS4 results disagree in direction across paralogs (Nrxn1 and
  Nrxn2 up in astrocytes, Nrxn3 down). No clean neurexin story; do not build on
  it without more work.
- These are bulk purified populations. Single-cell long-read confirmation is
  still wanted (Joglekar 2021 mouse atlas; Michielsen 2026 human long-read).
- PSI has not yet been cross-checked against an independent quantifier on raw
  runs.

---

# Validation: human replication + single-cell long reads

## Correction first: there are two A-site inserts, not one

Aligning human NLGN1 isoforms revealed that splice site A carries **two**
adjacent cassette exons, and what the earlier section called "site A" was only
the second of them:

| insert | peptide | charge | mouse mm10 | human hg38 |
|---|---|---|---|---|
| **A1** | `VKRISKECARKPGKKICRKG` | basic (K,K,K,K,R,R,K) | chr3:26,132,744–26,132,803 | chr3:173,605,534–173,605,593 |
| **A2** | `GPLTKK[H/Q]TDDLGDNDGAEDE` | acidic (D,D,D,D,E,E) | chr3:25,920,178–25,920,237 | chr3:173,800,293–173,800,352 |

Oku et al. 2020 characterised the **positively charged A1** insert — so A1, not
A2, is the functionally decisive one. A1 is **absent from every annotated mouse
Nlgn1 transcript in Ensembl**; it was recovered by six-frame translation of the
intron and its peptide is identical in mouse and human. In both species A1 and
A2 share one donor and one acceptor, so they compete as a coupled unit.

Both inserts were then measured. Both are reduced in astrocytes.

## Human replication (Snaptron srav3h, hg38)

| | astrocyte | neuron | OR | p |
|---|---|---|---|---|
| NLGN1 **A1** | **0.019** (77 samples / 9 studies) | 0.084 (194 / 31) | 0.205 | 4.8 × 10⁻³⁸ |
| NLGN1 **A2** | **0.050** (80 / 10) | 0.153 (206 / 32) | 0.288 | 6.9 × 10⁻⁵² |

Oligodendrocytes are lower still (A1 0.0005, A2 0.009), matching mouse.

Side by side with mouse, the astrocyte values are close across ~90 My of
divergence:

| insert | mouse astro | human astro | mouse neuron | human neuron |
|---|---|---|---|---|
| A1 | 0.040 | 0.019 | 0.117 | 0.084 |
| A2 | 0.045 | 0.050 | 0.306 | 0.153 |

## Single-cell long-read confirmation (BICCN / Joglekar, mouse)

The Tilgner lab's public BICCN isoform browser (`biccnIsoViz`) reports
full-length isoform proportions per cell type across hippocampus, visual cortex,
cerebellum, striatum and thalamus. For Nlgn1:

- **Astrocytes are dominated by Nlgn1-203**, with oligodendrocytes similar
- **Excitatory and inhibitory neurons are dominated by a different, novel
  isoform** (`Nlgn1-transcript_261934.chr6.nic`), where astrocytes are near zero

And Nlgn1-203 = ENSMUST00000191835, 814 aa, which **lacks A1, A2 and site B**:

| transcript | Ensembl | aa | A1 | A2 | site B |
|---|---|---|---|---|---|
| Nlgn1-201 | ENSMUST00000075054 | 843 | no | **yes** | **yes** |
| Nlgn1-202 | ENSMUST00000108308 | 814 | no | no | no |
| **Nlgn1-203** | **ENSMUST00000191835** | **814** | **no** | **no** | **no** |
| Nlgn1-205 | ENSMUST00000193603 | 843 | no | **yes** | **yes** |

This is orthogonal on every axis: different data (BICCN PacBio single-cell long
reads vs SRA short-read junctions), different method (full-length isoform
proportion vs junction PSI), different labs. Same conclusion.

## Status of the evidence

Three independent lines, two species, two sequencing technologies, all agreeing
that astrocytic Nlgn1 is predominantly the insert-less isoform.

## Caveats, stated plainly

- **The human metadata download truncated.** The server refused byte-range
  resume, so the human analysis covers 316,447 of srav3h's samples rather than
  all of them. If that file is ordered by accession the subset is not random.
  Re-run on the complete metadata before publishing any human number.
- **The BICCN confirmation is a read off a heatmap**, not extracted values. The
  pattern is unmistakable but no numeric PI was obtained. The underlying data is
  at `github.com/noush-joglekar/biccn_tilgner_scisorseq` and should be pulled.
- The neuron-dominant isoform is novel (`.nic`), so its insert content cannot be
  read from Ensembl and is currently unknown.
- Human oligodendrocyte samples come from a single study (n=106); human
  microglia and OPC counts are too small to interpret.
- A single Joglekar long-read GFF was downloaded but proved unusable: it carries
  only `read_id`, no cell barcodes, so it cannot be split by cell type.
- PSI still has not been cross-checked against an independent quantifier on raw
  reads in either species.

---

# Two corrections after checking both caveats

## 1. The human metadata was never truncated — that caveat is withdrawn

The static file `snaptron.cs.jhu.edu/data/srav3h/samples.tsv` reports
`content-length: 1123798771`, and the local copy is **1,123,798,771 bytes** —
byte-identical in size. The final record is intact (rail_id 313602,
SRR10230240), the file holds 316,449 data rows, and the parser read 316,447 of
them without error. The resume attempt failed only because the file was already
complete.

**The human replication used the full srav3h metadata.** Those numbers stand as
reported: NLGN1 A1 0.019 vs 0.084 (OR 0.205, p = 4.8 × 10⁻³⁸), A2 0.050 vs
0.153 (OR 0.288, p = 6.9 × 10⁻⁵²).

## 2. The long-read "confirmation" was over-read and must be downgraded

Pulling the actual numbers from
`github.com/noush-joglekar/biccn_tilgner_scisorseq` showed my heatmap reading
was wrong in an important way.

**The novel isoforms are not Nlgn1.** The features named
`Nlgn1-transcript_261899/261934/261941/261954/261956/261997.chr6.nic` are
assigned to **ENSMUSG00000029757 = Dync1i1**, dynein cytoplasmic 1 intermediate
chain 1, on **chromosome 6**. Mouse Nlgn1 is ENSMUSG00000063887 on chromosome 3.
The "Nlgn1-" prefix on those rows is a naming artifact. My earlier claim that
"neurons are dominated by a novel Nlgn1 isoform" was reading Dync1i1.

Restricting to true Nlgn1 (ENSMUSG00000063887) and aggregating by cell type:

| cell type | Nlgn1-201 | **Nlgn1-203** | Nlgn1-204 | Gm44241 novel | total reads |
|---|---|---|---|---|---|
| **Astro** | 0.000 | **0.957** | 0.000 | 0.042 | **70** |
| Oligo | 0.000 | 0.771 | 0.061 | 0.169 | 363 |
| ExciteNeuron | 0.001 | 0.669 | 0.044 | 0.286 | 976 |
| InhibNeuron | 0.000 | 0.745 | 0.038 | 0.216 | 184 |
| Immune | 0.000 | 0.865 | 0.054 | 0.081 | 37 |
| Progenitor | 0.000 | 0.848 | 0.015 | 0.137 | 66 |

What this actually supports, and what it does not:

- **Direction is consistent.** Nlgn1-203 — the 814 aa isoform lacking A1, A2 and
  site B — is highest in astrocytes (0.957) and lowest in excitatory neurons
  (0.669).
- **But it is underpowered.** Astrocytes contribute only **70 Nlgn1 long reads**
  in the entire atlas. Nothing decisive rests on 70 reads.
- **And it disagrees with the short-read result.** Nlgn1-201 and Nlgn1-205, the
  843 aa isoforms carrying A2, sit at ~0.000 in *every* cell type including
  neurons — yet short-read junctions put neuronal A2 inclusion at 0.306. The
  long-read transcript assignment is not resolving the A2-containing isoforms at
  all, so it cannot adjudicate A2.

**Revised status: the BICCN long-read data is weak, directionally consistent
support, not independent confirmation.** The earlier claim of "orthogonal
validation on every axis" was too strong and is withdrawn. The finding currently
rests on the two short-read junction analyses (mouse and human), which agree
closely and are well powered.

A genuine long-read test still needs a dataset with enough astrocytic Nlgn1
coverage, and one whose transcript assignment recovers the A2-containing
isoforms.

---

# The long-read question cannot be settled with public data, and here is why

I went looking for a long-read dataset with real astrocytic NLGN1 depth. The best
available candidate is Yang et al., *Long-read mRNA isoform atlas of human
cortical cell types* (Zenodo [10.5281/zenodo.20301473](https://doi.org/10.5281/zenodo.20301473)),
which is close to ideal on paper: **fluorescence-activated nuclei sorting** —
physically purified, so no ambient-contamination worry — followed by **PacBio
Iso-Seq**, covering GABAergic neurons, glutamatergic neurons, oligodendrocytes,
**astrocytes** and microglia, with 220,000 full-length isoforms catalogued.

It does not resolve the A site either. The whole atlas contains **three** NLGN1
entries:

| cell type | model | exons | length | avg TPM |
|---|---|---|---|---|
| **AST** | G95167.1 | 3 | 2,145 bp | **NA** |
| GABA | G48449.1 | 3 | 1,975 bp | 89.5 |
| OLIG | G71343.2 | 3 | 3,647 bp | 68.5 |

All three are 3-exon models at **chr3:174,275,314–174,281,621**. NLGN1 spans
**chr3:173,396,284–174,294,372 — 898 kb**, so those models sit **98% of the way
into the gene**: 475 kb downstream of the A2 exon and 670 kb downstream of A1.
They are 3′-terminal fragments and carry no information about the A site at all.
For comparison, the real annotated transcripts (NLGN1-213, -211, -205) have 6–7
exons spanning 896–897 kb.

The same thing happened in the mouse BICCN atlas: 70 astrocytic Nlgn1 long reads,
and no recovery of the A2-containing isoforms in any cell type.

**This is a property of the gene, not a gap in the search.** NLGN1 is an 898 kb
gene with a long 3′UTR; current long-read protocols — especially from nuclei —
capture it predominantly as 3′ fragments, and the A-site exons sit in the 5′
half. Two independent atlases, two species, two labs, same outcome.

Which is the actual reason the question is open: the A site is reachable by
junction counting over deeply sequenced short reads, and not, at present, by
full-length isoform sequencing. That is an argument *for* the Snaptron approach
rather than a weakness of it, and it is worth stating explicitly in the paper.

What would settle it: targeted long-read enrichment over the NLGN1 A-site region
in sorted astrocytes, or 5′-biased/full-length-enriched libraries. No such public
dataset was found.

## Also checked and ruled out

- `altExonUsage_devel_type.gz` (BICCN, cell-type exon PSI) contains exactly one
  Nlgn1 exon, chr3:26,184,735–26,184,811, and it has **no astrocyte values** —
  only Oligo (0.894), ExciteNeuron (0.845) and InhibNeuron (0.944).
- The Zenodo GTF/BED files are UCSC **visualization subsets**, not the full
  transcriptome, so absence of a gene there means nothing on its own.

---

# Correction: every mouse PSI reported above was inflated

Recomputing the statistics for the write-up surfaced a normalisation bug in
`12_splice_psi.py`.

A cassette exon is spanned by **two** inclusion junctions (upstream and
downstream) but only **one** skipping junction. Inclusion reads must therefore be
**averaged** across the two junctions before they are compared with the skipping
count, as rMATS and SUPPA do. Script 12 **summed** them, which roughly doubles
the apparent inclusion and overstates PSI.

The human script `human_psi.py` divided correctly — its comment reads "two
inclusion junctions flank one exon -> halve to compare with one skip path" — so
the human numbers were right all along. Only the mouse numbers were wrong.

Corrected mouse values, with the per-sample Mann-Whitney test added:

| target | astro | neuron | OR | Fisher p | per-sample MWU p |
|---|---|---|---|---|---|
| Nlgn1 **A1** | 0.0224 | 0.0935 | 0.222 | 2.7 × 10⁻³⁹ | 7.9 × 10⁻²⁶ |
| Nlgn1 **A2** | 0.0232 | 0.1808 | 0.108 | 1.6 × 10⁻¹¹⁴ | 1.0 × 10⁻³³ |
| Nlgn2 site A | 0.9068 | 0.9040 | 1.033 | 0.67 | 0.087 |
| Nlgn3 site A | 0.0452 | 0.0981 | 0.437 | 7.6 × 10⁻²³ | 1.0 × 10⁻⁹ |
| Nrxn1 SS4 | 0.7747 | 0.4814 | 3.704 | ≈0 | 6.2 × 10⁻³⁶ |
| Nrxn2 SS4 | 0.5421 | 0.4471 | 1.465 | 5.1 × 10⁻¹¹⁰ | 3.6 × 10⁻⁹ |
| Nrxn3 SS4 | 0.7815 | 0.8646 | 0.560 | 6.3 × 10⁻³⁰ | 0.036 |

**Nothing qualitative changes** — both cell types were inflated by the same
factor, so every direction, odds ratio and significance stands. What changes is
every absolute PSI, and the change is an improvement: cross-species agreement
gets markedly better once mouse is computed the same way as human.

| insert | mouse astro | human astro | mouse neuron | human neuron |
|---|---|---|---|---|
| A1 | 0.022 | 0.019 | 0.094 | 0.084 |
| A2 | 0.023 | 0.050 | 0.181 | 0.153 |

Two further changes from the recomputation:

- **Per-sample Mann-Whitney is now the headline test.** Fisher's exact on pooled
  reads treats every read as an independent observation, which is
  pseudo-replication — a single deeply sequenced sample can dominate. The MWU on
  per-sample PSI treats the sample as the unit, which is the defensible choice.
  Every target survives it except Nlgn2 (p = 0.087, correctly null) and Nrxn3
  (p = 0.036, marginal).
- **A1's within-study support is weaker than A2's.** In SRP066489 astrocytes are
  0.000 against neurons 0.036, but in SRP066728 both are 0.000 (n = 4 neurons).
  A2 is supported in both. A1 should be reported as the weaker of the two.
