# CRISPR-Dx Designer — HBV & HCV Detection/Quantitation Assay Design

Dry-lab design package for a CRISPR-based nucleic-acid diagnostic targeting
**Hepatitis B (HBV)** and **Hepatitis C (HCV)**, developed for the ICMR
intermediate grant (Objectives 1–2: Cas12a/Cas13a lateral-flow point-of-care
detection + enFnCas9 quantitation).

This repository contains the complete in-silico deliverable: reference panels,
cross-genotype conservation analysis, ranked guide RNAs, isothermal-amplification
primers, reporter probes, an order-ready oligo sheet, in-silico QC, a methods
report, an ICMR progress PPT, and a reusable design pipeline packaged as a skill.

## Assay design at a glance

| Virus | Genome | Detection enzyme(s) | Target region | Quantitation | Amplification |
|-------|--------|---------------------|---------------|--------------|---------------|
| HBV | dsDNA (~3.2 kb) | LbCas12a (TTTV PAM) + LwaCas13a | Core (C), Surface (S) | enFnCas9 (core) | RPA |
| HCV | +ssRNA (~9.6 kb) | LwaCas13a + LbCas12a | 5′UTR / IRES | enFnCas9 (5′UTR) | RT-RPA |

**Key design decisions**
- HCV targets the **5′UTR/IRES**, the pan-genotypic conserved region used by
  clinical HCV NATs. NS5A (the proposal's nominal gene) is hypervariable
  (0 conserved windows, ≤18% cross-genotype exact coverage) and its guides are
  flagged **GENOTYPE-RESTRICTED**.
- Guides ranked by **mismatch-tolerant** cross-genotype coverage (exact / ≤1 / ≤2
  mismatches), reflecting Cas seed tolerance.
- A single **151 bp HBV core RPA amplicon** covers the Cas12a, Cas13a, and
  enFnCas9 guides simultaneously.
- Headline guides reach **94–100% coverage** across HBV genotypes A–H and HCV
  genotypes 1–7; in-silico off-target screen against 7 related viruses (HAV, HEV,
  HDV, HIV-1, HGV/GBV-C, YFV, DENV-2) shows **0 significant hits**.

## Layout

```
panels/    reference genotype panels (HBV n=34, HCV n=22), off-target panel (n=7),
           per-region consensus + conserved-window coordinates
design/    ranked guide tables (Cas12a / Cas13a / enFnCas9), RPA/RT-RPA primers
           (with T7 and 5′FAM variants), reporter probes, deduplicated order sheet
qc/        in-silico off-target specificity summary, QC report
figures/   cross-genotype conservation plots, guide coverage heatmap
report/    methods report (MD + PDF), ICMR progress presentation (PPTX)
skill/     reusable pipeline (SKILL.md + kernel.py) to re-run against updated
           panels or a third virus
```

## Reusing the pipeline

`skill/kernel.py` provides the full design pipeline as importable functions
(`fetch_panel`, `align_region`, `conservation_profile`, `find_windows`,
`design_cas12a/13a/enfncas9`, `rank_guides`, `design_rpa_pairs`,
`reporter_probes`, `specificity_blast`). See `skill/SKILL.md` for the workflow.
Requires: biopython, primer3-py, numpy, pandas, and MAFFT + BLAST+ on PATH.

## Caveats before synthesis

- The **enFnCas9 scaffold is provisional** (FnCas9-derived) — confirm the exact
  sequence with the enzyme provider (Dr. Debjyoti Chakraborty) before ordering.
- HCV NS5A guides are included for reference only; use 5′UTR guides for
  pan-genotypic detection/quantitation.
- Wet-lab validation (LoD titration, patient-sample testing) is the next phase.

_Design is in-silico; all sequences require experimental validation._
