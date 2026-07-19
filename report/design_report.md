# CRISPR-Based Diagnostic Assay Design for HBV and HCV
## Dry-Lab Design & In-Silico Validation Report
### ICMR Project — Objective 1 (Cas12a/Cas13a lateral-flow detection) & Objective 2 (enFnCas9 quantitation)

---

## Executive summary

This report documents the complete dry-lab design of CRISPR-based nucleic-acid
detection and quantitation assays for **Hepatitis B virus (HBV)** and **Hepatitis C
virus (HCV)**, covering the Months 1–6 synthesis deliverables of the ICMR project.
Starting from curated multi-genotype reference panels, we performed conservation
profiling, designed and ranked guide RNAs for three CRISPR enzymes (LbCas12a,
LwaCas13a, enFnCas9), designed matched RPA/RT-RPA primers and reporter probes, and
validated all oligos in-silico for cross-genotype coverage and off-target specificity.

**Output:** 10 Cas12a crRNAs, 12 Cas13a crRNAs, 15 enFnCas9 sgRNAs,
8 RPA/RT-RPA primer sets, 5 reporter probe designs — consolidated into a
**63-oligo ready-to-order sheet**.

---

## 1. Rationale and enzyme–target pairing

| Virus | Genome | Strategy | Detection enzyme | Quantitation | Primary target |
|-------|--------|----------|------------------|--------------|----------------|
| HBV | dsDNA, ~3.2 kb | RPA → Cas detection | **LbCas12a** (TTTV PAM) + LwaCas13a | **enFnCas9** | **Core (C)** + Surface (S) |
| HCV | (+)ssRNA, ~9.6 kb | RT-RPA → Cas detection | **LwaCas13a** (no PAM) + Cas12a | **enFnCas9** | **5′UTR / IRES** |

**Why these targets.** HBV is a DNA virus, so Cas12a (which cleaves dsDNA and has
robust collateral ssDNA cleavage) is the natural fit; the core gene is the most
conserved coding region and is the proposal's nominated target. HCV is an RNA virus
requiring reverse transcription; its **5′UTR/IRES** is the most conserved region of
the genome and is the target used by clinical HCV nucleic-acid tests. 

**Key design decision — HCV 5′UTR over NS5A.** The proposal nominally lists NS5A as
the HCV target, but our conservation analysis shows NS5A is **hypervariable**
(0 conserved windows; ≤18% pan-genotypic exact coverage). We therefore prioritized the
5′UTR for pan-genotypic HCV assays and retained NS5A guides only as genotype-restricted
reference designs. This is the single most important scientific correction in the design.

---

## 2. Reference panels (Step 1)

RefSeq anchors: **HBV NC_003977.2** (3182 bp, genotype D) and **HCV NC_004102.1**
(9646 bp, genotype 1/H77). Genotype panels assembled from NCBI:
- **HBV: 34 genomes** across genotypes A–H (A:6, B:3, C:6, D:7, E:3, F:3, G:3, H:3)
- **HCV: 22 genomes** across genotypes 1–7 (1:7, 2:4, 3:5, 4:2, 5:1, 6:2, 7:1)

Off-target specificity panel (7 viruses): HAV, HEV, HDV, HIV-1, HGV/GBV-C, YFV, DENV-2.
India-relevant genotypes (HBV D/A/C, HCV 3/1) are well represented.

---

## 3. Conservation profiling (Step 2)

Homologous target regions were extracted from each panel genome by BLAST, aligned with
**MAFFT** (v7.526), and profiled column-by-column (majority identity, Shannon entropy,
gap fraction). Conserved windows = contiguous ≥28 bp stretches with ≥90% identity and
<10% gaps.

| Region | Alignment | % columns ≥90% id | Conserved windows |
|--------|-----------|-------------------|-------------------|
| HBV Surface (S) | 34×681 | 88.1% | 2 |
| HBV Core (C) | 34×645 | 79.5% | 3 |
| HCV 5′UTR/IRES | 21×345 | 67.8% | 2 (strong) |
| HCV NS5A | 22×1344 | **0.0%** | **0 (hypervariable)** |

---

## 4. Guide RNA design (Steps 3–4)

**Coverage metric.** For every candidate we computed cross-genotype coverage at exact,
≤1, and ≤2 mismatches directly from the alignment, with per-genotype breakdown. This
mismatch-tolerant metric reflects the biological reality that Cas enzymes tolerate
mismatches outside the seed region.

**Cas12a (LbCas12a, TTTV PAM, 20–23 nt spacer):** scanned both strands; filtered GC
30–70%, homopolymer ≤4; ranked by ≤2mm coverage + conserved-window bonus.
- HBV best: **core nt2270**, spacer `GAGTGTGGATTCGCACTCCT`, 94.1% exact / 100% ≤2mm.
- HCV is PAM-limited in the 5′UTR; best is **nt255** (100% ≤2mm).

**Cas13a (LwaCas13a, 28 nt spacer, non-G PFS):** crRNA = reverse-complement of sense
target as RNA.
- HBV best: **core nt2378**, 97.1% exact / 100% ≤2mm (in conserved window).
- HCV best: **5′UTR nt147 & nt278, 100% exact across all 7 genotypes** — the standout
  guides of the whole panel.

**enFnCas9 (PAM-flexible, 22 nt spacer):** because enFnCas9 (Acharya et al., Nat Commun
2024) has relaxed PAM requirements, guides were placed on the most-conserved positions
for uniform quantitation.
- HBV: **core nt2382, 100% exact / 100% ≤2mm.**
- HCV: **5′UTR nt153/283/313, all 100% exact** across genotypes.
- NS5A: flagged GENOTYPE-RESTRICTED (max 18.2% exact).

All guides are provided with full scaffold-appended sequences (5′→3′) ready for
synthesis or in-vitro transcription.

---

## 5. RPA / RT-RPA primers (Step 5)

RPA primers (30–35 nt, 100–220 bp amplicons) were designed to flank each anchor guide.
Critically, we required **both primer binding sites to be conserved across genotypes** —
selecting, among candidate pairs, the one maximizing the minimum forward/reverse
cross-genotype coverage. All 8 primer sets achieve **≥95% pan-genotypic coverage on both
primers** with acceptable heterodimer/hairpin thermodynamics.

- Each Cas13a primer set includes a **T7-tagged forward variant** (5′-TAATACGACTCACTATAGGG)
  to enable in-vitro transcription of the amplicon for Cas13a.
- Each enFnCas9 (quantitation) set includes a **5′-FAM forward variant** for fluorescence
  readout and standard-curve construction.
- A shared HBV core amplicon (151 bp) covers the Cas12a/Cas13a/enFnCas9 guides together.

---

## 6. Reporter probes (Step 6)

Collateral-cleavage reporters (enzyme-specific, target-independent):

| Reporter | Enzyme | Format | Chemistry |
|----------|--------|--------|-----------|
| RPT-LFA-Cas12a | LbCas12a | Lateral flow | ssDNA `/56-FAM/TTATTATT/3Bio/` |
| RPT-LFA-Cas13a | LwaCas13a | Lateral flow | ssRNA `/56-FAM/rUrUrUrUrU/3Bio/` |
| RPT-FQ-Cas12a | LbCas12a | Fluorescence | ssDNA `/56-FAM/TTATTATT/3IABkFQ/` |
| RPT-FQ-Cas13a | LwaCas13a | Fluorescence | ssRNA `/56-FAM/rUrUrUrU/3IABkFQ/` |
| RPT-enFnCas9-Quant | enFnCas9 | Fluorescence | 5′FAM RPA amplicon (standard curve) |

Lateral-flow reporters use FAM/FITC + biotin for HybriDetect strips; fluorescence
reporters use FAM/Iowa Black FQ for real-time readout. LwaCas13a prefers uridine in the
collateral substrate (poly-U).

---

## 7. In-silico QC & specificity (Step 7)

- **Cross-genotype sensitivity:** top-ranked guide per enzyme/virus achieves 100%
  coverage (≤2mm) across all genotypes (see coverage heatmap).
- **Off-target specificity:** all 53 guides+primers BLASTed against 7 related viruses;
  **0 significant hits** (≥85% identity AND ≥80% oligo coverage). Maximum off-target
  match was 100% identity over only 48% of an oligo — no functional cross-reactivity.

---

## 8. Workflow summary (bench-ready)

**HBV (DNA):** sample → HUDSON/heat extraction → **RPA** (37–42 °C) → Cas12a+crRNA+ssDNA
reporter → lateral-flow strip OR fluorescence. Quantitation: enFnCas9 + 5′FAM amplicon →
fluorescence vs standard curve.

**HCV (RNA):** sample → extraction → **RT-RPA** (with T7 fwd primer for Cas13a) →
T7 transcription → Cas13a+crRNA+ssRNA reporter → lateral-flow/fluorescence. Quantitation:
enFnCas9 5′UTR + 5′FAM amplicon.

---

## 9. Deliverables (artifacts)

| File | Content |
|------|---------|
| hbv_cas12a_grnas.csv / hcv_cas12a_grnas.csv | Ranked Cas12a crRNAs |
| hbv_cas13a_grnas.csv / hcv_cas13a_grnas.csv | Ranked Cas13a crRNAs |
| hbv_enfncas9_sgrna.csv / hcv_enfncas9_sgrna.csv | Ranked enFnCas9 sgRNAs |
| rpa_primers.csv | RPA/RT-RPA primers (T7 & FAM variants) |
| reporter_probes.csv | Lateral-flow + fluorescent reporters |
| order_sheet.csv | Consolidated 63-oligo order sheet |
| hbv_conservation.png / hcv_conservation.png | Conservation profiles |
| coverage_heatmap.png | Cross-genotype coverage of top guides |
| offtarget_summary.csv / qc_summary.md | Specificity QC |

---

## 10. Notes, assumptions, and next steps

- Scaffold sequences: LbCas12a and LwaCas13a mature direct repeats are standard; the
  enFnCas9 scaffold is the FnCas9-derived sgRNA scaffold — **confirm the exact enFnCas9
  scaffold with collaborator Dr. Debjyoti Chakraborty** before synthesis.
- NCBI genotype panels use available complete genomes; expanding the HCV panel
  (currently 22) with more genotype 3/6 Indian isolates would further strengthen
  coverage estimates.
- All coverage is in-silico; wet-lab LoD (attomolar target) and single-copy accuracy
  must be confirmed experimentally per Objective 3.
- When the group's existing CRISPR-HBV kit paper is available, cross-check the HBV core
  guides/primers against the validated set and reconcile.
- Enzyme production (E. coli pET/IPTG/His-tag) proceeds in parallel per the proposal.

*Design performed with Biopython 1.87, MAFFT v7.526, primer3-py 2.3.0, BLAST+.*
