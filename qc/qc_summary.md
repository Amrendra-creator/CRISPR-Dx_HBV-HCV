# In-silico QC & Specificity Summary
## CRISPR-Dx panel for HBV and HCV detection/quantitation

## 1. Cross-genotype coverage (sensitivity)
Coverage computed as fraction of panel genomes matching each oligo at <=2 mismatches.
Panel: HBV n=34 (genotypes A-H), HCV n=22 (genotypes 1-7).

### Top recommended guides (100% pan-genotypic at <=2mm):
- **HBV Cas12a** HBV-Cas12a-01: core nt2270, 94.1% exact / 100% <=2mm
- **HBV Cas13a** HBV-Cas13a-01: core nt2378, 97.1% exact / 100% <=2mm (in conserved window)
- **HBV enFnCas9** HBV-enFnCas9-01: core nt2382, 100% exact / 100% <=2mm
- **HCV Cas13a** HCV-Cas13a-01/02: 5'UTR nt147 & nt278, 100% exact all genotypes (in IRES conserved windows)
- **HCV Cas12a** HCV-Cas12a-01: 5'UTR nt255, 76.2% exact / 100% <=2mm (PAM-limited region)
- **HCV enFnCas9** HCV-enFnCas9-01: 5'UTR nt153, 100% exact all genotypes

### Key design finding:
- HCV NS5A (proposal's nominal target) is **hypervariable**: 0 conserved windows,
  max 18.2% exact cross-genotype coverage. NS5A guides are included but flagged
  GENOTYPE-RESTRICTED. **5'UTR/IRES is strongly recommended** for pan-genotypic HCV
  detection & quantitation (also the target of clinical HCV nucleic-acid tests).

## 2. Off-target specificity
All 53 guides+primers BLASTed (blastn-short, word_size 7) against a panel of 7
related/co-circulating viruses: HAV, HEV, HDV, HIV-1, HGV/GBV-C, YFV, DENV-2.

- **Significant off-target hits (>=85% identity AND >=80% oligo coverage): 0**
- All 53 oligos: **PASS**
- Maximum off-target identity observed: 100% but over only 47.6% of oligo length
  (short partial word-match, no functional cross-reactivity).

## 3. RPA/RT-RPA primers
8 primer sets; all with >=95% pan-genotypic coverage (<=2mm) on BOTH primers.
Heterodimer and hairpin Tm checked (primer3 thermodynamics).
- HBV: 4 RPA sets (S + core), amplicons 145-203 bp
- HCV: 4 RT-RPA sets (5'UTR), amplicons 172-216 bp
- Shared HBV core amplicon (151 bp) covers guides at nt2270/2378/2382.

## 4. Reporters
- Cas12a: ssDNA FAM/biotin (LFA) + FAM/IABkFQ (fluorescence), poly-T linker
- Cas13a: ssRNA FAM/biotin (LFA) + FAM/IABkFQ (fluorescence), poly-U linker
- enFnCas9: 5'FAM RPA amplicon for quantitative fluorescence + standard curve

## 5. Deliverables
- Ranked guide tables (Cas12a, Cas13a, enFnCas9) per virus
- RPA/RT-RPA primer table (T7 & FAM variants)
- Reporter probe table
- Consolidated order sheet: 63 oligos
- Conservation figures, coverage heatmap
