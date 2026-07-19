---
name: crispr-dx-designer
description: Design CRISPR nucleic-acid diagnostic assays (Cas12a/DETECTR, Cas13a/SHERLOCK, enFnCas9 quantitation) against a multi-genotype viral reference panel. Use when the task is to design detection/quantitation guide RNAs (crRNA/sgRNA), RPA or RT-RPA isothermal amplification primers (with T7 and 5'FAM variants), and lateral-flow/fluorescent collateral-cleavage reporter probes for a virus (e.g. HBV, HCV) — including cross-genotype conservation profiling, mismatch-tolerant coverage ranking, and in-silico off-target specificity screening. Re-run it against an updated genotype panel or a new virus by changing the inputs.
---

# crispr-dx-designer

End-to-end dry-lab design of CRISPR-based nucleic-acid diagnostics. Given a virus
and a set of genotype genomes, it produces ranked detection/quantitation guides,
matched isothermal-amplification primers, reporter probes, and an in-silico QC
report — the Months-1–6 "synthesis deliverable" of a CRISPR-Dx project.

Helper functions load automatically into your python kernel via `kernel.py`.
Use conda env with: biopython, primer3-py, numpy, pandas, mafft + blast on PATH
(`manage_environments(mode="create", name="crisprdx", packages=["biopython","primer3-py","viennarna","mafft","blast","pandas","numpy","matplotlib","seaborn","python-pptx","openpyxl"], channels=["bioconda","conda-forge"])`).

## Design principles (why the pipeline is built this way)

- **Match enzyme to genome chemistry.** DNA virus (e.g. HBV) → Cas12a (needs a
  TTTV PAM) on a conserved DNA region; RNA virus (e.g. HCV) → RT step then Cas13a
  (no PAM, needs a non-G PFS). enFnCas9 is PAM-flexible → use it for quantitation,
  placed on the most conserved positions for uniform cross-genotype signal.
- **Target the most conserved region, not the nominal gene.** Always run
  conservation profiling first. For HCV the 5'UTR/IRES is far more conserved than
  NS5A (NS5A is hypervariable → genotype-restricted); pick targets from the data.
- **Score coverage with mismatch tolerance.** Cas enzymes tolerate mismatches
  outside the seed, so rank guides by cross-genotype coverage at <=2 mismatches
  (`cov_2mm`), not exact match. Report exact/<=1/<=2 and per-genotype breakdown.
- **Both primer sites must be conserved.** An RPA pair is only pan-genotypic if
  BOTH primers land on conserved sequence. `design_rpa_pairs` maximizes
  min(fwd,rev) coverage, not thermodynamics alone.
- **Verify before ordering.** BLAST every oligo against related/co-circulating
  viruses; de-duplicate shared primers in the order sheet.

## Workflow

1. **Assemble reference panels.** `fetch_panel(query_terms, out_fasta, email=...)`
   where `query_terms` maps genotype label -> NCBI esearch term. Also build an
   off-target panel (related viruses) the same way. Pass a contact email from
   `host.get_user_email()` if available.

2. **Extract + align each target region.** Write a RefSeq bait FASTA for the
   region (e.g. HBV core, HCV 5'UTR), then
   `aln = align_region(bait_fasta, panel_fasta, workdir, name)`. Handles
   circular-genome linearization and reverse-strand hits via BLAST, then MAFFT.

3. **Conservation profile + windows.**
   `prof = conservation_profile(aln, refstart=<region start in RefSeq>, gene=...)`
   then `find_windows(prof)` for contiguous >=28 bp, >=90% id, <10% gap windows.
   Zero windows ⇒ region is hypervariable ⇒ flag genotype-restricted.

4. **Design guides** (all return list-of-dict; rank with `rank_guides`):
   - `design_cas12a(aln, prof)` — TTTV PAM, 20–23 nt spacer.
   - `design_cas13a(aln, prof)` — 28 nt, non-G PFS; rank with `require_pfs=True`.
   - `design_enfncas9(aln, prof)` — PAM-flexible, 22 nt; rank with `exact_weight=1.2`.
   `rank_guides(cands, topn=6, require_pfs=False, exact_weight=0.5, spacing=10)`
   returns a ranked DataFrame; `full_crRNA_5to3`/`full_sgRNA_5to3` already carry
   the scaffold appended (see `SCAFFOLDS`).

5. **RPA / RT-RPA primers.** For each anchor guide,
   `design_rpa_pairs(aln, prof, guide_center_nt=<genome_nt>, amp_min, amp_max, min_cov, is_rna=<True for RNA virus>)`.
   Returns a pair maximizing min(fwd,rev) <=2mm coverage with dimer/hairpin
   filters, plus `fwd_T7_variant` (for Cas13a IVT) and `fwd_FAM_variant` (for
   enFnCas9 quantitation). A single conserved amplicon can cover several nearby
   guides — de-duplicate primers when building the order sheet.

6. **Reporters.** `reporter_probes()` returns the standard collateral reporters:
   Cas12a poly-T ssDNA and Cas13a poly-U ssRNA, each in FAM/biotin (lateral-flow)
   and FAM/Iowa-Black-FQ (fluorescence) chemistries, plus the enFnCas9 FAM-amplicon
   quantitation note.

7. **Specificity QC.** Concatenate all guide/primer sequences into one FASTA, then
   `sdf, nsig = specificity_blast(query_fasta, offtarget_fasta, workdir)`.
   `nsig == 0` (no hit >=85% id AND >=80% oligo coverage) = clean.

8. **Assemble deliverables.** Save ranked guide CSVs, RPA primer CSV (with T7/FAM
   columns), reporter CSV, a de-duplicated order sheet (one row per unique physical
   oligo with a `serves` column), conservation figures, coverage heatmap, and a
   methods report. Confirm the exact enFnCas9 scaffold with the enzyme provider
   before synthesis (the bundled scaffold is FnCas9-derived and provisional).

## Constants
`SCAFFOLDS` (LbCas12a DR, LwaCas13a DR, enFnCas9 sgRNA scaffold — all 5'->3' RNA),
`T7_PROMOTER`, `FAM_5PRIME`. Small utilities: `gc`, `max_homopolymer`, `revcomp`,
`to_rna`.
