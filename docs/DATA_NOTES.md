# Data notes and corrections

December 2026. Everything here was found while checking this repository against
the manuscript it supports. Nothing has been deleted; the corrections are made
by the two scripts named below, which can be read and re-run.

## 1. One lipopeptide family, not two

The earlier pipeline split the producers into "Lichenysin" and "Surfactin"
carriers. The 2026 reanalysis of the LC-MS data showed a single surfactin-family
cluster, a pumilacidin-type [Ile7] surfactin, in all nine producing strains. The
split was an annotation artefact.

Every occurrence of the old labels has been replaced with `Surfactin-family` in
`scripts/00_config.R`, `data/processed/master_dataset.csv`,
`data/processed/strain_metadata.csv`, `data/processed/summary_metrics.csv`,
`tables/main/module05_strain_classification.csv` and the figure labels in
`scripts/06_genomic_integration.R` and `scripts/07_manuscript_figures.R`.

`tables/main/module06_lipopeptide_comparison.csv` compared the two groups and is
therefore **superseded**. It is left in place only so that nothing silently
disappears from the record.

## 2. Experiment 11: wrong day labels

`exp11 raw data` in the salinity workbook is written as 18 blocks of nine rows
(three strains x three salinities), the blocks cycling 4 C, 15 C, 30 C, six
cycles in all, so the day of each block is fixed by its position:

    day = c(1, 3, 5, 7, 9, 11)[(block - 1) %/% 3 + 1]

The sheet's own `Reading` column was filled two blocks per reading, the pattern
used in exp7 to exp10, which hold two strains each rather than three. The
numbering therefore advanced too fast and ran out: 54 of the 162 rows had no
reading at all, and only 27 carried the right day. Under the positional reading
above, OD rises with day in all 27 strain x temperature x salinity series.

**This had a silent consequence.** No exp11 row was labelled day 1 at 30 C, so
the day-1 baseline for 30 C never matched, `delta_gamma` was missing for every
30 C row of exp11, and all nine of its 30 C cells were dropped from every
downstream analysis without warning.

Corrected by `scripts/08_fix_exp11_days.R`, which also recomputes `baseline_st`,
`delta_gamma`, `delta_gamma_OD` and the whole of `summary_metrics.csv` using the
same rules as `scripts/01_build_master_dataset.R`.

## 3. Experiment 11: copied OD values at day 9

At day 9 the OD triplicates of H5B (QB11) and H2E-10C (QB12) repeat their day-5
values exactly, at every temperature and salinity, while the surface tensions
differ. The original plate readings for those 18 rows are not recoverable from
the workbook, so `od`, `od1`, `od2` and `od3` are set to missing there rather
than left wrong. H5G (QB10) is unaffected.

## 4. Tables regenerated

`scripts/09_reanalysis_tables.R` rewrites four tables whose values no longer
matched the manuscript. The two module06 tables need the companion WGS
pipeline's outputs, which this repository does not hold; set the `WGS_INPUTS`
environment variable to a local copy before running it.

| table | before | after |
|---|---|---|
| `module04_lmm_anova_interaction.csv` | F(4, 70.3) = 1.858, p = 0.128, 90 cells | F(4, 80) = 1.276, p = 0.286, 99 cells |
| `module05_decoupling_spearman.csv` | rho -0.347 / -0.748 / -0.410, n = 23 | rho -0.425 / -0.825 / -0.547, n = 21 |
| `module06_stress_gene_spearman.csv` | rho 0.874, n = 12 | rho 0.848, n = 17 |
| `module06_bgc_count_spearman.csv` | rho 0.053, n = 12 | rho -0.065, n = 17 |

The interaction changed because the nine 30 C cells of exp11 are no longer
dropped; it remains far from significance either way. The decoupling table
changed because the manuscript correlates the time-course **mean** specific
productivity against the time-course **mean** OD over 21 strains, with the two
repeated strain series averaged first, whereas the old table correlated maxima
and counted those repeats twice. The two module06 tables changed because the old
join matched only 12 of the 17 strains that have both a genome and physiology,
and because the regulatory gene count comes from the `Biosurfactant_reg` column
of the companion pipeline's `bgc_stress_correlation.tsv`.

Modules 02 to 07 write three of these four tables from their older definitions,
so `09_reanalysis_tables.R` has to run after them, not before. `jobs/run_analysis.sh`
now runs them in that order.

## 5. Removed and renamed

- `tables/main/module06_lipopeptide_comparison.csv` has been removed. It was
  written when the lipopeptide cluster was split between a "Lichenysin" and a
  "Surfactin" label, and compared the two groups. With the corrected single
  identification there is nothing left to compare, and the file's two rows both
  carried the same label.
- The `figures/` directory has been removed. The scripts recreate it; the
  manuscript's own figures are held with the manuscript.
- The WGS input tables still use the pre-reanalysis labels: a `Lichenysin`
  column in `bgc_type_matrix.tsv`, `BGC_lipopeptide_type` in
  `strain_metadata_all21.tsv` and `BGC_key` in `bgc_complete_table.tsv`.
  `06_genomic_integration.R` relabels them `Surfactin-family` on read, so the
  old name survives in those inputs and in the script, but in no output.

## 6. Re-run, 2026-12-25

Modules 02 to 07 were re-run end to end against the corrected data, then 09.
The tables from modules 02, 04 and 05 changed where the exp11 correction feeds
into them (descriptive statistics by salinity, the Bliss synergy table, which
now covers 11 strains instead of 8, the module 04 pairwise tables and strain
profiles, the cluster assignments and the per-strain classification) and have
been updated. Modules 03, 06 and 09 reproduced their committed tables exactly.

Two things had to be fixed for the scripts to run at all:

- Recent versions of **mclust** export a `count()` that masks `dplyr::count()`,
  which made modules 02 and 05 fail with "unimplemented type 'list'". The calls
  are now written `dplyr::count()`.
- `saveRDS()` does not create folders, so with `results/` untracked a fresh
  clone failed at the first save. `00_config.R` now creates the output folders.

## 7. The Qaidam versus marine p-value

`06_genomic_integration.R` called `wilcox.test(..., exact = FALSE)` for this
comparison, which gives the normal approximation with a continuity correction,
p = 0.0376. With 14 Qaidam strains against 3 marine ones that approximation is
not appropriate, and the manuscript reports the exact test: Mann-Whitney
U = 38 (W = 4), p = 0.0324, which rounds to the p = 0.03 printed there. The
script now runs the exact test, and `module06_environment_comparison.csv`
carries the test, W, U and the p-value beside the medians so it can be checked.
The BGC-positive versus BGC-negative test is unaffected: exact p = 0.0592 and
approximate p = 0.0606 both round to the 0.06 the manuscript gives.

## 8. Things still open

- The raw Excel workbooks are still excluded by `.gitignore`.
- The pipeline that produces the WGS inputs is private, but its six derived
  tables are now included under `data/wgs_inputs/` (about 96 KB, counts and
  genome statistics only, no sequences), so modules 06 and 09 run from a clone.
  The genomes behind them are public under BioProject PRJNA1575365.
- `strain_metadata_all21.tsv` carries the per-genome `Contamination_pct` values
  from the assembly QC. These are the numbers the manuscript's Table S1
  contamination column should agree with.
- No licence has been chosen, so nothing here is yet reusable by others.
