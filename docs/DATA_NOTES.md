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

## 5. Things still open

- The figures under `figures/` and `results/` are the original thesis-chapter
  set. They do not correspond to the manuscript's figures and have not been
  regenerated.
- The raw Excel workbooks are still excluded by `.gitignore`.
- Modules 02 to 07 have not been re-run end to end since these corrections; only
  the four tables above were regenerated.
