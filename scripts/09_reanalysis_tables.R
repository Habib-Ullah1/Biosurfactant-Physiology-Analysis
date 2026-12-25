# =============================================================================
# 09_reanalysis_tables.R
# Regenerates the four tables whose values no longer matched the manuscript
# after the 2026 reanalysis. Base R only, no package dependencies except
# lme4/lmerTest for the mixed model.
#
# Why these four:
#   module04_lmm_anova_interaction.csv  - the old fit silently dropped the nine
#       exp11 cells at 30 C (see 08_fix_exp11_days.R); refitted on the corrected
#       summary metrics.
#   module05_decoupling_spearman.csv    - the old table correlated the maximum
#       OD with the maximum delta-gamma/OD and counted the two repeated strain
#       series twice (n = 23). The manuscript correlates the time-course MEAN
#       delta-gamma/OD with the time-course MEAN OD, over 21 strains, repeats
#       averaged first.
#   module06_stress_gene_spearman.csv   - the old join matched only 12 strains, and
#       the count came from stress_genes_all.tsv, which holds no phrC. The manuscript
#       uses the Biosurfactant_reg column of bgc_stress_correlation.tsv.
#   module06_bgc_count_spearman.csv     - same join problem.
#
# The two module06 tables need the companion WGS pipeline's derived tables.
# These are now kept in this repository under data/wgs_inputs/, so nothing has
# to be set; WGS_INPUTS can still point elsewhere if you have newer copies.
# =============================================================================

WGS_INPUTS <- Sys.getenv("WGS_INPUTS", unset = "data/wgs_inputs")

m  <- read.csv("data/processed/master_dataset.csv", stringsAsFactors = FALSE)
s  <- read.csv("data/processed/summary_metrics.csv", stringsAsFactors = FALSE)
dir.create("tables/main", recursive = TRUE, showWarnings = FALSE)

# ---- 1. temperature x salinity interaction ----------------------------------
suppressMessages({library(lme4); library(lmerTest)})
d <- s[s$exp_type == "temp_salinity" & !is.na(s$max_delta_gamma_OD), ]
d$temperature <- factor(d$temperature, levels = c("4C","15C","30C"))
d$salinity_m  <- factor(d$salinity_m,  levels = c(0.5,1.0,1.5))
d$y <- log10(d$max_delta_gamma_OD + 1)
a <- anova(lmer(y ~ temperature*salinity_m + (1|strain) + (1|experiment),
                data = d, REML = TRUE), type = 3)
out <- data.frame(term = rownames(a), NumDF = a$NumDF, DenDF = round(a$DenDF,4),
                  F_value = round(a$`F value`,4), p_value = round(a$`Pr(>F)`,4),
                  n_cells = nrow(d))
write.csv(out, "tables/main/module04_lmm_anova_interaction.csv", row.names = FALSE)
cat("module04 interaction: F =", out$F_value[3], " p =", out$p_value[3],
    " on", nrow(d), "cells\n")

# ---- 2. OD / production decoupling, as defined in the manuscript ------------
t_only <- m[m$exp_type == "temp_only" & !is.na(m$delta_gamma_OD) & !is.na(m$od), ]
agg <- aggregate(cbind(delta_gamma_OD, od) ~ strain + temperature, t_only, mean)
rows <- lapply(c("4C","15C","30C"), function(tt) {
  v <- agg[agg$temperature == tt, ]
  ct <- suppressWarnings(cor.test(v$od, v$delta_gamma_OD, method = "spearman", exact = FALSE))
  data.frame(temperature = tt, rho = round(unname(ct$estimate),4),
             n = nrow(v), p_value = signif(ct$p.value,4),
             definition = "time-course mean delta-gamma/OD vs time-course mean OD")
})
dec <- do.call(rbind, rows)
write.csv(dec, "tables/main/module05_decoupling_spearman.csv", row.names = FALSE)
print(dec)

# ---- 3 and 4. genomic correlations ------------------------------------------
sg_file <- file.path(WGS_INPUTS, "bgc_stress_correlation.tsv")
if (!file.exists(sg_file)) {
  cat("\nWGS inputs not found at", WGS_INPUTS, "- the two module06 tables are left unchanged.\n")
} else {
  bs <- read.delim(sg_file, stringsAsFactors = FALSE)   # companion WGS pipeline

  # production = highest specific productivity at 4 C, with or without NaCl
  p4   <- s[s$temperature == "4C" & !is.na(s$max_delta_gamma_OD), ]
  prod <- tapply(p4$max_delta_gamma_OD, p4$strain, max)
  meta <- read.csv("data/processed/strain_metadata.csv", stringsAsFactors = FALSE)
  map  <- meta[!is.na(meta$wgs_code) & meta$wgs_code != "", c("strain_phys","wgs_code")]
  map$production <- as.numeric(prod[map$strain_phys])
  map <- map[!is.na(map$production), ]
  map$reg_genes <- bs$Biosurfactant_reg[match(map$wgs_code, bs$Isolate)]
  map$bgc_count <- bs$BGC_count[match(map$wgs_code, bs$Isolate)]

  ct <- suppressWarnings(cor.test(map$reg_genes, map$production,
                                  method = "spearman", exact = FALSE))
  t1 <- data.frame(gene_category = "Biosurfactant regulation (degU, spo0A, phrC)",
                   rho = round(unname(ct$estimate),4), p_value = signif(ct$p.value,4),
                   n = nrow(map))
  write.csv(t1, "tables/main/module06_stress_gene_spearman.csv", row.names = FALSE)
  print(t1)

  ct2 <- suppressWarnings(cor.test(map$bgc_count, map$production,
                                   method = "spearman", exact = FALSE))
  t2 <- data.frame(test = "Spearman, total BGC count vs production at 4 C",
                   rho = round(unname(ct2$estimate),4), p_value = signif(ct2$p.value,4),
                   n = nrow(map))
  write.csv(t2, "tables/main/module06_bgc_count_spearman.csv", row.names = FALSE)
  print(t2)
}
