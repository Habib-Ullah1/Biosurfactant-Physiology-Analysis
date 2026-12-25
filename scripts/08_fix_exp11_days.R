# =============================================================================
# 08_fix_exp11_days.R
# Data correction, December 2026. Base R only, no package dependencies.
#
# Two defects in experiment 11 (strains H5B, H5G, H2E-10C) are corrected here:
#
# 1. Day labels. The "Reading" column of the exp11 sheet was filled two blocks
#    per reading, the pattern used in exp7-exp10, which hold two strains each.
#    exp11 holds three, so the numbering advances too fast and runs out: 54 of
#    its 162 rows had no reading, and only 27 carried the right day. The sheet
#    is written in 18 blocks of 9 rows (3 strains x 3 salinities), the blocks
#    cycling 4C, 15C, 30C, so the day is fixed by position:
#        day = c(1,3,5,7,9,11)[(block - 1) %/% 3 + 1]
#    Under this reading OD rises with day in all 27 series.
#    Consequence of the old labels: no exp11 row was labelled day 1 at 30 C, so
#    the 30 C baseline never matched and all nine 30 C cells of exp11 were
#    silently dropped from every downstream analysis.
#
# 2. Copied OD values. At day 9 the OD triplicates of H5B and H2E-10C repeat
#    their day-5 values exactly, at every temperature and salinity, while the
#    surface tensions differ. Those 18 OD values cannot be recovered, so they
#    are set to missing rather than left wrong.
#
# Everything downstream of master_dataset.csv (baseline_st, delta_gamma,
# delta_gamma_OD, summary_metrics.csv) is recomputed here with the same rules
# as 01_build_master_dataset.R.
# =============================================================================

OD_MIN_THRESHOLD <- 0.01
DAYS <- c(1, 3, 5, 7, 9, 11)

m <- read.csv("data/processed/master_dataset.csv", stringsAsFactors = FALSE)
stopifnot(nrow(m[m$experiment == "exp11", ]) == 162)

# ---- 1. day labels -----------------------------------------------------------
i <- which(m$experiment == "exp11")                 # file order = sheet order
blk <- (seq_along(i) - 1) %/% 9 + 1
m$reading[i] <- (blk - 1) %/% 3 + 1
m$day[i]     <- DAYS[(blk - 1) %/% 3 + 1]

# ---- 2. copied OD values at day 9 for H5B and H2E-10C ------------------------
copied <- i[blk %in% 13:15 & m$strain[i] %in% c("H5B", "H2E-10C")]
stopifnot(length(copied) == 18)
m[copied, c("od", "od1", "od2", "od3")] <- NA

# ---- 3. recompute the derived columns ----------------------------------------
key <- paste(m$experiment, m$strain, m$temperature, m$salinity_m, sep = "\r")
d1  <- m$day == 1 & !is.na(m$day)
base <- tapply(m$st[d1], key[d1], function(v) mean(v, na.rm = TRUE))
m$baseline_st    <- as.numeric(base[key])
m$delta_gamma    <- m$baseline_st - m$st
m$delta_gamma_OD <- ifelse(!is.na(m$od) & m$od > OD_MIN_THRESHOLD,
                           m$delta_gamma / m$od, NA)

write.csv(m, "data/processed/master_dataset.csv", row.names = FALSE, na = "NA")
cat("master_dataset.csv rewritten:", nrow(m), "rows\n")

# ---- 4. rebuild summary_metrics.csv ------------------------------------------
auc_trap <- function(days, values) {
  ok <- !is.na(days) & !is.na(values)
  if (sum(ok) < 2) return(NA_real_)
  x <- days[ok]; y <- values[ok]; o <- order(x); x <- x[o]; y <- y[o]
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}
safe_max <- function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)

old <- read.csv("data/processed/summary_metrics.csv", stringsAsFactors = FALSE)
grp <- split(seq_len(nrow(m)), key)
rows <- lapply(grp, function(ix) {
  g <- m[ix, ]
  last <- if (all(is.na(g$day))) NA_integer_ else which.max(g$day)
  data.frame(experiment = g$experiment[1], exp_type = g$exp_type[1],
             strain = g$strain[1], temperature = g$temperature[1],
             salinity_m = g$salinity_m[1],
             max_delta_gamma    = safe_max(g$delta_gamma),
             max_delta_gamma_OD = safe_max(g$delta_gamma_OD),
             max_OD             = safe_max(g$od),
             final_st           = if (is.na(last)) NA else g$st[last],
             final_delta_gamma  = if (is.na(last)) NA else g$delta_gamma[last],
             AUC_delta_gamma    = auc_trap(g$day, g$delta_gamma),
             AUC_delta_gamma_OD = auc_trap(g$day, g$delta_gamma_OD),
             n_readings         = nrow(g),
             stringsAsFactors = FALSE)
})
s <- do.call(rbind, rows)

# CSI: mean AUC(delta_gamma/OD) at 4 C over 30 C, temperature-only cultures
t_only <- s[s$exp_type == "temp_only" & !is.na(s$AUC_delta_gamma_OD), ]
mean4  <- tapply(t_only$AUC_delta_gamma_OD[t_only$temperature == "4C"],
                 t_only$strain[t_only$temperature == "4C"], mean)
mean30 <- tapply(t_only$AUC_delta_gamma_OD[t_only$temperature == "30C"],
                 t_only$strain[t_only$temperature == "30C"], mean)
csi <- mean4[names(mean30)] / mean30
s$CSI <- as.numeric(csi[s$strain])
s$CSI_class <- ifelse(is.na(s$CSI), NA,
               ifelse(s$CSI > 1.5, "Cold-stimulated",
               ifelse(s$CSI < 0.7, "Warm-preferred", "Neutral")))

# columns carried over unchanged from the previous file
carry <- c("wgs_code","species","environment","has_lipopeptide_bgc",
           "bgc_type_lipopeptide","has_wgs","producer_class")
ref <- old[!duplicated(old$strain), c("strain", carry)]
s <- merge(s, ref, by = "strain", all.x = TRUE, sort = FALSE)
s <- s[order(match(paste(s$experiment, s$strain, s$temperature, s$salinity_m),
                   paste(old$experiment, old$strain, old$temperature, old$salinity_m))), ]
s <- s[, names(old)]
write.csv(s, "data/processed/summary_metrics.csv", row.names = FALSE, na = "NA")
cat("summary_metrics.csv rewritten:", nrow(s), "rows\n")
