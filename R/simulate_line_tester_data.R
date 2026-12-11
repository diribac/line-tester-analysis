# =============================================================================
# Simulate a sorghum line x tester hybrid trial
# -----------------------------------------------------------------------------
# 12 female seed-parent lines (A/B-lines, L01-L12) x 4 male restorer testers
# (R-lines, T1-T4) = 48 hybrids, plus the 16 parents and 2 commercial check
# hybrids, tested in RCBD with 3 reps at 3 Kansas locations (594 plots).
#
# Genetics built into the simulation:
#   - additive effects of each parent -> general combining ability (GCA)
#   - heterotic groups: lines and testers each belong to group I or II;
#     crosses BETWEEN groups get extra heterosis -> specific combining ability (SCA)
#   - inbred parents yield far less than hybrids (heterosis), and are shorter
#     and later flowering, in realistic proportions
#
# All data are SIMULATED for teaching. Run from the project folder:
#   Rscript R/simulate_line_tester_data.R
# =============================================================================

set.seed(20261211)
dir.create("data", showWarnings = FALSE)

lines   <- sprintf("L%02d", 1:12)
testers <- paste0("T", 1:4)
envs    <- c("Manhattan", "Hays", "Garden City")
n_rep   <- 3

# Heterotic groups (true, unknown to the analysis)
line_group   <- setNames(rep(c("I", "II"), each = 6)[sample(12)], lines)
tester_group <- setNames(c("I", "I", "II", "II"), testers)

# Trait set-up: parent mean, hybrid mean, SD of additive effects, SD of SCA noise,
# heterotic-group bonus for between-group crosses, SD of GxE, SD of plot error
traits <- list(
  grain_yield_t_ha  = list(par = 4.2,  hyb = 6.4,  add = 0.35, sca = 0.18, bonus = 0.30, ge = 0.15, err = 0.40, d = 2),
  days_to_flowering = list(par = 72,   hyb = 67,   add = 2.2,  sca = 0.6,  bonus = -0.6, ge = 0.6,  err = 1.4,  d = 0),
  plant_height_cm   = list(par = 112,  hyb = 128,  add = 9,    sca = 3,    bonus = 3,    ge = 2.5,  err = 6,    d = 0)
)
env_shift <- list(grain_yield_t_ha = c(0.8, 0, -0.9), days_to_flowering = c(-2, 0, 2.5),
                  plant_height_cm = c(8, 0, -9))

# Genetic values of every entry, per trait
entries <- c(lines, testers, paste0(rep(lines, each = 4), "x", rep(testers, 12)), "CK1", "CK2")
geno <- list()
for (tr in names(traits)) {
  p <- traits[[tr]]
  a <- setNames(rnorm(16, 0, p$add), c(lines, testers))            # additive (GCA-related) effects
  v <- setNames(numeric(length(entries)), entries)
  v[lines]   <- p$par + a[lines] + rnorm(12, 0, p$add * 0.6)        # per se: additive + other inbred effects
  v[testers] <- p$par + a[testers] + rnorm(4, 0, p$add * 0.6)
  for (l in lines) for (t in testers) {
    bonus <- if (line_group[l] != tester_group[t]) p$bonus else -p$bonus
    v[paste0(l, "x", t)] <- p$hyb + a[l] + a[t] + bonus + rnorm(1, 0, p$sca)
  }
  cross_vals <- v[grepl("x", names(v))]
  v["CK1"] <- quantile(cross_vals, 0.80)                            # strong commercial check
  v["CK2"] <- quantile(cross_vals, 0.55)                            # average commercial check
  geno[[tr]] <- v
}

# ---- Plot data -------------------------------------------------------------------
rows <- list()
for (ei in seq_along(envs)) {
  ge <- lapply(traits, function(p) rnorm(length(entries), 0, p$ge))
  for (r in seq_len(n_rep)) {
    ord <- sample(length(entries))
    blk <- lapply(traits, function(p) rnorm(1, 0, p$err * 0.3))
    for (k in seq_along(ord)) {
      en <- entries[ord[k]]
      rec <- data.frame(environment = envs[ei], rep = r, plot = 1000 * ei + 100 * r + k, entry = en,
                        type = if (en %in% c("CK1", "CK2")) "check" else if (grepl("x", en)) "cross" else
                          if (en %in% lines) "line" else "tester",
                        line = if (grepl("x", en)) sub("x.*", "", en) else NA,
                        tester = if (grepl("x", en)) sub(".*x", "", en) else NA)
      for (tr in names(traits)) {
        p <- traits[[tr]]
        rec[[tr]] <- round(geno[[tr]][en] + env_shift[[tr]][ei] + ge[[tr]][ord[k]] + blk[[tr]] +
                             rnorm(1, 0, p$err), p$d)
      }
      rows[[length(rows) + 1]] <- rec
    }
  }
}
lt <- do.call(rbind, rows)
write.csv(lt, "data/line_tester_trial.csv", row.names = FALSE)
write.csv(data.frame(parent = c(lines, testers), role = c(rep("line (female)", 12), rep("tester (male)", 4)),
                     true_heterotic_group = c(line_group, tester_group)),
          "data/simulation_truth.csv", row.names = FALSE)
cat("Wrote data/line_tester_trial.csv:", nrow(lt), "plots,", length(entries), "entries,", length(envs), "environments\n")
