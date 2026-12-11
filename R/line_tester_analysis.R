# =============================================================================
# Line x tester analysis for sorghum hybrid breeding (Kempthorne 1957)
# -----------------------------------------------------------------------------
#  1. ANOVA: entries split into parents, crosses and parents-vs-crosses;
#     crosses split into lines, testers and line x tester (+ interactions with
#     environments); proportional contributions
#  2. General (GCA) and specific (SCA) combining ability effects with t-tests
#  3. Genetic variance components from a mixed model (lme4): GCA and SCA
#     variances, additive and dominance variance, Baker's ratio, degree of dominance
#  4. Heterosis: mid-parent, better-parent and standard (vs best check)
#  5. Heterotic grouping of the female lines from SCA effects
#  6. How well do GCA effects and parent per se performance predict hybrids?
#
# All methods are written out in base R + lme4 so every formula is visible.
# Data: data/line_tester_trial.csv (SIMULATED, made by R/simulate_line_tester_data.R)
# Run from the project folder:   Rscript R/line_tester_analysis.R
# Packages: ggplot2, lme4
# =============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(lme4) })
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
theme_set(theme_bw(base_size = 12))
save_csv <- function(x, f) write.csv(x, file.path("results", f), row.names = FALSE)

d <- read.csv("data/line_tester_trial.csv")
truth <- read.csv("data/simulation_truth.csv")
TRAITS <- c(grain_yield_t_ha = "Grain yield (t/ha)", days_to_flowering = "Days to flowering",
            plant_height_cm = "Plant height (cm)")
HIGHER_IS_BETTER <- c(grain_yield_t_ha = TRUE, days_to_flowering = FALSE, plant_height_cm = TRUE)

d$environment <- factor(d$environment); d$rep <- factor(d$rep); d$entry <- factor(d$entry)
lines <- sort(unique(na.omit(d$line))); testers <- sort(unique(na.omit(d$tester)))
nl <- length(lines); nt <- length(testers)
ne <- nlevels(d$environment); nr <- nlevels(d$rep); n_obs <- ne * nr      # plots per entry
cat(sprintf("Trial: %d lines x %d testers = %d crosses, %d parents, %d checks; %d environments x %d reps\n",
            nl, nt, nl * nt, nl + nt, sum(grepl("^CK", levels(d$entry))), ne, nr))

lt <- subset(d, type != "check")                       # line x tester analysis excludes the checks
lt$entry <- droplevels(lt$entry)
crosses <- subset(lt, type == "cross")
crosses$line <- factor(crosses$line); crosses$tester <- factor(crosses$tester)

# Find an ANOVA row by its terms in any order (R may write "environment:entry" or "entry:environment")
row_of <- function(tab, term) {
  key <- function(x) vapply(strsplit(trimws(x), ":"), function(v) paste(sort(v), collapse = ":"), "")
  tab[match(key(term), key(rownames(tab))), , drop = FALSE]
}

anova_rows <- list(); gca_rows <- list(); sca_rows <- list(); vc_rows <- list()
het_rows <- list(); pred_rows <- list(); contrib_rows <- list()

for (tr in names(TRAITS)) {
  cat("\n================", TRAITS[[tr]], "================\n")
  y <- lt[[tr]]

  # ---------------------------------------------------------------------------
  # 1. ANOVA with the line x tester partition
  # ---------------------------------------------------------------------------
  full <- anova(lm(y ~ environment + environment:rep + entry + entry:environment, data = lt))
  ms_err <- full["Residuals", "Mean Sq"]; df_err <- full["Residuals", "Df"]

  m_entry <- tapply(y, lt$entry, mean)                # entry means over environments and reps
  is_cross <- grepl("x", names(m_entry))
  ss_entries <- n_obs * sum((m_entry - mean(m_entry))^2)
  ss_parents <- n_obs * sum((m_entry[!is_cross] - mean(m_entry[!is_cross]))^2)
  ss_crosses <- n_obs * sum((m_entry[is_cross] - mean(m_entry[is_cross]))^2)
  ss_pvc     <- ss_entries - ss_parents - ss_crosses

  ca <- anova(lm(crosses[[tr]] ~ environment + environment:rep + line * tester +
                   line:environment + tester:environment + line:tester:environment, data = crosses))
  get <- function(term, col) row_of(ca, term)[[col]]
  fget <- function(term, col) row_of(full, term)[[col]]
  ms_l <- get("line", "Mean Sq"); ms_t <- get("tester", "Mean Sq"); ms_lt <- get("line:tester", "Mean Sq")

  tab <- data.frame(
    source = c("Environments", "Entries", "  Parents", "  Parents vs crosses", "  Crosses",
               "    Lines", "    Testers", "    Lines x testers", "Entries x environments",
               "    Lines x environments", "    Testers x environments", "    Lines x testers x environments",
               "Error"),
    df = c(full["environment", "Df"], length(m_entry) - 1, sum(!is_cross) - 1, 1, sum(is_cross) - 1,
           nl - 1, nt - 1, (nl - 1) * (nt - 1), fget("entry:environment", "Df"),
           get("line:environment", "Df"), get("environment:tester", "Df"),
           get("line:tester:environment", "Df"), df_err),
    SS = c(full["environment", "Sum Sq"], ss_entries, ss_parents, ss_pvc, ss_crosses,
           get("line", "Sum Sq"), get("tester", "Sum Sq"), get("line:tester", "Sum Sq"),
           fget("entry:environment", "Sum Sq"), get("line:environment", "Sum Sq"),
           get("environment:tester", "Sum Sq"), get("line:tester:environment", "Sum Sq"),
           full["Residuals", "Sum Sq"]))
  tab$MS <- tab$SS / tab$df
  # Lines and testers are tested against line x tester (Kempthorne); everything else against error
  denom <- ifelse(tab$source %in% c("    Lines", "    Testers"), ms_lt, ms_err)
  denom_df <- ifelse(tab$source %in% c("    Lines", "    Testers"), (nl - 1) * (nt - 1), df_err)
  tab$F <- ifelse(tab$source %in% c("Environments", "Error"), NA, tab$MS / denom)
  tab$p <- pf(tab$F, tab$df, denom_df, lower.tail = FALSE)
  tab$sig <- cut(tab$p, c(-1, 0.001, 0.01, 0.05, 1), c("***", "**", "*", "ns"))
  print(data.frame(source = tab$source, df = tab$df, MS = signif(tab$MS, 4), F = round(tab$F, 2), sig = tab$sig),
        row.names = FALSE)
  anova_rows[[tr]] <- data.frame(trait = tr, tab[, c("source", "df")], SS = signif(tab$SS, 5),
                                 MS = signif(tab$MS, 5), F = round(tab$F, 3), p = signif(tab$p, 3), sig = tab$sig)

  contrib <- 100 * c(get("line", "Sum Sq"), get("tester", "Sum Sq"), get("line:tester", "Sum Sq")) / ss_crosses
  contrib_rows[[tr]] <- data.frame(trait = tr, lines_pct = round(contrib[1], 1), testers_pct = round(contrib[2], 1),
                                   line_x_tester_pct = round(contrib[3], 1))
  cat(sprintf("Contribution to crosses SS: lines %.1f%%, testers %.1f%%, lines x testers %.1f%%\n",
              contrib[1], contrib[2], contrib[3]))

  # ---------------------------------------------------------------------------
  # 2. GCA and SCA effects (from cross means over environments)
  # ---------------------------------------------------------------------------
  X <- tapply(crosses[[tr]], list(crosses$line, crosses$tester), mean)   # lines x testers table
  grand <- mean(X)
  gca_l <- rowMeans(X) - grand; gca_t <- colMeans(X) - grand
  sca <- sweep(sweep(X, 1, rowMeans(X)), 2, colMeans(X)) + grand
  se_l <- sqrt(ms_err / (n_obs * nt)); se_t <- sqrt(ms_err / (n_obs * nl)); se_s <- sqrt(ms_err / n_obs)
  p_of <- function(est, se) 2 * pt(-abs(est / se), df_err)
  gca_rows[[tr]] <- data.frame(trait = tr, parent = c(lines, testers),
                               role = c(rep("line", nl), rep("tester", nt)),
                               per_se_mean = round(m_entry[c(lines, testers)], 3),
                               GCA = round(c(gca_l, gca_t), 3), SE = round(c(rep(se_l, nl), rep(se_t, nt)), 3),
                               p = signif(p_of(c(gca_l, gca_t), c(rep(se_l, nl), rep(se_t, nt))), 3))
  sca_rows[[tr]] <- data.frame(trait = tr, line = rep(lines, nt), tester = rep(testers, each = nl),
                               cross_mean = round(as.vector(X), 3), SCA = round(as.vector(sca), 3),
                               SE = round(se_s, 3), p = signif(p_of(as.vector(sca), se_s), 3))

  # ---------------------------------------------------------------------------
  # 3. Variance components (mixed model on the crosses)
  # ---------------------------------------------------------------------------
  mm <- suppressMessages(lmer(crosses[[tr]] ~ environment + (1 | environment:rep) + (1 | line) + (1 | tester) +
               (1 | line:tester) + (1 | line:environment) + (1 | tester:environment) +
               (1 | line:tester:environment), data = crosses))   # zero variances are reported as 0
  vc <- as.data.frame(VarCorr(mm)); v <- setNames(vc$vcov, vc$grp)
  s2gca <- (v["line"] + v["tester"]) / 2                     # average GCA variance
  s2sca <- v["line:tester"]
  # Inbred parents (F = 1): sigma2_A = 2 x sigma2_GCA (per parent), sigma2_D = sigma2_SCA
  s2A <- 2 * s2gca; s2D <- s2sca
  vc_rows[[tr]] <- data.frame(trait = tr, var_GCA_lines = v["line"], var_GCA_testers = v["tester"],
                              var_SCA = s2sca, var_additive = s2A, var_dominance = s2D,
                              bakers_ratio = 2 * s2gca / (2 * s2gca + s2sca),
                              degree_of_dominance = sqrt(s2D / s2A),
                              narrow_sense_h2_cross_means = s2A / (s2A + s2D + v["line:tester:environment"] / ne +
                                                                    v["Residual"] / n_obs),
                              row.names = NULL)
  cat(sprintf("var(GCA) lines = %.4f, testers = %.4f, var(SCA) = %.4f, Baker's ratio = %.2f\n",
              v["line"], v["tester"], s2sca, vc_rows[[tr]]$bakers_ratio))

  # ---------------------------------------------------------------------------
  # 4. Heterosis (on means over environments)
  # ---------------------------------------------------------------------------
  ck <- tapply(d[[tr]][d$type == "check"], droplevels(d$entry[d$type == "check"]), mean)
  best_check <- if (HIGHER_IS_BETTER[tr]) max(ck) else min(ck)
  for (l in lines) for (t in testers) {
    f1 <- X[l, t]; p1 <- m_entry[l]; p2 <- m_entry[t]
    mp <- (p1 + p2) / 2; bp <- if (HIGHER_IS_BETTER[tr]) max(p1, p2) else min(p1, p2)
    het_rows[[length(het_rows) + 1]] <- data.frame(
      trait = tr, cross = paste0(l, "x", t), F1 = f1, mid_parent = mp, better_parent = bp,
      MPH_pct = 100 * (f1 - mp) / mp, BPH_pct = 100 * (f1 - bp) / bp,
      standard_heterosis_pct = 100 * (f1 - best_check) / best_check,
      MPH_p = 2 * pt(-abs((f1 - mp) / sqrt(3 * ms_err / (2 * n_obs))), df_err),
      BPH_p = 2 * pt(-abs((f1 - bp) / sqrt(2 * ms_err / n_obs)), df_err),
      SH_p  = 2 * pt(-abs((f1 - best_check) / sqrt(2 * ms_err / n_obs)), df_err))
  }

  # ---------------------------------------------------------------------------
  # 6. Predicting hybrids: GCA sum vs mid-parent per se performance
  # ---------------------------------------------------------------------------
  gca_sum <- outer(gca_l, gca_t, "+") + grand
  mid_par <- outer(m_entry[lines], m_entry[testers], "+") / 2
  pred_rows[[tr]] <- data.frame(trait = tr,
                                r_hybrid_vs_GCA_sum = round(cor(as.vector(X), as.vector(gca_sum)), 3),
                                r_hybrid_vs_midparent = round(cor(as.vector(X), as.vector(mid_par)), 3))
}

anova_out <- do.call(rbind, anova_rows); save_csv(anova_out, "anova_line_x_tester.csv")
contrib <- do.call(rbind, contrib_rows); save_csv(contrib, "proportional_contributions.csv")
gca <- do.call(rbind, gca_rows); save_csv(gca, "gca_effects.csv")
sca <- do.call(rbind, sca_rows); save_csv(sca, "sca_effects.csv")
vcomp <- do.call(rbind, vc_rows); vcomp[, -1] <- signif(vcomp[, -1], 4); save_csv(vcomp, "genetic_variance_components.csv")
het <- do.call(rbind, het_rows); het[, -(1:2)] <- signif(het[, -(1:2)], 4); save_csv(het, "heterosis.csv")
pred <- do.call(rbind, pred_rows); save_csv(pred, "hybrid_prediction.csv")

cat("\nGenetic variance components:\n"); print(vcomp, row.names = FALSE)
cat("\nPredicting hybrid means:\n"); print(pred, row.names = FALSE)

# -----------------------------------------------------------------------------
# Summary tables for grain yield
# -----------------------------------------------------------------------------
gy_gca <- subset(gca, trait == "grain_yield_t_ha")
cat("\nGCA effects for grain yield (sorted):\n")
print(gy_gca[order(-gy_gca$GCA), c("parent", "role", "per_se_mean", "GCA", "SE", "p")], row.names = FALSE)

gy_het <- subset(het, trait == "grain_yield_t_ha")
gy_sca <- subset(sca, trait == "grain_yield_t_ha")
top <- merge(gy_het, transform(gy_sca, cross = paste0(line, "x", tester))[, c("cross", "SCA")], by = "cross")
top <- top[order(-top$F1), ][1:10, c("cross", "F1", "SCA", "MPH_pct", "BPH_pct", "standard_heterosis_pct", "SH_p")]
cat("\nTop 10 hybrids for grain yield:\n"); print(top, row.names = FALSE)
save_csv(top, "top10_hybrids_grain_yield.csv")
het_summary <- aggregate(cbind(MPH_pct, BPH_pct, standard_heterosis_pct) ~ trait, het,
                         function(v) round(mean(v), 1))
cat("\nMean heterosis (%):\n"); print(het_summary, row.names = FALSE)
save_csv(het_summary, "heterosis_summary.csv")

# -----------------------------------------------------------------------------
# 5. Heterotic grouping of lines from SCA (grain yield)
# -----------------------------------------------------------------------------
# Crosses between heterotic groups show positive SCA; crosses within a group show
# negative SCA. Each line joins the group of the testers it combines WORST with.
tester_grp <- c(T1 = "I", T2 = "I", T3 = "II", T4 = "II")       # known groups of the testers
S <- tapply(gy_sca$SCA, list(gy_sca$line, gy_sca$tester), mean)
mean_sca_by_grp <- sapply(c("I", "II"), function(g) rowMeans(S[, names(tester_grp)[tester_grp == g], drop = FALSE]))
assigned <- c("I", "II")[apply(mean_sca_by_grp, 1, which.min)]
grouping <- data.frame(line = rownames(S), mean_SCA_with_group_I = round(mean_sca_by_grp[, "I"], 3),
                       mean_SCA_with_group_II = round(mean_sca_by_grp[, "II"], 3), assigned_group = assigned,
                       true_group = truth$true_heterotic_group[match(rownames(S), truth$parent)])
grouping$correct <- grouping$assigned_group == grouping$true_group
cat(sprintf("\nHeterotic grouping from SCA: %d of %d lines assigned correctly\n", sum(grouping$correct), nl))
print(grouping, row.names = FALSE)
save_csv(grouping, "heterotic_groups.csv")

# -----------------------------------------------------------------------------
# Figures
# -----------------------------------------------------------------------------
gca$label <- TRAITS[gca$trait]
gca$significant <- ifelse(gca$p < 0.05, "p < 0.05", "ns")
yield_order <- gy_gca$parent[order(gy_gca$GCA)]               # sort every panel by grain yield GCA
gca$parent_f <- factor(gca$parent, levels = yield_order)
g <- ggplot(gca, aes(parent_f, GCA, fill = role, alpha = significant)) +
  geom_col() + geom_errorbar(aes(ymin = GCA - SE, ymax = GCA + SE), width = 0.3, alpha = 1) +
  geom_hline(yintercept = 0) + coord_flip() + facet_wrap(~label, scales = "free_x") +
  scale_fill_manual(values = c(line = "#2166AC", tester = "#D6604D")) +
  scale_alpha_manual(values = c("p < 0.05" = 1, ns = 0.35)) +
  labs(x = "Parent (sorted by GCA for grain yield)", y = "GCA effect (+/- SE)", fill = NULL, alpha = NULL,
       title = "General combining ability of lines and testers",
       subtitle = "Faded bars are not significant. For flowering, negative GCA = earlier (desirable)")
ggsave("figures/gca_effects.png", g, width = 11, height = 6, dpi = 150)

gy_sca$sig <- ifelse(gy_sca$p < 0.05, "*", "")
gy_sca$line <- factor(gy_sca$line, levels = grouping$line[order(grouping$assigned_group, grouping$line)])
g <- ggplot(gy_sca, aes(tester, line, fill = SCA)) + geom_tile(colour = "white") +
  geom_text(aes(label = paste0(sprintf("%.2f", SCA), sig)), size = 3.2) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", name = "SCA") +
  labs(x = "Tester (T1, T2 = group I; T3, T4 = group II)", y = "Line (ordered by assigned heterotic group)",
       title = "SCA effects for grain yield", subtitle = "* significant at p < 0.05; blue = good specific combination")
ggsave("figures/sca_heatmap_grain_yield.png", g, width = 7, height = 7, dpi = 150)

het$label <- TRAITS[het$trait]
het_long <- rbind(data.frame(label = het$label, type = "Mid-parent", value = het$MPH_pct),
                  data.frame(label = het$label, type = "Better-parent", value = het$BPH_pct),
                  data.frame(label = het$label, type = "Standard (vs best check)", value = het$standard_heterosis_pct))
het_long$type <- factor(het_long$type, levels = c("Mid-parent", "Better-parent", "Standard (vs best check)"))
g <- ggplot(het_long, aes(type, value, fill = type)) + geom_hline(yintercept = 0) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) + geom_jitter(width = 0.15, size = 0.9, alpha = 0.6) +
  facet_wrap(~label, scales = "free_y") + guides(fill = "none") +
  labs(x = NULL, y = "Heterosis (%)", title = "Heterosis in the 48 hybrids") +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave("figures/heterosis.png", g, width = 11, height = 5, dpi = 150)

gy_X <- tapply(crosses$grain_yield_t_ha, list(crosses$line, crosses$tester), mean)
gyl <- subset(gy_gca, role == "line"); gyt <- subset(gy_gca, role == "tester")
pd <- data.frame(cross = paste0(rep(rownames(gy_X), nt), "x", rep(colnames(gy_X), each = nl)),
                 hybrid = as.vector(gy_X),
                 gca_sum = as.vector(outer(gyl$GCA, gyt$GCA, "+")) + mean(gy_X),
                 mid_parent = as.vector(outer(gyl$per_se_mean, gyt$per_se_mean, "+")) / 2)
pl <- rbind(data.frame(predictor = sprintf("GCA(line) + GCA(tester)   r = %.2f", cor(pd$hybrid, pd$gca_sum)),
                       x = pd$gca_sum, y = pd$hybrid),
            data.frame(predictor = sprintf("Mid-parent per se yield   r = %.2f", cor(pd$hybrid, pd$mid_parent)),
                       x = pd$mid_parent, y = pd$hybrid))
g <- ggplot(pl, aes(x, y)) + geom_point(colour = "#2166AC") +
  geom_smooth(method = "lm", formula = y ~ x, colour = "grey30") + facet_wrap(~predictor, scales = "free_x") +
  labs(x = "Predictor (t/ha)", y = "Hybrid grain yield (t/ha)",
       title = "What predicts hybrid yield?", subtitle = "Combining ability beats the parents' own yield")
ggsave("figures/hybrid_prediction.png", g, width = 10, height = 4.5, dpi = 150)

cat("\nDone. Tables are in results/ and figures are in figures/.\n")
