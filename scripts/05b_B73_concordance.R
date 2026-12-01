#!/usr/bin/env Rscript
# ==============================================================================
# 05b_B73_concordance.R
#
# B73 check-to-check Pearson r after removing each model's nuisance terms
# (M0 = no adjustment ... M5 = session + plate + spatial), with a permutation
# null so a rise in r can be told apart from what any covariate with the same
# df would do.
#
# Changes from archive/05_DE_B73_comparisons.R:
#   * same samples, genes, normalization and M0-M5 definitions as the DE
#     script (05_DE_setup.R; spatial form read from the DE run)
#   * adds M2 (plate) and M4 (session + spatial)
#   * permutation null: nuisance-matrix rows shuffled across samples
#     (N_PERM times), same df, class still protected
#   * main readout = within-plate minus between-plate gap; absolute r reported
#   * pair counts are printed, not hard-coded. NOTE: plate counts of B73s are
#     the same under old and corrected labels, so pair counts do not verify
#     labels; correlations from before the metadata fix are not comparable.
#
# Run AFTER 05a_DE_model_selection.R:  Rscript scripts/05b_B73_concordance.R
# Env: N_PERM (default 100)
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
source(file.path(Sys.getenv("PROJ", "."), "scripts", "05_DE_setup.R"))

OUT <- file.path(OUT_ROOT, "B73_correlations")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
N_PERM <- as.integer(Sys.getenv("N_PERM", "100"))
set.seed(2)

SPATIAL <- spatial_choice()
MODELS  <- model_terms(SPATIAL)
cat("Spatial form:", SPATIAL, "\n")

# Same 2,000 most-variable genes as the PCA in the DE script
top2k <- names(sort(apply(logcpm, 1, var), decreasing = TRUE))[1:min(2000, nrow(logcpm))]
X     <- logcpm[top2k, ]
protect <- model.matrix(~ 0 + class, data = meta)

b73 <- which(meta$class == "b73")
cat("B73 checks:", length(b73), " by plate:"); print(table(meta$plate[b73]))
pairs <- t(combn(b73, 2))
pair_type <- ifelse(meta$plate[pairs[, 1]] == meta$plate[pairs[, 2]], "Within plate", "Between plates")
print(table(pair_type))

b73_r <- function(E) {
  r <- cor(E[, b73])
  r[cbind(match(pairs[, 1], b73), match(pairs[, 2], b73))]
}
adjust <- function(nuis) if (is.null(nuis)) X else
  removeBatchEffect(X, covariates = nuis, design = protect)
summ <- function(r) c(within = median(r[pair_type == "Within plate"]),
                      between = median(r[pair_type == "Between plates"]),
                      all = median(r))

obs <- list(); null <- list()
for (m in names(MODELS)) {
  nuis <- nuisance_matrix(MODELS[[m]])
  r <- b73_r(adjust(nuis))
  obs[[m]] <- data.frame(model = m, pair_type = pair_type, r = r,
                         s1 = meta$sample_id[pairs[, 1]], s2 = meta$sample_id[pairs[, 2]])
  if (!is.null(nuis)) {
    null[[m]] <- t(replicate(N_PERM, summ(b73_r(adjust(nuis[sample(nrow(nuis)), , drop = FALSE])))))
  }
  cat(sprintf("  %-17s done\n", m))
}
obs_df <- bind_rows(obs) |> mutate(model = factor(model, levels = names(MODELS)))
write.csv(obs_df, file.path(OUT, "B73_pairwise_r_all_models.csv"), row.names = FALSE)

base <- summ(obs$M0_genotype$r)
tab <- bind_rows(lapply(names(MODELS), function(m) {
  s <- summ(obs[[m]]$r)
  out <- data.frame(model = m, df_removed = if (length(MODELS[[m]])) ncol(nuisance_matrix(MODELS[[m]])) else 0,
                    r_within = s["within"], r_between = s["between"], r_all = s["all"],
                    gap = s["within"] - s["between"], gain_all = s["all"] - base["all"])
  if (!is.null(null[[m]])) {
    nl <- null[[m]]
    out$null_gain_all_mean <- mean(nl[, "all"]) - base["all"]
    out$null_gain_all_95   <- quantile(nl[, "all"], 0.95) - base["all"]
    out$p_gain  <- (1 + sum(nl[, "all"] >= s["all"])) / (N_PERM + 1)
    out$null_gap_mean <- mean(nl[, "within"] - nl[, "between"])
  }
  out
}))
rownames(tab) <- NULL
cat("\nMedian B73 r by model (observed vs permutation null; gain = change from unadjusted):\n")
print(tab, digits = 3, row.names = FALSE)
write.csv(tab, file.path(OUT, "B73_correlation_summary_with_null.csv"), row.names = FALSE)

# Plot 1: r by model and pair type
p1 <- ggplot(obs_df, aes(model, r, fill = pair_type)) +
  geom_boxplot(outlier.size = 0.6, position = position_dodge(0.8)) +
  scale_fill_manual(values = c(`Within plate` = "#b5651d", `Between plates` = "grey70")) +
  labs(title = "B73 check-to-check Pearson r",
       subtitle = sprintf("%d B73 checks, %d pairs, top 2,000 variable genes", length(b73), nrow(pairs)),
       x = NULL, y = "Pearson r", fill = NULL) +
  theme_classic(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
ggsave(file.path(OUT, "B73_r_by_model.png"), p1, width = 9, height = 5, dpi = 300)

# Plot 2: observed gain vs permutation null
nd <- bind_rows(lapply(names(null), function(m)
  data.frame(model = m, gain = null[[m]][, "all"] - base["all"])))
nd$model <- factor(nd$model, levels = names(MODELS))
od <- tab |> filter(model != "M0_genotype") |> mutate(model = factor(model, levels = names(MODELS)))
p2 <- ggplot(nd, aes(gain)) + geom_histogram(bins = 30, fill = "grey70") +
  geom_vline(data = od, aes(xintercept = gain_all), colour = "#b5651d", linewidth = 1) +
  facet_wrap(~ model, scales = "free", nrow = 1) +
  labs(title = "Gain in median B73 r: observed (line) vs shuffled covariates of the same df (bars)",
       x = "change in median r vs unadjusted", y = "permutations") + theme_bw(base_size = 10)
ggsave(file.path(OUT, "B73_gain_vs_null.png"), p2, width = 14, height = 3.5, dpi = 300)

cat("\nDone. Outputs in", OUT, "\n")
