#!/usr/bin/env Rscript
# ==============================================================================
# 05d_candidate_genes.R
#
# Candidate genes: expression in B73 vs RIL vs NIL, overall (M5-adjusted) and by
# chamber run (unadjusted), group-1 sessions, same samples/normalization as the
# DE (05_DE_setup.R).
#
#   candidate_genes_summary.csv   - per gene: filter status, detection, class
#                                   means (M5-adjusted log2CPM + CPM), B73
#                                   percentile, M5 contrasts (logFC, FDR)
#   candidate_genes_by_run.csv    - class x chamber-run means (TMM log2CPM, SE, n)
#   candidate_genes_by_run.png    - one panel per gene: mean +/- SE by run & class
#   candidate_genes_adjusted.png  - one panel per gene: M5-adjusted values per plant
#
# Run after 05a_DE_model_selection.R:  Rscript scripts/05d_candidate_genes.R
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
source(file.path(Sys.getenv("PROJ", "."), "scripts", "05_DE_setup.R"))
OUT <- file.path(OUT_ROOT, "candidates")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cands <- c(
  "Zm00001eb121780" = "hpc1",       "Zm00001eb250480" = "lpcat",
  "Zm00001eb381970" = "dgatii2",    "Zm00001eb314300" = "Zm00001eb314300",
  "Zm00001eb313310" = "mgd1 (o5)",  "Zm00001eb258130" = "mgd2/3",
  "Zm00001eb202120" = "dgd2",       "Zm00001eb297970" = "sqd2",
  "Zm00001eb399680" = "nmx",        "Zm00001eb142500" = "ICE1",
  "Zm00001eb031860" = "DREB1a",     "Zm00001eb269420" = "DREB1.7")
lab <- function(id) ifelse(cands[id] == id, id, paste0(cands[id], "\n", id))

# Unfiltered TMM log2CPM for the analysis samples (so filtered-out genes still show)
y_all <- calcNormFactors(DGEList(counts), method = "TMM")
lc_all <- cpm(y_all, log = TRUE, prior.count = 2)
cpm_all <- cpm(y_all)
present <- names(cands) %in% rownames(lc_all)
if (!all(present)) cat("Not in count matrix:", names(cands)[!present], "\n")
ids <- names(cands)[present]

# M5-adjusted values (filtered genes): nuisance removed, class protected
MODELS <- model_terms(spatial_choice())
nuis <- nuisance_matrix(MODELS$M5_full)
adj <- removeBatchEffect(logcpm, covariates = nuis, design = model.matrix(~ 0 + class, data = meta))
b73 <- meta$class == "b73"
b73_mean_all <- rowMeans(adj[, b73])
pctile <- 100 * rank(b73_mean_all) / length(b73_mean_all)

# M5 contrast results
res <- readRDS(file.path(OUT_ROOT, "all_gene_results_long.rds")) |>
  filter(model == "M5_full", gene_id %in% ids) |>
  select(gene_id, comparison, logFC, FDR) |>
  pivot_wider(names_from = comparison, values_from = c(logFC, FDR))

summ <- bind_rows(lapply(ids, function(g) {
  pass <- g %in% rownames(adj)
  v <- if (pass) adj[g, ] else lc_all[g, ]
  cm <- tapply(v, meta$class, mean)
  ci <- 1.96 * sd(v[b73]) / sqrt(sum(b73))
  data.frame(gene = cands[g], gene_id = g, passed_expression_filter = pass,
             B73_plants_detected = sprintf("%d/%d", sum(counts[g, b73] > 0), sum(b73)),
             B73_log2CPM = cm["b73"], B73_95CI = sprintf("%.2f-%.2f", cm["b73"] - ci, cm["b73"] + ci),
             NIL_log2CPM = cm["nil"], RIL_log2CPM = cm["ril"],
             B73_CPM = 2^cm["b73"], NIL_CPM = 2^cm["nil"], RIL_CPM = 2^cm["ril"],
             B73_percentile = if (pass) pctile[g] else NA)
})) |> left_join(res, by = "gene_id")
rownames(summ) <- NULL
write.csv(summ, file.path(OUT, "candidate_genes_summary.csv"), row.names = FALSE)
print(summ |> mutate(across(where(is.numeric), ~ signif(.x, 3))), row.names = FALSE)

# By chamber run (unadjusted TMM log2CPM): that is the point of splitting by run
long <- data.frame(t(lc_all[ids, , drop = FALSE]), check.names = FALSE) |>
  mutate(class = toupper(as.character(meta$class)), run = meta$chamber_run) |>
  pivot_longer(all_of(ids), names_to = "gene_id", values_to = "log2CPM")
by_run <- long |> group_by(gene_id, run, class) |>
  summarise(n = n(), mean = mean(log2CPM), se = sd(log2CPM) / sqrt(n), .groups = "drop") |>
  mutate(gene = cands[gene_id])
write.csv(by_run, file.path(OUT, "candidate_genes_by_run.csv"), row.names = FALSE)

cls_cols <- c(B73 = "#c2611f", NIL = "#4F7A8C", RIL = "#1F3B4D")
by_run$panel <- factor(lab(by_run$gene_id), levels = lab(ids))
p1 <- ggplot(by_run, aes(run, mean, colour = class, group = class)) +
  geom_line(position = position_dodge(0.3), linewidth = 0.6) +
  geom_pointrange(aes(ymin = mean - se, ymax = mean + se), position = position_dodge(0.3), size = 0.35) +
  scale_colour_manual(values = cls_cols, name = NULL) +
  facet_wrap(~ panel, scales = "free_y", ncol = 4) + theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(), legend.position = "top") +
  labs(title = "Candidate genes by chamber run (unadjusted)", subtitle = "Mean ± SE of TMM log2-CPM; group-1 sessions",
       x = "Chamber run (run_group)", y = "log2 CPM")
ggsave(file.path(OUT, "candidate_genes_by_run.png"), p1, width = 12, height = 8.5, dpi = 300)

# M5-adjusted, per plant (filtered genes only)
ids_f <- intersect(ids, rownames(adj))
adj_long <- data.frame(t(adj[ids_f, , drop = FALSE]), check.names = FALSE) |>
  mutate(class = factor(toupper(as.character(meta$class)), levels = c("B73", "NIL", "RIL"))) |>
  pivot_longer(all_of(ids_f), names_to = "gene_id", values_to = "log2CPM") |>
  mutate(panel = factor(lab(gene_id), levels = lab(ids)))
fdr_lab <- summ |> filter(gene_id %in% ids_f) |>
  transmute(panel = factor(lab(gene_id), levels = lab(ids)),
            txt = sprintf("RIL-B73 FDR %.2g\nNIL-B73 FDR %.2g", FDR_RIL_vs_B73, FDR_NIL_vs_B73))
p2 <- ggplot(adj_long, aes(class, log2CPM, colour = class)) +
  geom_jitter(width = 0.2, height = 0, size = 0.8, alpha = 0.5) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, colour = "black", linewidth = 0.4) +
  geom_text(data = fdr_lab, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -0.05, vjust = 1.2, size = 2.6) +
  scale_colour_manual(values = cls_cols, guide = "none") +
  facet_wrap(~ panel, scales = "free_y", ncol = 4) + theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank()) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(title = "Candidate genes, M5-adjusted (session + plate + position removed)",
       subtitle = "One point per plant; bar = class mean; FDR from the M5 voom/limma contrasts", x = NULL, y = "adjusted log2 CPM")
ggsave(file.path(OUT, "candidate_genes_adjusted.png"), p2, width = 12, height = 8.5, dpi = 300)
cat("Done:", OUT, "\n")
