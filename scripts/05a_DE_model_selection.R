#!/usr/bin/env Rscript
# ==============================================================================
# 05a_DE_model_selection.R
#
# Class-level DE (RIL vs B73, NIL vs B73, RIL vs NIL) for the PT x B73 cold
# BRB-seq, with nuisance terms chosen BEFORE looking at DE counts.
#
#   1. QC summary + plots (no exclusions decided here; see 05_DE_setup.R)
#   2. PCA + PC R^2 by class / plate / session / row / column
#   3. Spatial form: row + ns(column, 3) vs row + factor(column) vs none
#   4. Term selection: drop-term F-tests and BIC (selectModel) on all genes
#   5. Contrasts for M0-M5: voom + class-specific array weights +
#      duplicateCorrelation(block = line), one fit with all three classes
#   6. p-value histograms, DE counts (descriptive only), stability vs the
#      selected model, volcano plots
#
# Changes from archive/05_DE_startingover.R:
#   * shared setup (05_DE_setup.R): one exclusion list, gene filter, TMM
#   * edgeR QL per pairwise subset -> limma-voom on all three classes at once,
#     blocking on line (77 RILs/NIL are replicated) and with class-specific
#     variance weights (B73 has no genetic variance; RIL/NIL do)
#   * model chosen by term tests + BIC, not by number of DE genes
#   * spatial terms coded once, chosen from the data
#
# Run from project root:  Rscript scripts/05a_DE_model_selection.R
# Env: N_DUPCOR (genes used to estimate the line correlation; default 3000)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})
source(file.path(Sys.getenv("PROJ", "."), "scripts", "05_DE_setup.R"))

OUT <- OUT_ROOT
dir.create(file.path(OUT, "gene_results"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "plots"), recursive = TRUE, showWarnings = FALSE)
set.seed(1)
N_DUPCOR <- as.integer(Sys.getenv("N_DUPCOR", "3000"))
FDR_TERM <- 0.05     # a nuisance term is kept if >= MIN_FRAC of genes have term FDR < 0.05
MIN_FRAC <- 0.05
say <- function(...) cat("\n==== ", ..., " ====\n", sep = "")

# ---- 1. QC summary -----------------------------------------------------------
say("1. QC")
qc_plot <- data.frame(
  sample_id      = colnames(counts_all),
  library_size   = Matrix::colSums(counts_all),
  detected_genes = Matrix::colSums(counts_all > 0),
  class          = meta_all$class,
  excluded       = colnames(counts_all) %in% excl$sample_id
)
write.csv(qc_plot, file.path(OUT, "qc", "sample_qc_summary.csv"), row.names = FALSE)
print(summary(qc_plot[, c("library_size", "detected_genes")]))
cat("Excluded:\n"); print(excl, row.names = FALSE)

qc_pts <- function(v, lab, logy = FALSE) {
  g <- ggplot(qc_plot, aes(reorder(sample_id, .data[[v]]), .data[[v]], colour = excluded)) +
    geom_point(size = 1.4, alpha = 0.8) +
    scale_colour_manual(values = c(`FALSE` = "grey45", `TRUE` = "red3"),
                        labels = c("Retained", "Excluded"), name = NULL) +
    labs(x = "samples (ordered)", y = lab) + theme_bw() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  if (logy) g + scale_y_log10() else g
}
ggsave(file.path(OUT, "qc", "library_sizes.png"), qc_pts("library_size", "UMI counts", TRUE), width = 9, height = 4, dpi = 300)
ggsave(file.path(OUT, "qc", "detected_genes.png"), qc_pts("detected_genes", "genes detected"), width = 9, height = 4, dpi = 300)

cat("\nSamples in analysis (sessions ", paste(SESSIONS, collapse = ", "), "):\n", sep = "")
print(table(meta$class, meta$chamber_run))
print(table(plate = meta$plate, session = meta$chamber_run))
cat("Line replication (RIL/NIL): "); print(table(table(meta$line_block[meta$class != "b73"])))

# ---- 2. PCA ------------------------------------------------------------------
say("2. PCA")
top2k <- names(sort(apply(logcpm, 1, var), decreasing = TRUE))[1:min(2000, nrow(logcpm))]
pca   <- prcomp(t(logcpm[top2k, ]), center = TRUE)
pve   <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pc_df <- cbind(meta, pca$x[, 1:10])

r2 <- function(y, x) summary(lm(y ~ x))$r.squared
pc_r2 <- sapply(paste0("PC", 1:10), function(pc) c(
  class   = r2(pc_df[[pc]], pc_df$class),
  plate   = r2(pc_df[[pc]], pc_df$plate),
  session = r2(pc_df[[pc]], pc_df$chamber_run),
  row     = r2(pc_df[[pc]], pc_df$row),
  column  = r2(pc_df[[pc]], pc_df$column_f)))
pc_r2 <- rbind(pc_r2, pct_var = pve[1:10])
print(round(pc_r2, 3))
write.csv(round(pc_r2, 4), file.path(OUT, "PCA_R2.csv"))

pc_plot <- function(v) ggplot(pc_df, aes(PC1, PC2, colour = .data[[v]])) +
  geom_point(size = 1.8, alpha = 0.8) + theme_bw(base_size = 10) +
  labs(x = sprintf("PC1 (%.1f%%)", pve[1]), y = sprintf("PC2 (%.1f%%)", pve[2]), colour = v)
ggsave(file.path(OUT, "plots", "PCA_class_plate_session.png"),
       pc_plot("class") + pc_plot("plate") + pc_plot("chamber_run"), width = 15, height = 4.5, dpi = 300)

r2_long <- as.data.frame(as.table(pc_r2[1:5, ])) |> setNames(c("term", "PC", "R2"))
ggsave(file.path(OUT, "plots", "PCA_R2_heatmap.png"),
       ggplot(r2_long, aes(PC, term, fill = R2)) + geom_tile() +
         geom_text(aes(label = sprintf("%.2f", R2)), size = 3) +
         scale_fill_gradient(low = "white", high = "#b5651d", limits = c(0, NA)) + theme_minimal(),
       width = 7, height = 3, dpi = 300)

# ---- 3. Spatial form ---------------------------------------------------------
say("3. Spatial form (row + spline column vs row + factor column vs none)")
# 3a. PC level, on top of session + plate + class
sp_pc <- do.call(rbind, lapply(1:5, function(i) {
  pc_df$PC <- pc_df[[paste0("PC", i)]]
  base <- lm(PC ~ class + chamber_run + plate, data = pc_df)
  spl  <- update(base, . ~ . + row + ns(column_num, df = 3))
  fac  <- update(base, . ~ . + row + column_f)
  data.frame(PC = i,
             p_spline = anova(base, spl)$`Pr(>F)`[2],
             p_factor = anova(base, fac)$`Pr(>F)`[2],
             BIC_none = BIC(base), BIC_spline = BIC(spl), BIC_factor = BIC(fac))
}))
print(sp_pc, digits = 3)

# 3b. Gene level: which spatial form does each gene's BIC prefer?
d_none <- full_design(c("chamber_run", "plate"))
d_spl  <- full_design(c("chamber_run", "plate", spatial_terms("spline")))
d_fac  <- full_design(c("chamber_run", "plate", spatial_terms("factor")))
v_sp   <- voom(dge, d_fac)                          # weights from the largest model
sel_sp <- selectModel(v_sp, list(none = d_none, spline = d_spl, factor = d_fac), criterion = "bic")
sp_pref <- table(factor(sel_sp$pref, levels = c("none", "spline", "factor")))
print(sp_pref)
SPATIAL <- if (Sys.getenv("SPATIAL") != "") Sys.getenv("SPATIAL") else
  names(which.max(sp_pref[c("spline", "factor")]))   # form used IF spatial is kept (section 4 decides)
writeLines(SPATIAL, SPATIAL_FILE)
cat("Spatial form used for M4/M5:", SPATIAL, "\n")
write.csv(sp_pc, file.path(OUT, "spatial_form_PC_tests.csv"), row.names = FALSE)
write.csv(as.data.frame(sp_pref), file.path(OUT, "spatial_form_gene_BIC.csv"), row.names = FALSE)

MODELS <- model_terms(SPATIAL)
designs <- lapply(MODELS, full_design)
rk <- sapply(designs, function(d) qr(d)$rank == ncol(d))
if (!all(rk)) stop("Rank-deficient design: ", paste(names(rk)[!rk], collapse = ", "))

# ---- 4. Term selection (independent of the class contrasts) -----------------
say("4. Term selection")
# 4a. Drop-term moderated F-test for each nuisance term in the full model M5
v5  <- voom(dge, designs$M5_full)
f5  <- eBayes(lmFit(v5, designs$M5_full), robust = TRUE)
term_cols <- list(
  session = grep("^chamber_run", colnames(designs$M5_full)),
  plate   = grep("^plate", colnames(designs$M5_full)),
  spatial = grep("^row|column", colnames(designs$M5_full)))
term_tab <- do.call(rbind, lapply(names(term_cols), function(t) {
  tt <- topTable(f5, coef = term_cols[[t]], number = Inf, sort.by = "none")
  data.frame(term = t, df = length(term_cols[[t]]),
             frac_genes_FDR05 = mean(tt$adj.P.Val < FDR_TERM),
             n_genes_FDR05 = sum(tt$adj.P.Val < FDR_TERM),
             pi0_approx = min(1, 2 * mean(tt$P.Value > 0.5)))
}))
term_tab$keep <- term_tab$frac_genes_FDR05 >= MIN_FRAC
print(term_tab, digits = 3)
write.csv(term_tab, file.path(OUT, "term_tests_M5.csv"), row.names = FALSE)

# 4b. BIC across M0-M5, gene by gene
sel  <- selectModel(v5, designs, criterion = "bic")
bic_pref <- as.data.frame(table(model = factor(sel$pref, levels = names(designs))))
bic_pref$frac <- bic_pref$Freq / sum(bic_pref$Freq)
print(bic_pref, digits = 3)
write.csv(bic_pref, file.path(OUT, "BIC_model_preference.csv"), row.names = FALSE)

# 4c. Selected model = nuisance terms that pass 4a
kept <- term_tab$term[term_tab$keep]
SELECTED <- if (Sys.getenv("FINAL_MODEL") != "") Sys.getenv("FINAL_MODEL") else {
  has <- function(t) t %in% kept
  if (has("session") && has("plate") && has("spatial")) "M5_full"
  else if (has("session") && has("spatial")) "M4_spatial"
  else if (has("session") && has("plate")) "M3_session_plate"
  else if (has("plate")) "M2_plate"
  else if (has("session")) "M1_session"
  else "M0_genotype"
}
cat("Terms kept:", if (length(kept)) paste(kept, collapse = ", ") else "none",
    " -> selected model:", SELECTED, "\n")
writeLines(SELECTED, file.path(OUT, "selected_model.txt"))

# ---- 5. Fit M0-M5 with line blocking + class variance weights ---------------
say("5. Contrast fits")
fit_one <- function(design, name) {
  cm  <- makeContrasts(contrasts = CONTRASTS, levels = design); colnames(cm) <- names(CONTRASTS)
  sub <- sample(nrow(dge), min(N_DUPCOR, nrow(dge)))
  # pass 1
  v   <- voom(dge, design)
  aw  <- arrayWeights(v, design, var.group = meta$class)
  v$weights <- t(t(v$weights) * aw)
  dc  <- duplicateCorrelation(v[sub, ], design, block = meta$line_block)$consensus.correlation
  # pass 2: voom weights re-estimated given the block correlation
  v   <- voom(dge, design, block = meta$line_block, correlation = dc)
  aw  <- arrayWeights(v, design, var.group = meta$class)
  v$weights <- t(t(v$weights) * aw)
  dc  <- duplicateCorrelation(v[sub, ], design, block = meta$line_block)$consensus.correlation
  fit <- lmFit(v, design, block = meta$line_block, correlation = dc)
  fit <- eBayes(contrasts.fit(fit, cm), robust = TRUE)
  cat(sprintf("  %-17s line corr = %.3f | class var weights: %s\n", name, dc,
              paste(sprintf("%s=%.2f", levels(meta$class), tapply(aw, meta$class, mean)), collapse = " ")))
  list(fit = fit, dupcor = dc, class_weights = tapply(aw, meta$class, mean))
}
fits <- Map(fit_one, designs, names(designs))

res <- bind_rows(lapply(names(fits), function(m) bind_rows(lapply(names(CONTRASTS), function(k) {
  tt <- topTable(fits[[m]]$fit, coef = k, number = Inf, sort.by = "none")
  data.frame(gene_id = rownames(tt), model = m, comparison = k,
             logFC = tt$logFC, AveExpr = tt$AveExpr, t = tt$t,
             PValue = tt$P.Value, FDR = tt$adj.P.Val)
}))))
saveRDS(res, file.path(OUT, "all_gene_results_long.rds"))
for (m in names(fits)) for (k in names(CONTRASTS))
  write.csv(subset(res, model == m & comparison == k),
            file.path(OUT, "gene_results", paste0(k, "__", m, ".csv")), row.names = FALSE)

diag_tab <- bind_rows(lapply(names(fits), function(m) data.frame(
  model = m, n_coef = ncol(designs[[m]]), resid_df = nrow(meta) - ncol(designs[[m]]),
  line_correlation = fits[[m]]$dupcor,
  w_b73 = fits[[m]]$class_weights["b73"], w_nil = fits[[m]]$class_weights["nil"],
  w_ril = fits[[m]]$class_weights["ril"], prior_df = median(fits[[m]]$fit$df.prior))))
print(diag_tab, digits = 3, row.names = FALSE)
write.csv(diag_tab, file.path(OUT, "fit_diagnostics.csv"), row.names = FALSE)

# ---- 6. Diagnostics and comparison -------------------------------------------
say("6. p-value histograms, DE counts (descriptive), stability")
res$model <- factor(res$model, levels = names(designs))
ph <- ggplot(res, aes(PValue)) + geom_histogram(breaks = seq(0, 1, 0.025), fill = "grey40") +
  facet_grid(comparison ~ model, scales = "free_y") + theme_bw(base_size = 9) +
  labs(x = "p-value", y = "genes",
       title = "p-value histograms: flat background + spike at 0 is good; U-shape or hump = misspecified")
ggsave(file.path(OUT, "plots", "pvalue_histograms.png"), ph, width = 14, height = 7, dpi = 300)

de_counts <- res |> group_by(comparison, model) |>
  summarise(n_genes = n(), n_FDR05 = sum(FDR < 0.05), up = sum(FDR < 0.05 & logFC > 0),
            down = sum(FDR < 0.05 & logFC < 0), pi0_approx = min(1, 2 * mean(PValue > 0.5)),
            .groups = "drop")
print(as.data.frame(de_counts), row.names = FALSE)
write.csv(de_counts, file.path(OUT, "DE_counts_descriptive.csv"), row.names = FALSE)

ref <- res |> filter(model == SELECTED) |> select(gene_id, comparison, logFC_sel = logFC, FDR_sel = FDR)
stab <- res |> filter(model != SELECTED) |> inner_join(ref, by = c("gene_id", "comparison")) |>
  group_by(comparison, model) |>
  summarise(logFC_r = cor(logFC, logFC_sel),
            median_abs_dlogFC = median(abs(logFC - logFC_sel)),
            same_direction = mean(sign(logFC) == sign(logFC_sel)),
            sig_both = sum(FDR < 0.05 & FDR_sel < 0.05),
            sig_this_only = sum(FDR < 0.05 & FDR_sel >= 0.05),
            sig_selected_only = sum(FDR >= 0.05 & FDR_sel < 0.05), .groups = "drop")
cat("Stability of each model vs selected (", SELECTED, "):\n", sep = "")
print(as.data.frame(stab), digits = 3, row.names = FALSE)
write.csv(stab, file.path(OUT, paste0("stability_vs_", SELECTED, ".csv")), row.names = FALSE)

volc_cols <- c(Up = "#D55E00", Down = "#0072B2", NS = "grey75")
for (k in names(CONTRASTS)) {
  d <- res |> filter(comparison == k) |>
    mutate(reg = case_when(FDR < 0.05 & logFC > 0 ~ "Up", FDR < 0.05 & logFC < 0 ~ "Down", TRUE ~ "NS"))
  g <- ggplot(d, aes(logFC, -log10(pmax(FDR, 1e-300)), colour = reg)) +
    geom_point(size = 0.5, alpha = 0.6) + geom_hline(yintercept = -log10(0.05), linetype = 2) +
    scale_colour_manual(values = volc_cols) + facet_wrap(~ model, ncol = 3) +
    labs(title = paste("Differential expression:", k), subtitle = "FDR < 0.05",
         x = "log2 fold change", y = expression(-log[10]~FDR), colour = NULL) + theme_classic(base_size = 10)
  ggsave(file.path(OUT, "plots", paste0("volcano_", k, ".png")), g, width = 12, height = 7, dpi = 300)
}

cat("\nDone. Selected model:", SELECTED, "| outputs in", OUT, "\n")
