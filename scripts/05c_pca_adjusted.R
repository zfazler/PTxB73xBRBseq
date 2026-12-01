#!/usr/bin/env Rscript
# ==============================================================================
# 05c_pca_adjusted.R
#
# PCA before vs after removing the selected model's nuisance terms
# (session + plate + row + ns(column, 3); class protected), colored by chamber
# run, genotype class and plate -- same look as the original QC PCA plots.
#
# Uses ALL QC-passed samples (both experimental groups, 375) so the unadjusted
# panels reproduce results/qc/PCA_*.png; gene filter, TMM and 2,000 most
# variable genes are recomputed on that set. The DE itself uses group 1 only.
#
# Run from project root:  Rscript scripts/05c_pca_adjusted.R
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork) })
source(file.path(Sys.getenv("PROJ", "."), "scripts", "05_DE_setup.R"))
OUT <- file.path(OUT_ROOT, "pca_adjusted")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

keep_s <- !(meta_all$sample_id %in% excl$sample_id)
m  <- droplevels(meta_all[keep_s, ])
m$chamber_run <- factor(m$chamber_run, levels = intersect(c("1_1","2_1","3_1","1_2","2_2","3_2"), levels(m$chamber_run)))   # legend order as in the original plots
y  <- DGEList(counts_all[, keep_s])
kg <- filterByExpr(y, design = model.matrix(~ 0 + class, data = m), min.count = 10)
y  <- calcNormFactors(y[kg, , keep.lib.sizes = FALSE], method = "TMM")
lc <- cpm(y, log = TRUE, prior.count = 2)
cat(ncol(lc), "samples x", nrow(lc), "genes\n")

nuis <- model.matrix(~ chamber_run + plate + row + ns(column_num, df = 3), data = m)[, -1]
adj  <- removeBatchEffect(lc, covariates = nuis, design = model.matrix(~ 0 + class, data = m))

run_pca <- function(X) {
  top <- names(sort(apply(X, 1, var), decreasing = TRUE))[1:2000]
  p <- prcomp(t(X[top, ]), center = TRUE)
  list(x = p$x, pve = 100 * p$sdev^2 / sum(p$sdev^2))
}
pcs <- list(Unadjusted = run_pca(lc), Adjusted = run_pca(adj))

# R^2 of each covariate on PC1-5, before and after
r2 <- function(y, x) summary(lm(y ~ x))$r.squared
r2_tab <- bind_rows(lapply(names(pcs), function(k) bind_rows(lapply(1:5, function(i) {
  v <- pcs[[k]]$x[, i]
  data.frame(version = k, PC = paste0("PC", i), pct_var = pcs[[k]]$pve[i],
             class = r2(v, m$class), plate = r2(v, m$plate), session = r2(v, m$chamber_run),
             row = r2(v, m$row), column = r2(v, m$column_f))
}))))
print(r2_tab, digits = 2, row.names = FALSE)
write.csv(r2_tab, file.path(OUT, "PCA_R2_before_after.csv"), row.names = FALSE)

df <- function(k) data.frame(m, PC1 = pcs[[k]]$x[, 1], PC2 = pcs[[k]]$x[, 2])
one <- function(k, v, legend, title) {
  ggplot(df(k), aes(PC1, PC2, colour = .data[[v]])) +
    geom_point(size = 2.5, alpha = 0.8) +
    labs(title = title, colour = legend,
         x = sprintf("PC1 (%.1f%%)", pcs[[k]]$pve[1]), y = sprintf("PC2 (%.1f%%)", pcs[[k]]$pve[2])) +
    theme_bw(base_size = 12)
}
vars <- list(chamber_run = "Chamber run", class = "Genotype class", plate = "Plate")
for (v in names(vars)) for (k in names(pcs)) {
  ttl <- sprintf("%s: PCA colored by %s", k, tolower(vars[[v]]))
  ggsave(file.path(OUT, sprintf("PCA_%s_%s.png", tolower(k), v)), one(k, v, vars[[v]], ttl),
         width = 7, height = 5, dpi = 300)
}
# Side-by-side panel: rows = coloring, columns = before / after
grid <- wrap_plots(lapply(names(vars), function(v)
  one("Unadjusted", v, vars[[v]], paste("Unadjusted -", tolower(vars[[v]]))) +
  one("Adjusted", v, vars[[v]], paste("Adjusted (session + plate + position) -", tolower(vars[[v]])))),
  ncol = 1)
ggsave(file.path(OUT, "PCA_before_after_grid.png"), grid, width = 14, height = 15, dpi = 200)
cat("Done:", OUT, "\n")
