#!/usr/bin/env Rscript
# B73-only expression of candidate genes, for comparison with control conditions
# in other experiments. 26 QC-passed B73 checks (cold, leaf), TMM-normalized CPM.
# Not adjusted for session/plate/position (adjustment shifts values relative to
# arbitrary reference levels; raw TMM CPM is what other studies report).
# Percentile = rank of the B73 mean among all genes passing filterByExpr, which
# is the most portable number across platforms (BRB-seq is 3'-tag, so CPM is not
# length-normalized and is not directly comparable to full-length TPM/FPKM).
suppressPackageStartupMessages({ library(dplyr) })
source(file.path(Sys.getenv("PROJ", "."), "scripts", "05_DE_setup.R"))
OUT <- file.path(OUT_ROOT, "candidates"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
cands <- c(Zm00001eb121780 = "hpc1", Zm00001eb250480 = "lpcat", Zm00001eb381970 = "dgatii2",
           Zm00001eb314300 = "Zm00001eb314300", Zm00001eb313310 = "mgd1 (o5)", Zm00001eb258130 = "mgd2/3",
           Zm00001eb202120 = "dgd2", Zm00001eb297970 = "sqd2", Zm00001eb399680 = "nmx",
           Zm00001eb142500 = "ICE1", Zm00001eb031860 = "DREB1a", Zm00001eb269420 = "DREB1.7")
b <- meta$class == "b73"
yb <- calcNormFactors(DGEList(counts[, b]), method = "TMM")
cp <- cpm(yb); lc <- cpm(yb, log = TRUE, prior.count = 2)
expr_genes <- rownames(dge)                                   # genes passing the shared filter
pct <- 100 * rank(rowMeans(cp[expr_genes, ])) / length(expr_genes)
tab <- bind_rows(lapply(names(cands), function(g) {
  x <- cp[g, ]; se <- sd(x) / sqrt(length(x))
  data.frame(gene = cands[[g]], gene_id = g,
             mean_CPM = mean(x), CPM_95CI_low = max(0, mean(x) - 1.96 * se), CPM_95CI_high = mean(x) + 1.96 * se,
             median_CPM = median(x), mean_log2CPM = mean(lc[g, ]), sd_log2CPM = sd(lc[g, ]),
             plants_detected = sprintf("%d/%d", sum(counts[g, b] > 0), sum(b)),
             mean_raw_UMI = mean(counts[g, b]),
             percentile_among_expressed = if (g %in% expr_genes) pct[[g]] else NA,
             expressed = g %in% expr_genes)
}))
write.csv(tab, file.path(OUT, "B73_candidate_expression.csv"), row.names = FALSE)
per_plant <- data.frame(gene = cands[rownames(cp[names(cands), ])], gene_id = names(cands),
                        round(cp[names(cands), ], 3), check.names = FALSE)
write.csv(per_plant, file.path(OUT, "B73_candidate_CPM_per_plant.csv"), row.names = FALSE)
print(tab |> mutate(across(where(is.numeric), ~ round(.x, 1))), row.names = FALSE)
