#!/usr/bin/env Rscript
# ==============================================================================
# 05b -- PCA in stages: what each environmental term removes
#   stage 1  no correction
#   stage 2  plate removed
#   stage 3  plate + session removed
#   stage 4  plate + session + chamber position removed
# Genotype class is protected at every stage (removeBatchEffect design = ~ genotype_class).
# Corrected values are for viewing only; DE still uses raw counts with these terms in the model.
# Same inputs, sample filtering and normalization as 05_DE.R. Run from the project root:
#   Rscript scripts/05b_pca_stages.R
# ==============================================================================
suppressPackageStartupMessages({ library(edgeR); library(limma); library(ggplot2) })

proc_dir <- file.path("data", "processed")
counts   <- readRDS(file.path(proc_dir, "counts_umi.rds"))
qc       <- read.csv(file.path(proc_dir, "sample_qc.csv"), stringsAsFactors = FALSE)
meta     <- read.csv(file.path("data", "metadata.csv"), stringsAsFactors = FALSE, na.strings = c("NA", "NA ", ""))
out_dir  <- file.path("output", "expression", "pca_stages"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
min_frac_of_pool_median <- 0.10

# ---- samples + covariates (as in 05_DE.R) ----
meta[] <- lapply(meta, function(x) if (is.character(x)) trimws(x) else x)
low  <- qc$sample_id[qc$frac_of_pool_median < min_frac_of_pool_median]
meta <- subset(meta, !is.na(genotype) & sample_id %in% colnames(counts) & !sample_id %in% low)
rownames(meta) <- meta$sample_id
counts <- counts[, meta$sample_id]
meta$plate   <- factor(meta$plate)
meta$session <- factor(paste0("run", meta$run, "_grp", meta$experimental_group))
meta$genotype_class <- factor(meta$genotype_class, levels = c("b73", "nil", "ril"))
meta$door  <- match(toupper(meta$row), LETTERS[1:8])
ns_depth   <- splines::ns(as.numeric(meta$column), df = 3)
meta$depth_s1 <- ns_depth[, 1]; meta$depth_s2 <- ns_depth[, 2]; meta$depth_s3 <- ns_depth[, 3]
cat("Samples:", ncol(counts), "\n")

# ---- normalize (as in 05_DE.R) ----
y <- DGEList(as.matrix(counts), samples = meta)
y <- y[suppressWarnings(filterByExpr(y, min.count = 10, min.prop = 0.2)), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
logcpm <- cpm(y, log = TRUE, prior.count = 2)
cat("Genes:", nrow(logcpm), "\n")

# ---- stages ----
stages <- list(
  "1. none"                    = NULL,
  "2. plate"                   = ~ plate,
  "3. plate + session"         = ~ plate + session,
  "4. plate + session + position" = ~ plate + session + door + depth_s1 + depth_s2 + depth_s3)
keep_class <- model.matrix(~ genotype_class, meta)
adjust <- function(f) {
  if (is.null(f)) return(logcpm)
  X <- model.matrix(f, meta); X <- X[, !colnames(X) %in% nonEstimable(X), drop = FALSE]
  removeBatchEffect(logcpm, covariates = X[, -1, drop = FALSE], design = keep_class)
}
adj <- lapply(stages, adjust)

# ---- PCA per stage (2,000 most variable genes of that stage) ----
pcs <- lapply(adj, function(m) {
  m <- m[head(order(apply(m, 1, var), decreasing = TRUE), 2000), ]
  p <- prcomp(t(m), center = TRUE, scale. = FALSE)
  list(x = p$x, pct = round(100 * p$sdev^2 / sum(p$sdev^2), 1))
})

# ---- R^2 of PC1-5 by each factor ----
r2 <- function(pc, f) summary(lm(as.formula(paste("pc ~", f)), data = meta))$r.squared
r2tab <- do.call(rbind, lapply(names(pcs), function(s) do.call(rbind, lapply(1:5, function(i) {
  pc <- pcs[[s]]$x[, i]
  data.frame(stage = s, PC = i, pct_var = pcs[[s]]$pct[i],
             plate = r2(pc, "plate"), session = r2(pc, "session"),
             position = r2(pc, "door + depth_s1 + depth_s2 + depth_s3"),
             class = r2(pc, "genotype_class"))
}))))
r2tab[, 4:7] <- round(r2tab[, 4:7], 2)
cat("\nR^2 of PC1-5 explained by each factor, per stage:\n"); print(r2tab, row.names = FALSE)
write.csv(r2tab, file.path(out_dir, "pc_r2_by_stage.csv"), row.names = FALSE)

# ---- B73 replicate correlation per stage, on two fixed gene sets ----
b73 <- meta$sample_id[meta$genotype_class == "b73"]
top_raw <- head(order(apply(logcpm, 1, var), decreasing = TRUE), 2000)
med_r <- function(m) { cm <- cor(m[, b73]); median(cm[upper.tri(cm)]) }
b73r <- data.frame(stage = names(adj),
                   all_filtered_genes = sapply(adj, med_r),
                   top2000_variable   = sapply(adj, function(m) med_r(m[top_raw, ])))
b73r[, 2:3] <- round(b73r[, 2:3], 3)
cat("\nB73 checks, median pairwise r (", length(b73), "wells ):\n"); print(b73r, row.names = FALSE)
write.csv(b73r, file.path(out_dir, "b73_median_r_by_stage.csv"), row.names = FALSE)

# ---- plots ----
pdf_df <- do.call(rbind, lapply(names(pcs), function(s) data.frame(meta[, c("plate", "session", "genotype_class")],
  PC1 = pcs[[s]]$x[, 1], PC2 = pcs[[s]]$x[, 2],
  stage = sprintf("%s  (PC1 %.1f%%, PC2 %.1f%%)", s, pcs[[s]]$pct[1], pcs[[s]]$pct[2]))))
pdf_df$stage <- factor(pdf_df$stage, unique(pdf_df$stage))
for (col in c("plate", "session", "genotype_class")) {
  p <- ggplot(pdf_df, aes(PC1, PC2, colour = .data[[col]], shape = genotype_class)) +
    geom_point(size = 1.8, alpha = 0.8) + facet_wrap(~ stage, scales = "free", ncol = 2) + theme_bw() +
    labs(title = paste("PCA by correction stage, colour =", col), shape = "class", colour = col)
  ggsave(file.path(out_dir, sprintf("pca_stages_by_%s.png", col)), p, width = 11, height = 9, dpi = 300)
}
d <- reshape(r2tab[, c("stage", "PC", "plate", "session", "position", "class")], direction = "long",
             varying = c("plate", "session", "position", "class"), v.names = "R2",
             timevar = "factor", times = c("plate", "session", "position", "class"))
p <- ggplot(d, aes(factor, factor(PC), fill = R2)) + geom_tile() + geom_text(aes(label = R2), size = 3) +
  facet_wrap(~ stage, ncol = 4) + scale_y_discrete(limits = rev) +
  scale_fill_gradient(low = "white", high = "#b2182b", limits = c(0, 1)) +
  labs(x = NULL, y = "PC", title = "Share of each PC explained by each factor") + theme_bw()
ggsave(file.path(out_dir, "pc_r2_by_stage.png"), p, width = 12, height = 3.8, dpi = 300)
cat("\nPlots and tables in", out_dir, "\n")