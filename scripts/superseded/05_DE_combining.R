#!/usr/bin/env Rscript
# ==============================================================================
# 05 -- Expression analysis for PT x B73 cold BRB-seq (plates/pools 1-4)
#
# Design (from metadata.csv, 384 well):
#   ril  305 wells / 224 RILs   (77 RILs in 2 wells, 2 in 3 wells)
#   nil   51 wells /  50 NILs   (B73 background + PT segment)
#   b73   27 wells (one inbred genotype; B73_01..B73_13 are labels only, all treated as replicates)
#   1 empty well (PN4_SID331, plate 4 D07) -> negative control
#   No PT parent wells, so there is no PT-vs-B73 contrast.
#
# What this script does
#   0. Check barcode maps against metadata + whitelist (stops if they disagree)
#   1. Load UMI counts + merge QC + metadata; clean metadata; drop failed wells
#   2. Filter genes, TMM-normalize, logCPM
#   3. Technical QC: PCA, plate effect on B73 checks, replicate concordance,
#      per-plate replicate-vs-null check (catches mislabeled plates / swapped wells),
#      within-session chamber-position test
#
# Environmental terms in every model: plate + session, where session = run x experimental_group
# (6 chamber sessions = SpATS Run1-6; batch column is not used). Chamber position (row A-H =
# distance from door, column 1-17) is added only if USE_POSITION = TRUE (see section 3e).
#   4. Class contrasts: RIL vs B73, NIL vs B73, RIL vs NIL
#      (limma-voom; replicate wells of one genotype handled with duplicateCorrelation)
#   5. Per-line screens: each NIL vs B73 and each RIL vs B73 (limma-voom, one joint fit)
#   6. Candidate genes: plots by class (+ allele test if a genotype file exists)
#   7. Export eQTL-ready expression (one value per genotype)
#
# Run from the project root (locally in Positron, or on the HPC):
#   cd /rsstu/users/r/rrellan/CERCA-Cold/PTxB73xBRBseq
#   sbatch --cpus-per-task=4 --mem=32G --time=02:00:00 -o logs/05_DE_%j.out \
#     --wrap="module load R/4.5.0 && Rscript scripts/05_DE.R"
# Needs R packages: Matrix, edgeR, limma, ggplot2
# ==============================================================================

suppressPackageStartupMessages({
  library(Matrix); library(edgeR); library(limma); library(ggplot2)
})

# ---- settings -------------------------------------------------------------------
proc_dir   <- file.path("data", "processed")
counts_rds <- file.path(proc_dir, "counts_umi.rds")      # from 04_merge_pools.R
qc_file    <- file.path(proc_dir, "sample_qc.csv")       # from 04_merge_pools.R
meta_file  <- file.path("data", "metadata.csv")
map_dir    <- file.path("data", "starsolo")              # pool_N_barcode_map.tsv + whitelist
cand_file  <- file.path("data", "candidate_genes.csv")   # OPTIONAL: gene_id, gene_name, category
gtf_path   <- file.path("data", "external", "Zea_mays.gtf")        # OPTIONAL (allele test)
GENO_FILE  <- file.path("data", "genotypes", "ril_genotypes.csv")  # OPTIONAL (allele test)
# GENO_FILE format: marker, chr, pos, then one column per RIL (LANPT16B001 ...)
# coded B73 / PT (or 0 / 2; 1 = het -> treated as missing)

RUN_PER_RIL_SCREEN <- TRUE   # FALSE = screen NILs only
min_frac_of_pool_median <- 0.10   # wells below this fraction of their pool median are dropped
fdr_cut <- 0.05
USE_POSITION <- TRUE    # TRUE = add chamber position (door distance + smooth along 1-17) to all models.
                        # Section 3e tests position either way; it explained 38% of genes after
                        # plate + session (almost all along the 1-17 axis), so it is on by default.

out_dir <- file.path("output", "expression")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 0. barcode map check --------------------------------------------------------
meta <- read.csv(meta_file, stringsAsFactors = FALSE, na.strings = c("NA", "NA ", ""))
meta[] <- lapply(meta, function(x) if (is.character(x)) trimws(x) else x)   # "nil " -> "nil"
meta$column <- suppressWarnings(as.integer(meta$column))

maps <- do.call(rbind, lapply(1:4, function(p)
  read.delim(file.path(map_dir, sprintf("pool_%d_barcode_map.tsv", p)), stringsAsFactors = FALSE)))
wl   <- readLines(file.path(map_dir, "barcode_whitelist.txt"))
mm   <- merge(meta[!is.na(meta$genotype), c("sample_id", "plate_pos")], maps, by = "sample_id")
per_well <- tapply(mm$barcode, mm$plate_pos, function(b) length(unique(b)))
n_off_wl <- sum(!mm$barcode %in% wl)
cat(sprintf("Barcode maps: %d of %d samples matched; %d wells with >1 barcode across plates; %d barcodes not in whitelist\n",
            nrow(mm), nrow(meta), sum(per_well > 1), n_off_wl))
if (nrow(mm) != sum(!is.na(meta$genotype)) || any(per_well > 1) || n_off_wl > 0)
stop("Barcode maps disagree with metadata/whitelist -- fix before analysis")

# ---- 1. load + clean -------------------------------------------------------------
counts <- readRDS(counts_rds)
qc     <- read.csv(qc_file, stringsAsFactors = FALSE)

# empty well = cross-talk check; near 0 also confirms barcode -> well orientation
for (s in meta$sample_id[is.na(meta$genotype)]) {
  if (s %in% colnames(counts)) {
    pm <- median(qc$umi_total[qc$pool == qc$pool[qc$sample_id == s]])
    cat(sprintf("Empty well %s: %d UMIs (%.1f%% of its pool median) -- expect near 0\n",
                s, round(sum(counts[, s])), 100 * sum(counts[, s]) / pm))
  }
}

missing <- setdiff(meta$sample_id[!is.na(meta$genotype)], colnames(counts))
if (length(missing)) warning(length(missing), " metadata samples not in counts, e.g. ",
                             paste(head(missing, 5), collapse = ", "))

low <- qc$sample_id[qc$frac_of_pool_median < min_frac_of_pool_median]
cat("Dropping", length(low), "low-UMI wells:", paste(low, collapse = ", "), "\n")

meta <- subset(meta, !is.na(genotype) & sample_id %in% colnames(counts) & !sample_id %in% low)
counts <- counts[, meta$sample_id]

meta$plate <- factor(meta$plate)
meta$run   <- factor(meta$run)
meta$experimental_group <- factor(meta$experimental_group)
# chamber session = run x p-rep design (6 levels; matches SpATS Run1-6)
meta$session <- factor(paste0("run", meta$run, "_grp", meta$experimental_group))
# chamber position: metadata 'row' holds the letters A-H (A = next to the door), 'column' holds 1-17
meta$door  <- match(toupper(meta$row), LETTERS[1:8])   # 1 = door ... 8 = back of chamber
meta$depth <- as.numeric(meta$column)                  # 1-17
# smooth along the 1-17 axis: 3-df natural spline, stored as plain columns so model.matrix names stay valid
ns_depth <- splines::ns(meta$depth, df = 3)
meta$depth_s1 <- ns_depth[, 1]; meta$depth_s2 <- ns_depth[, 2]; meta$depth_s3 <- ns_depth[, 3]
pos_terms <- "door + depth_s1 + depth_s2 + depth_s3"
env_terms <- if (USE_POSITION) paste("plate + session +", pos_terms) else "plate + session"
env_formula <- function(lhs = "") as.formula(paste(lhs, "~", paste(c(if (nzchar(lhs)) NULL, env_terms), collapse = " + ")))
drop_ne <- function(X) X[, !colnames(X) %in% nonEstimable(X), drop = FALSE]
cat("Chamber sessions:\n"); print(table(meta$session, meta$plate))
meta$genotype_class <- factor(meta$genotype_class, levels = c("b73", "nil", "ril"))
# all B73 wells form one "line" (B73 is inbred; the _01.._13 suffix is just a label)
meta$line <- ifelse(meta$genotype_class == "b73", "B73", meta$genotype)
cat("Samples kept:", ncol(counts), "\n"); print(table(meta$genotype_class, meta$plate))

# ---- 2. filter + normalize -------------------------------------------------------
y <- DGEList(counts = as.matrix(counts), samples = meta)
keep <- suppressWarnings(filterByExpr(y, min.count = 10, min.prop = 0.2))  # ~20% of samples
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
cat("Genes kept after filtering:", nrow(y), "\n")

logcpm <- cpm(y, log = TRUE, prior.count = 2)
saveRDS(logcpm, file.path(out_dir, "logCPM_TMM_filtered.rds"))

cand <- if (file.exists(cand_file)) read.csv(cand_file, stringsAsFactors = FALSE) else NULL
if (!is.null(cand)) cat(sum(cand$gene_id %in% rownames(y)), "of", nrow(cand),
                        "candidate genes pass expression filtering\n")

# ---- 3. technical QC -------------------------------------------------------------
# 3a. PCA on the 2,000 most variable genes
top <- head(order(apply(logcpm, 1, var), decreasing = TRUE), 2000)
pc  <- prcomp(t(logcpm[top, ]), center = TRUE, scale. = FALSE)
ve  <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
pca_df <- data.frame(meta, PC1 = pc$x[, 1], PC2 = pc$x[, 2])
p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = plate, shape = genotype_class)) +
  geom_point(alpha = 0.8) + theme_bw() +
  labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
       title = "PCA of logCPM (top 2,000 variable genes)")
ggsave(file.path(out_dir, "pca_plate_class.png"), p_pca, width = 7, height = 5, dpi = 300)
pc_r2 <- function(f) sapply(1:5, function(i) summary(lm(f, data = data.frame(meta, y = pc$x[, i])))$r.squared)
cat("R^2 of PC1-5 explained by plate:          ", round(pc_r2(y ~ plate), 3), "\n")
cat("R^2 of PC1-5 explained by session:        ", round(pc_r2(y ~ session), 3), "\n")
cat("R^2 of PC1-5 explained by plate + session:", round(pc_r2(y ~ plate + session), 3), "\n")

# 3b. plate effect on B73 checks only (genetically identical -> any DE is technical)
yb <- y[, meta$genotype_class == "b73"]
if (nlevels(droplevels(yb$samples$plate)) > 1) {
  # plate effect in genetically identical B73 checks, adjusted for chamber session
  # (B73 checks are only in the grp1 sessions)
  yb$samples$plate <- droplevels(yb$samples$plate); yb$samples$session <- droplevels(yb$samples$session)
  db <- drop_ne(model.matrix(~ plate + session, data = yb$samples))
  yb <- estimateDisp(yb, db)
  tb <- glmQLFTest(glmQLFit(yb, db), coef = grep("^plate", colnames(db)))
  cat("B73 checks: genes with a plate effect (FDR < 0.05):",
      sum(p.adjust(tb$table$PValue, "BH") < fdr_cut), "of", nrow(yb), "\n")
  write.csv(topTags(tb, n = Inf)$table, file.path(out_dir, "b73_plate_effect.csv"))
}

# 3c. replicate concordance
# B73 is inbred, so every B73 well is a replicate of ONE genotype (the _01.._13 suffix is only a
# label): report all pairwise well-vs-well correlations. RIL/NIL: replicate wells of the same line.
b73_s <- meta$sample_id[meta$genotype_class == "b73"]
cb <- cor(logcpm[, b73_s]); ut <- upper.tri(cb)
b73_pairs <- data.frame(well1 = rownames(cb)[row(cb)[ut]], well2 = colnames(cb)[col(cb)[ut]], r = cb[ut])
b73_pairs$same_plate <- meta$plate[match(b73_pairs$well1, meta$sample_id)] ==
                        meta$plate[match(b73_pairs$well2, meta$sample_id)]
write.csv(b73_pairs, file.path(out_dir, "b73_pairwise_correlation.csv"), row.names = FALSE)
b73_mean_r <- data.frame(sample_id = b73_s, plate = meta$plate[match(b73_s, meta$sample_id)],
                         mean_r_to_other_b73 = (rowSums(cb) - 1) / (length(b73_s) - 1))
write.csv(b73_mean_r, file.path(out_dir, "b73_well_mean_r.csv"), row.names = FALSE)
cat(sprintf("B73 wells: %d, %d pairs; median r = %.3f (range %.2f-%.2f); same plate %.3f vs different plate %.3f\n",
            length(b73_s), nrow(b73_pairs), median(b73_pairs$r), min(b73_pairs$r), max(b73_pairs$r),
            median(b73_pairs$r[b73_pairs$same_plate]), median(b73_pairs$r[!b73_pairs$same_plate])))
cat("Lowest-concordance B73 wells:\n")
print(head(b73_mean_r[order(b73_mean_r$mean_r_to_other_b73), ], 5), row.names = FALSE)

nb <- meta[meta$genotype_class != "b73", ]
rep_geno <- names(which(table(nb$genotype) > 1))
rep_cor <- do.call(rbind, lapply(rep_geno, function(g) {
  s <- nb$sample_id[nb$genotype == g]
  cm <- cor(logcpm[, s])
  data.frame(genotype = g, class = nb$genotype_class[nb$genotype == g][1],
             n_wells = length(s), mean_r = mean(cm[upper.tri(cm)]),
             plates = paste(sort(unique(nb$plate[nb$genotype == g])), collapse = ","))
}))
write.csv(rep_cor, file.path(out_dir, "replicate_concordance.csv"), row.names = FALSE)
set.seed(1); rp <- replicate(500, { s <- sample(colnames(logcpm), 2); cor(logcpm[, s[1]], logcpm[, s[2]]) })
cat(sprintf("RIL/NIL replicate wells r = %.3f (median); random different-genotype pairs r = %.3f\n",
            median(rep_cor$mean_r), median(rp)))
cat("Lowest-concordance RIL/NIL replicates (possible sample swaps):\n")
print(head(rep_cor[order(rep_cor$mean_r), ], 8), row.names = FALSE)

# 3d. per-plate replicate check (label/layout check)
# Raw r is ~0.85 for ANY two wells (shared expression profile), so raw replicate r says little
# about labels. Here plate + session are regressed out and genes centred, leaving only how each well
# deviates from the average well. If labels are right, wells of the same line share deviations.
# For each replicate pair (a, b): observed = cor(a, b);
#   null = mean cor of a with random wells on b's plate (different line) and of b with random
#          wells on a's plate -> plate-matched, so a plate effect cannot create a difference.
# Expect ~50% of pairs beating null if labels are scrambled; well above 50% if correct.
# A pair counts toward every plate it touches; 'within' = both wells on that plate.
n_null <- 20
bdes <- drop_ne(model.matrix(env_formula(), data = meta))
adj  <- removeBatchEffect(logcpm, covariates = bdes[, -1, drop = FALSE])
adj  <- adj[head(order(apply(adj, 1, var), decreasing = TRUE), 2000), ]
adj  <- adj - rowMeans(adj)
Cadj <- cor(adj)

ln <- setNames(meta$line, meta$sample_id); pl <- setNames(as.character(meta$plate), meta$sample_id)
cl <- setNames(as.character(meta$genotype_class), meta$sample_id)
pairs <- do.call(rbind, lapply(names(which(table(meta$line) > 1)), function(g) {
  s <- meta$sample_id[meta$line == g]; cmb <- t(combn(s, 2))
  data.frame(line = g, class = unname(cl[s[1]]), a = cmb[, 1], b = cmb[, 2], stringsAsFactors = FALSE)
}))
set.seed(7)
null_r <- function(x, plate_y) {
  pool <- names(pl)[pl == plate_y & ln != ln[x]]
  mean(Cadj[x, sample(pool, min(n_null, length(pool)))])
}
pairs$plate_a <- pl[pairs$a]; pairs$plate_b <- pl[pairs$b]
pairs$obs  <- Cadj[cbind(pairs$a, pairs$b)]
pairs$null <- mapply(function(a, b) mean(c(null_r(a, pl[b]), null_r(b, pl[a]))), pairs$a, pairs$b)
pairs$beats_null <- pairs$obs > pairs$null
write.csv(pairs, file.path(out_dir, "replicate_vs_null_pairs.csv"), row.names = FALSE)

summ <- function(d, label, scope) {
  wp <- if (nrow(d) >= 5) suppressWarnings(wilcox.test(d$obs, d$null, paired = TRUE)$p.value) else NA
  data.frame(plate = label, scope = scope, n_pairs = nrow(d),
             n_ril_nil_pairs = sum(d$class != "b73"), n_b73_pairs = sum(d$class == "b73"),
             median_rep_r = round(median(d$obs), 3), median_null_r = round(median(d$null), 3),
             pct_beat_null = round(100 * mean(d$beats_null), 1), wilcox_p = signif(wp, 3))
}
plates <- levels(meta$plate)
plate_check <- rbind(
  summ(pairs, "all", "all pairs"),
  summ(pairs[pairs$class != "b73", ], "all", "RIL/NIL pairs only"),
  do.call(rbind, lapply(plates, function(p)
    summ(pairs[pairs$plate_a == p | pairs$plate_b == p, ], p, "any well on plate"))),
  do.call(rbind, lapply(plates, function(p) {
    d <- pairs[pairs$plate_a == p & pairs$plate_b == p, ]
    if (nrow(d)) summ(d, p, "both wells on plate") else NULL })))
write.csv(plate_check, file.path(out_dir, "replicate_vs_null_by_plate.csv"), row.names = FALSE)
cat("\nPer-plate replicate check (plate/run-adjusted; ~50% beating null = scrambled labels):\n")
print(plate_check, row.names = FALSE)
if (any(plate_check$scope == "any well on plate" & plate_check$pct_beat_null < 60))
  warning("A plate has replicate pairs near chance (<60% beating null) -- check that plate's layout")

# wells whose replicates look LESS alike than random -> candidate swaps / mislabels
well_flag <- do.call(rbind, lapply(unique(c(pairs$a, pairs$b)), function(s) {
  d <- pairs[pairs$a == s | pairs$b == s, ]
  data.frame(sample_id = s, line = ln[s], plate = pl[s], n_pairs = nrow(d),
             mean_obs_minus_null = round(mean(d$obs - d$null), 3), frac_beat = mean(d$beats_null))
}))
well_flag <- well_flag[order(well_flag$mean_obs_minus_null), ]
write.csv(well_flag, file.path(out_dir, "replicate_vs_null_wells.csv"), row.names = FALSE)
cat("RIL/NIL wells least like their own replicates (possible swaps):\n")
print(head(well_flag[cl[well_flag$sample_id] != "b73", ], 10), row.names = FALSE)

pairs$plates <- ifelse(pairs$plate_a == pairs$plate_b, paste0("P", pairs$plate_a),
                       paste0("P", pmin(pairs$plate_a, pairs$plate_b), "-P", pmax(pairs$plate_a, pairs$plate_b)))
p_rep <- ggplot(pairs, aes(plates, obs - null, colour = class == "b73")) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_boxplot(outlier.shape = NA, colour = "grey30") +
  geom_jitter(width = 0.2, size = 0.8, alpha = 0.6) +
  scale_colour_manual(values = c(`FALSE` = "#2b8cbe", `TRUE` = "#d95f0e"),
                      labels = c("RIL/NIL", "B73"), name = NULL) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Plates of the two replicate wells", y = "Replicate r minus plate-matched null r",
       title = "Replicate wells vs random same-plate wells (above 0 = labels consistent)")
ggsave(file.path(out_dir, "replicate_vs_null_by_plate.png"), p_rep, width = 8, height = 4.5, dpi = 300)

# 3e. chamber position within session
# Does position in the chamber (distance from door, place along 1-17) explain expression once
# plate + session are in the model? Gene-level F-test on the position terms + PC R^2.
# SpATS on plant weight found small, run-specific spatial trends (1-8% of variance), so expect
# few genes here; in this dataset it found far more (see output), so USE_POSITION is TRUE.
{
  dpos <- drop_ne(model.matrix(as.formula(paste("~ genotype_class + plate + session +", pos_terms)), data = meta))
  pos_cols <- grep("^door$|^depth_s", colnames(dpos))
  fpos <- eBayes(lmFit(voom(y, dpos), dpos))
  tpos <- topTable(fpos, coef = pos_cols, number = Inf, sort.by = "F")
  n_pos <- sum(tpos$adj.P.Val < fdr_cut)
  write.csv(data.frame(gene_id = rownames(tpos), tpos), file.path(out_dir, "chamber_position_test.csv"), row.names = FALSE)
  adj_pos <- removeBatchEffect(logcpm, covariates = drop_ne(model.matrix(~ plate + session, data = meta))[, -1, drop = FALSE])
  pcp <- prcomp(t(adj_pos[head(order(apply(adj_pos, 1, var), decreasing = TRUE), 2000), ]))
  r2_pos <- sapply(1:10, function(i) summary(lm(as.formula(paste("pcp$x[, i] ~", pos_terms)), data = meta))$r.squared)
  n_door  <- sum(topTable(fpos, coef = "door", number = Inf)$adj.P.Val < fdr_cut)
  n_depth <- sum(topTable(fpos, coef = grep("^depth_s", colnames(dpos)), number = Inf)$adj.P.Val < fdr_cut)
  cat(sprintf("\nChamber position (after plate + session): %d of %d genes at FDR < %.2f (%.1f%%); door axis alone %d, 1-17 axis alone %d\n",
              n_pos, nrow(y), fdr_cut, 100 * n_pos / nrow(y), n_door, n_depth))
  cat("R^2 of PC1-10 (plate/session-adjusted) explained by position:", round(r2_pos, 3), "\n")
  cat(if (n_pos > 0.01 * nrow(y) || max(r2_pos) > 0.05)
        "-> position has a detectable effect: keep USE_POSITION <- TRUE\n"
      else "-> position effect is negligible: USE_POSITION <- FALSE is fine\n")
}
