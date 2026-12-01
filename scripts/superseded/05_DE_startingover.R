
# ============================================================
# STEP 1: INITIAL RNA-SEQ QC SUMMARY
# Diagnostic only: does not remove samples or genes
# ============================================================

library(Matrix)
library(edgeR)

# 1. Confirm sample IDs match
stopifnot(!anyDuplicated(colnames(counts)))
stopifnot(!anyDuplicated(meta$sample_id))

missing_metadata <- setdiff(colnames(counts), meta$sample_id)
extra_metadata <- setdiff(meta$sample_id, colnames(counts))

cat("\n--- SAMPLE ID CHECK ---\n")
cat("Samples in count matrix:", ncol(counts), "\n")
cat("Samples in metadata:", nrow(meta), "\n")
cat("Count samples missing from metadata:", length(missing_metadata), "\n")
cat("Metadata samples missing from counts:", length(extra_metadata), "\n")

# Stop if we cannot safely match all count-matrix samples
if (length(missing_metadata) > 0) {
  stop("Some count-matrix samples are missing from metadata.")
}

# Reorder metadata to match count matrix
meta_qc <- meta[match(colnames(counts), meta$sample_id), ]
stopifnot(identical(meta_qc$sample_id, colnames(counts)))

# 2. Calculate sample-level QC metrics
sample_qc_summary <- data.frame(
  sample_id = colnames(counts),
  library_size = as.numeric(Matrix::colSums(counts)),
  detected_genes = as.numeric(Matrix::colSums(counts > 0)),
  stringsAsFactors = FALSE
)

# Add available metadata columns
for (v in c("genotype_class_trimmed", "genotype_class",
            "plate", "run", "experimental_group")) {
  if (v %in% names(meta_qc)) {
    sample_qc_summary[[v]] <- meta_qc[[v]]
  }
}

# 3. Check existing low-UMI flags from sample_qc.csv
# This is the threshold used in your earlier pipeline.
# We are reporting flags, NOT excluding samples here.

qc_file <- "data/processed/sample_qc.csv"

if (file.exists(qc_file)) {
  original_qc <- read.csv(qc_file, stringsAsFactors = FALSE)

  if (all(c("sample_id", "frac_of_pool_median") %in%
          names(original_qc))) {

    sample_qc_summary$frac_of_pool_median <-
      original_qc$frac_of_pool_median[
        match(sample_qc_summary$sample_id, original_qc$sample_id)
      ]

    sample_qc_summary$low_UMI_flag <-
      !is.na(sample_qc_summary$frac_of_pool_median) &
      sample_qc_summary$frac_of_pool_median < 0.10

  } else {
    warning("QC file lacks expected columns; low-UMI flags not calculated.")
  }

} else {
  warning("QC file not found at: ", qc_file,
          ". Check the working directory or file path.")
}

# 4. Summarize sample-level QC
cat("\n--- LIBRARY SIZE SUMMARY ---\n")
print(summary(sample_qc_summary$library_size))

cat("\n--- DETECTED GENES PER SAMPLE ---\n")
print(summary(sample_qc_summary$detected_genes))

if ("low_UMI_flag" %in% names(sample_qc_summary)) {
  cat("\n--- EXISTING LOW-UMI FLAGS ---\n")
  print(table(sample_qc_summary$low_UMI_flag, useNA = "ifany"))

  cat("\nFlagged sample IDs:\n")
  print(sample_qc_summary$sample_id[
    sample_qc_summary$low_UMI_flag %in% TRUE
  ])
}

# 5. Count genes before and after edgeR expression filtering
y_qc <- edgeR::DGEList(counts = counts)

keep_gene <- edgeR::filterByExpr(
  y_qc,
  min.count = 10,
  min.prop = 0.20
)

cat("\n--- GENE FILTERING ---\n")
cat("Genes before filtering:", nrow(counts), "\n")
cat("All-zero genes:", sum(Matrix::rowSums(counts) == 0), "\n")
cat("Genes retained by filterByExpr:", sum(keep_gene), "\n")
cat("Genes filtered out:", sum(!keep_gene), "\n")

# 6. Save the report for later inspection
dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)

write.csv(
  sample_qc_summary,
  "results/qc/sample_qc_summary.csv",
  row.names = FALSE
)

write.csv(
  data.frame(
    gene_id = rownames(counts),
    keep_after_expression_filter = keep_gene
  ),
  "results/qc/gene_expression_filter.csv",
  row.names = FALSE
)

cat("\nSaved sample QC to results/qc/sample_qc_summary.csv\n")
cat("Saved gene filter results to results/qc/gene_expression_filter.csv\n")


# Preliminary gene filtering using genotype class

# Make sure metadata is aligned to count-matrix columns
meta_qc <- meta[match(colnames(counts), meta$sample_id), ]

stopifnot(identical(meta_qc$sample_id, colnames(counts)))

# Check genotype-class counts
print(table(meta_qc$genotype_class_trimmed, useNA = "ifany"))

# Create a group-aware filter
y_qc <- edgeR::DGEList(counts = counts)

keep_gene <- edgeR::filterByExpr(
  y_qc,
  group = factor(meta_qc$genotype_class_trimmed),
  min.count = 10,
  min.prop = 0.20
)

cat("Genes before filtering:", nrow(counts), "\n")
cat("Genes retained:", sum(keep_gene), "\n")
cat("Genes filtered out:", sum(!keep_gene), "\n")

write.csv(
  data.frame(
    gene_id = rownames(counts),
    keep_after_expression_filter = keep_gene
  ),
  "results/qc/gene_expression_filter.csv",
  row.names = FALSE
)


# ============================================================
# STEP 2: INVESTIGATE LOW-UMI SAMPLES
# ============================================================

# sample_qc_summary was created in the previous step

# Sort samples from lowest to highest library size
sample_qc_summary <- sample_qc_summary[
  order(sample_qc_summary$library_size),
]

# Show the 15 samples with the smallest library sizes
cat("\n--- 15 LOWEST LIBRARY SIZES ---\n")

cols_to_show <- intersect(
  c("sample_id", "library_size", "detected_genes",
    "low_UMI_flag", "genotype_class_trimmed",
    "plate", "run", "experimental_group"),
  names(sample_qc_summary)
)

print(
  head(sample_qc_summary[, cols_to_show, drop = FALSE], 15),
  row.names = FALSE
)

# Show all eight samples flagged by the original QC rule
cat("\n--- ALL LOW-UMI FLAGGED SAMPLES ---\n")

if ("low_UMI_flag" %in% names(sample_qc_summary)) {
  print(
    sample_qc_summary[
      sample_qc_summary$low_UMI_flag %in% TRUE,
      cols_to_show,
      drop = FALSE
    ],
    row.names = FALSE
  )
}

### REMOVE LOW UMI COUNT SAMPLES - 8 in total ###

# Exclude all 8 flagged low-UMI samples
exclude_ids <- c(
  "PN1_SID78",
  "PN1_SID73",
  "PN2_SID155",
  "PN3_SID210",
  "PN3_SID208",
  "PN3_SID202",
  "PN4_SID322",
  "PN4_SID353"
)

# Create analysis objects without modifying the originals
keep_samples <- !colnames(counts) %in% exclude_ids

counts_de <- counts[, keep_samples, drop = FALSE]

meta_de <- meta[
  match(colnames(counts_de), meta$sample_id),
  ,
  drop = FALSE
]

stopifnot(identical(meta_de$sample_id, colnames(counts_de)))

cat("Original samples:", ncol(counts), "\n")
cat("Excluded samples:", length(exclude_ids), "\n")
cat("Samples retained:", ncol(counts_de), "\n")

cat("\nSamples retained per genotype class:\n")
print(table(meta_de$genotype_class_trimmed))

# Save the exclusion record
dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)

write.csv(
  data.frame(
    sample_id = exclude_ids,
    reason = "Low UMI flag and very low library size/detected genes",
    status = "Excluded from primary analysis"
  ),
  "results/qc/sample_exclusions.csv",
  row.names = FALSE
)

# Create a variable for all six physical chamber runs
meta_de$chamber_run <- interaction(
  meta_de$run,
  meta_de$experimental_group,
  sep = "_",
  drop = TRUE
)

# Check sample numbers per chamber run
table(meta_de$chamber_run)

# ============================================================
# STEP 3: GROUP-AWARE GENE FILTERING with removed samples
# ============================================================


# Recalculate gene filtering using the updated 375-sample dataset

stopifnot(ncol(counts_de) == 375)
stopifnot(identical(meta_de$sample_id, colnames(counts_de)))

design_de_qc <- model.matrix(
  ~ 0 + factor(meta_de$genotype_class_trimmed)
)
colnames(design_de_qc) <- c("b73", "nil", "ril")

y_de_qc <- edgeR::DGEList(counts = counts_de)

keep_gene_de <- edgeR::filterByExpr(
  y_de_qc,
  design = design_de_qc,
  min.count = 10
)

cat("Samples in updated dataset:", ncol(counts_de), "\n")
cat("Genes before filtering:", nrow(counts_de), "\n")
cat("Genes retained:", sum(keep_gene_de), "\n")
cat("Genes filtered out:", sum(!keep_gene_de), "\n")

counts_de_filtered <- counts_de[keep_gene_de, , drop = FALSE]

cat(
  "Filtered matrix:",
  nrow(counts_de_filtered), "genes x",
  ncol(counts_de_filtered), "samples\n"
)

write.csv(
  data.frame(
    gene_id = rownames(counts_de),
    keep_after_expression_filter = keep_gene_de
  ),
  "results/qc/gene_expression_filter.csv",
  row.names = FALSE
)

keep_gene_de <- edgeR::filterByExpr(
  y_de_qc,
  design = design_de_qc,
  min.count = 10
)


### Make QC PLots ###

library(ggplot2)

# QC metrics from the original matrix, so excluded samples remain visible
qc_plot <- data.frame(
  sample_id = colnames(counts),
  library_size = as.numeric(Matrix::colSums(counts)),
  detected_genes = as.numeric(Matrix::colSums(counts > 0))
)

qc_plot$excluded <- qc_plot$sample_id %in% exclude_ids

# Add genotype class
qc_plot$genotype_class <- meta$genotype_class_trimmed[
  match(qc_plot$sample_id, meta$sample_id)
]

# Library size plot
p_library <- ggplot(
  qc_plot,
  aes(x = reorder(sample_id, library_size),
      y = library_size,
      color = excluded)
) +
  geom_point(size = 1.8, alpha = 0.8) +
  scale_y_log10() +
  scale_color_manual(
    values = c("FALSE" = "grey45", "TRUE" = "red3"),
    labels = c("FALSE" = "Retained", "TRUE" = "Excluded")
  ) +
  labs(
    title = "RNA-seq library sizes",
    x = "Samples (ordered by library size)",
    y = "Total counts (log10 scale)",
    color = "QC status"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

print(p_library)

# Detected genes plot
p_detected <- ggplot(
  qc_plot,
  aes(x = reorder(sample_id, detected_genes),
      y = detected_genes,
      color = excluded)
) +
  geom_point(size = 1.8, alpha = 0.8) +
  scale_color_manual(
    values = c("FALSE" = "grey45", "TRUE" = "red3"),
    labels = c("FALSE" = "Retained", "TRUE" = "Excluded")
  ) +
  labs(
    title = "Detected genes per sample",
    x = "Samples (ordered by detected genes)",
    y = "Genes with at least one count",
    color = "QC status"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

print(p_detected)

# Save plots
dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)

ggsave("results/qc/library_sizes.png", p_library,
       width = 10, height = 5, dpi = 300)

ggsave("results/qc/detected_genes.png", p_detected,
       width = 10, height = 5, dpi = 300)


### --------- PCA DIANGOSTICS------------###

library(edgeR)
library(ggplot2)

# 1. Normalize and transform counts
y_pca <- edgeR::DGEList(counts = counts_de)

y_pca <- edgeR::calcNormFactors(y_pca, method = "TMM")

logcpm_pca <- edgeR::cpm(
  y_pca,
  log = TRUE,
  prior.count = 2
)

# Use the 2,000 most variable retained genes for PCA
logcpm_filtered <- logcpm_pca[keep_gene_de, , drop = FALSE]

gene_variance <- apply(logcpm_filtered, 1, var)
top_n <- min(2000, length(gene_variance))

top_genes <- names(
  sort(gene_variance, decreasing = TRUE)[seq_len(top_n)]
)

pca_input <- t(logcpm_filtered[top_genes, , drop = FALSE])

pca <- prcomp(pca_input, center = TRUE, scale. = FALSE)

# Percentage of variance explained
pve <- 100 * pca$sdev^2 / sum(pca$sdev^2)

pca_df <- data.frame(
  sample_id = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

# Align metadata with PCA samples
meta_pca <- meta_de[
  match(pca_df$sample_id, meta_de$sample_id),
  ,
  drop = FALSE
]

stopifnot(identical(meta_pca$sample_id, pca_df$sample_id))

pca_df$genotype_class <- meta_pca$genotype_class_trimmed
pca_df$plate <- factor(meta_pca$plate)
pca_df$chamber_run <- interaction(
  meta_pca$run,
  meta_pca$experimental_group,
  sep = "_",
  drop = TRUE
)

# Reusable plotting function
plot_pca <- function(color_var, plot_title, legend_title) {
  ggplot(
    pca_df,
    aes(x = PC1, y = PC2, color = .data[[color_var]])
  ) +
    geom_point(size = 2.5, alpha = 0.8) +
    labs(
      title = plot_title,
      x = sprintf("PC1 (%.1f%%)", pve[1]),
      y = sprintf("PC2 (%.1f%%)", pve[2]),
      color = legend_title
    ) +
    theme_bw(base_size = 12)
}

p_genotype <- plot_pca(
  "genotype_class",
  "PCA colored by genotype class",
  "Genotype class"
)

p_plate <- plot_pca(
  "plate",
  "PCA colored by plate",
  "Plate"
)

p_run <- plot_pca(
  "chamber_run",
  "PCA colored by chamber run",
  "Chamber run"
)

print(p_genotype)
print(p_plate)
print(p_run)

# Save plots and variance information
dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)

ggsave("results/qc/PCA_genotype_class.png",
       p_genotype, width = 7, height = 5, dpi = 300)

ggsave("results/qc/PCA_plate.png",
       p_plate, width = 7, height = 5, dpi = 300)

ggsave("results/qc/PCA_chamber_run.png",
       p_run, width = 7, height = 5, dpi = 300)

write.csv(
  data.frame(
    PC = paste0("PC", seq_along(pve)),
    variance_explained_percent = pve
  ),
  "results/qc/PCA_variance_explained.csv",
  row.names = FALSE
)

cat("PC1 variance explained:", round(pve[1], 2), "%\n")
cat("PC2 variance explained:", round(pve[2], 2), "%\n")


# Calculate how much variation in each PC is associated
# with genotype class, plate, and chamber run

pc_r2 <- function(pc, variable) {
  summary(lm(pc ~ variable))$r.squared
}

# Define the factors using metadata aligned to the PCA samples
genotype_class <- factor(meta_pca$genotype_class_trimmed)
plate <- factor(meta_pca$plate)
chamber_run <- interaction(
  meta_pca$run,
  meta_pca$experimental_group,
  sep = "_",
  drop = TRUE
)

# Evaluate the first five PCs, or fewer if unavailable
for (i in seq_len(min(5, ncol(pca$x)))) {
  pc_values <- pca$x[, i]

  cat("\nPC", i, "\n")
  cat("  Genotype class R²:",
      round(pc_r2(pc_values, genotype_class), 3), "\n")
  cat("  Plate R²:",
      round(pc_r2(pc_values, plate), 3), "\n")
  cat("  Chamber run R²:",
      round(pc_r2(pc_values, chamber_run), 3), "\n")
}







# 1. Confirm sample numbers and factor levels
cat("Samples in DE analysis:", nrow(meta_de), "\n\n")

cat("Genotype class:\n")
print(table(meta_de$genotype_class_trimmed))

cat("\nPlate:\n")
print(table(meta_de$plate))

cat("\nRun x experimental group:\n")
print(table(meta_de$run, meta_de$experimental_group))

# 2. Define the six chamber sessions
meta_de$chamber_run <- interaction(
  meta_de$run,
  meta_de$experimental_group,
  sep = "_",
  drop = TRUE
)

cat("\nChamber run:\n")
print(table(meta_de$chamber_run))

# 3. Inspect the spatial metadata
cat("\nMetadata columns:\n")
print(names(meta_de))

cat("\nUnique values / number of levels:\n")
for (v in c("row", "column", "plate_pos")) {
  if (v %in% names(meta_de)) {
    cat("\n", v, "\n")
    print(head(sort(unique(as.character(meta_de[[v]]))), 20))
    cat("Number of unique values:",
        length(unique(meta_de[[v]])), "\n")
  }
}

# 4. Check genotype representation across sessions and plates
cat("\nGenotype class by chamber run:\n")
print(table(meta_de$chamber_run,
            meta_de$genotype_class_trimmed))

cat("\nGenotype class by plate:\n")
print(table(meta_de$plate,
            meta_de$genotype_class_trimmed))

print(table(meta_de$plate, meta_de$chamber_run))


##### check whether design factors can be estimated
#### check the models for 3 pairwise comparisons

# Ensure factors are defined consistently
meta_de$genotype_class_trimmed <- factor(
  meta_de$genotype_class_trimmed
)
meta_de$plate <- factor(meta_de$plate)
meta_de$chamber_run <- factor(meta_de$chamber_run)

# Compare the three biological contrasts

comparisons <- list(
  RIL_vs_B73 = c("ril", "b73"),
  NIL_vs_B73 = c("nil", "b73"),
  RIL_vs_NIL = c("ril", "nil")
)

candidate_formulas <- list(
  genotype_only = ~ genotype_class_trimmed,
  plus_chamber = ~ chamber_run + genotype_class_trimmed,
  plus_plate = ~ plate + genotype_class_trimmed,
  plate_and_chamber =
    ~ plate + chamber_run + genotype_class_trimmed
)

for (comp_name in names(comparisons)) {
  groups <- comparisons[[comp_name]]

  d <- droplevels(subset(
    meta_de,
    genotype_class_trimmed %in% groups &
      chamber_run %in% c("1_1", "2_1", "3_1")
  ))

  # Explicitly remove any unused levels
  d$genotype_class_trimmed <- droplevels(
    factor(d$genotype_class_trimmed)
  )
  d$plate <- droplevels(factor(d$plate))
  d$chamber_run <- droplevels(factor(d$chamber_run))

  cat("\n====================\n", comp_name, "\n")
  cat("Samples:", nrow(d), "\n")
  print(table(d$genotype_class_trimmed, d$chamber_run))

  for (f_name in names(candidate_formulas)) {
    design <- model.matrix(candidate_formulas[[f_name]], data = d)
    rnk <- qr(design)$rank
    full_rank <- rnk == ncol(design)

    kappa_value <- if (full_rank) kappa(design) else NA_real_

    cat(
      f_name,
      "| rank:", rnk, "/", ncol(design),
      "| full rank:", full_rank,
      "| condition number:", round(kappa_value, 2), "\n"
    )
  }
}


### test chamber patterns in PCA ###

# Align metadata with PCA scores
stopifnot(identical(
  rownames(pca$x),
  meta_pca$sample_id
))

spatial_df <- meta_pca
spatial_df$chamber_run <- factor(
  interaction(
    spatial_df$run,
    spatial_df$experimental_group,
    sep = "_",
    drop = TRUE
  )
)
spatial_df$row <- factor(spatial_df$row)
spatial_df$column <- factor(spatial_df$column)

# Compare models with and without physical position
for (i in seq_len(min(5, ncol(pca$x)))) {
  spatial_df$PC <- pca$x[, i]

  m0 <- lm(PC ~ chamber_run, data = spatial_df)
  m_row <- lm(PC ~ chamber_run + row, data = spatial_df)
  m_col <- lm(PC ~ chamber_run + column, data = spatial_df)
  m_both <- lm(
    PC ~ chamber_run + row + column,
    data = spatial_df
  )

  cat("\nPC", i, "\n")
  cat("R2 chamber only:", round(summary(m0)$r.squared, 3), "\n")
  cat("R2 + row:", round(summary(m_row)$r.squared, 3), "\n")
  cat("R2 + column:", round(summary(m_col)$r.squared, 3), "\n")
  cat("R2 + row + column:", round(summary(m_both)$r.squared, 3), "\n")

  cat("Row added-effect p-value:",
      signif(anova(m0, m_row)$`Pr(>F)`[2], 3), "\n")
  cat("Column added-effect p-value:",
      signif(anova(m0, m_col)$`Pr(>F)`[2], 3), "\n")
  cat("Joint spatial-effect p-value:",
      signif(anova(m0, m_both)$`Pr(>F)`[2], 3), "\n")
}

## test row and column explain additional PCA variation after accounting for both chamber run and genotype class.
spatial_df$genotype_class <- droplevels(
  factor(spatial_df$genotype_class_trimmed)
)

for (i in seq_len(min(5, ncol(pca$x)))) {
  spatial_df$PC <- pca$x[, i]

  m_base <- lm(
    PC ~ chamber_run + genotype_class,
    data = spatial_df
  )

  m_row <- lm(
    PC ~ chamber_run + genotype_class + row,
    data = spatial_df
  )

  m_col <- lm(
    PC ~ chamber_run + genotype_class + column,
    data = spatial_df
  )

  m_both <- lm(
    PC ~ chamber_run + genotype_class + row + column,
    data = spatial_df
  )

  cat("\nPC", i, "\n")
  cat("Base R²:", round(summary(m_base)$r.squared, 3), "\n")
  cat("With row R²:", round(summary(m_row)$r.squared, 3), "\n")
  cat("With column R²:", round(summary(m_col)$r.squared, 3), "\n")
  cat("With both R²:", round(summary(m_both)$r.squared, 3), "\n")

  cat("Row added-effect p:",
      signif(anova(m_base, m_row)$`Pr(>F)`[2], 3), "\n")
  cat("Column added-effect p:",
      signif(anova(m_base, m_col)$`Pr(>F)`[2], 3), "\n")
  cat("Joint spatial p:",
      signif(anova(m_base, m_both)$`Pr(>F)`[2], 3), "\n")
}


### verifu the patial structure and the available covariates in the current objects


library(dplyr)
library(edgeR)

# Add chamber session if it has not already been created
meta_de <- meta_de %>%
  mutate(
    chamber_run = interaction(
      run, experimental_group,
      sep = "_", drop = TRUE
    ),
    genotype_class_trimmed = factor(genotype_class_trimmed),
    plate = factor(plate),
    row = factor(row),
    column = factor(column)
  )

# Restrict class-level DE to the first three shared sessions
meta_shared <- meta_de %>%
  filter(chamber_run %in% c("1_1", "2_1", "3_1")) %>%
  droplevels()

# Match the count matrix to the subset metadata
counts_shared <- counts_de[, meta_shared$sample_id, drop = FALSE]

stopifnot(identical(colnames(counts_shared), meta_shared$sample_id))

# Check class representation by session and spatial position
with(meta_shared, table(chamber_run, genotype_class_trimmed))
with(meta_shared, table(chamber_run, row))
with(meta_shared, table(chamber_run, column))

# Check plate representation by session
with(meta_shared, table(chamber_run, plate))


####### check if proposed DE models are estimable ##############


# Candidate models for pairwise class comparisons
model_formulas <- list(
  M0_genotype = ~ genotype_class_trimmed,
  M1_session = ~ chamber_run + genotype_class_trimmed,
  M2_plate = ~ plate + genotype_class_trimmed,
  M3_session_plate = ~ chamber_run + plate +
    genotype_class_trimmed,
  M4_spatial = ~ chamber_run + row + column +
    genotype_class_trimmed,
  M5_full = ~ chamber_run + plate + row + column +
    genotype_class_trimmed
)

comparisons <- list(
  RIL_vs_B73 = c("b73", "ril"),
  NIL_vs_B73 = c("b73", "nil"),
  RIL_vs_NIL = c("nil", "ril")
)

check_design <- function(classes, dat, formulas) {
  d <- droplevels(
    dat[dat$genotype_class_trimmed %in% classes, ]
  )

  d$genotype_class_trimmed <-
    factor(d$genotype_class_trimmed, levels = classes)

  do.call(rbind, lapply(names(formulas), function(m) {
    mm <- model.matrix(formulas[[m]], data = d)
    r <- qr(mm)$rank

    data.frame(
      model = m,
      n_samples = nrow(mm),
      n_coefficients = ncol(mm),
      rank = r,
      full_rank = r == ncol(mm),
      condition_number = if (r == ncol(mm)) kappa(mm) else NA_real_
    )
  }))
}

design_results <- do.call(rbind, lapply(
  names(comparisons),
  function(comp) {
    out <- check_design(
      comparisons[[comp]], meta_shared, model_formulas
    )
    out$comparison <- comp
    out
  }
))

design_results <- design_results[
  , c("comparison", "model", "n_samples",
      "n_coefficients", "rank", "full_rank",
      "condition_number")
]

print(design_results, row.names = FALSE)



### -------- Testing out Different models on our pairwise comparisons ----------- ####


library(edgeR)
library(dplyr)
library(tibble)
library(purrr)
library(readr)

# --------------------------------------------------
# 1. Set up output directories and sample alignment
# --------------------------------------------------

out_dir <- "results/DE_model_comparison"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "gene_results"),
           showWarnings = FALSE)

stopifnot(!anyDuplicated(meta_shared$sample_id))
stopifnot(all(meta_shared$sample_id %in% colnames(counts_de)))

# Explicitly align counts to metadata
counts_shared <- counts_de[
  , match(meta_shared$sample_id, colnames(counts_de)),
  drop = FALSE
]

stopifnot(identical(colnames(counts_shared),
                    meta_shared$sample_id))

# Ensure relevant variables are factors
meta_shared <- meta_shared %>%
  mutate(
    chamber_run = factor(chamber_run),
    plate = factor(plate),
    row = factor(row),
    column = factor(column),
    genotype_class_trimmed =
      as.character(genotype_class_trimmed)
  )

# --------------------------------------------------
# 2. Define comparisons and model formulas
# --------------------------------------------------

comparisons <- list(
  RIL_vs_B73 = c(reference = "b73", target = "ril"),
  NIL_vs_B73 = c(reference = "b73", target = "nil"),
  RIL_vs_NIL = c(reference = "nil", target = "ril")
)

model_formulas <- list(
  M0_genotype = ~ genotype_class_trimmed,
  M1_session = ~ chamber_run + genotype_class_trimmed,
  M2_plate = ~ plate + genotype_class_trimmed,
  M3_session_plate =
    ~ chamber_run + plate + genotype_class_trimmed,
  M4_spatial =
    ~ chamber_run + row + column + genotype_class_trimmed,
  M5_full =
    ~ chamber_run + plate + row + column +
      genotype_class_trimmed
)

# M1 and M3 are the priority models
priority_models <- c("M1_session", "M3_session_plate")

all_results <- list()
model_summaries <- list()
design_checks <- list()
fit_diagnostics <- list()

# --------------------------------------------------
# 3. Fit all models for each comparison
# --------------------------------------------------

for (comp in names(comparisons)) {

  message("Starting comparison: ", comp)

  reference <- comparisons[[comp]][["reference"]]
  target <- comparisons[[comp]][["target"]]

  # Restrict to the two classes for this comparison
  idx <- meta_shared$genotype_class_trimmed %in%
    c(reference, target)

  meta_sub <- droplevels(meta_shared[idx, ])
  counts_sub <- counts_shared[, idx, drop = FALSE]

  # Reference class first; target class second
  meta_sub$genotype_class_trimmed <- factor(
    meta_sub$genotype_class_trimmed,
    levels = c(reference, target)
  )

  stopifnot(identical(colnames(counts_sub),
                      meta_sub$sample_id))

  # Create design matrices and check rank
  designs <- lapply(model_formulas, function(f) {
    model.matrix(f, data = meta_sub)
  })

  design_info <- map2_dfr(
    designs, names(designs),
    function(mm, model_name) {
      rank <- qr(mm)$rank
      tibble(
        comparison = comp,
        model = model_name,
        n_samples = nrow(mm),
        n_coefficients = ncol(mm),
        rank = rank,
        full_rank = rank == ncol(mm),
        condition_number =
          if (rank == ncol(mm)) kappa(mm) else NA_real_
      )
    }
  )

  design_checks[[comp]] <- design_info

  if (any(!design_info$full_rank)) {
    stop("At least one design is rank deficient in ", comp)
  }

  # Filter once per comparison using M1.
  # All six models then use exactly the same genes.
  y <- DGEList(counts = counts_sub)
  keep <- filterByExpr(y, design = designs$M1_session)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")

  message("Genes retained for ", comp, ": ", sum(keep))

  # Save normalization information
  write_csv(
    tibble(
      sample_id = meta_sub$sample_id,
      library_size = y$samples$lib.size,
      norm_factor = y$samples$norm.factors
    ),
    file.path(out_dir, paste0(comp, "_normalization.csv"))
  )

  # Fit all six models using the same normalized DGEList
  for (model_name in names(model_formulas)) {

    design <- designs[[model_name]]

    # Find the target-vs-reference genotype coefficient
    coef_name <- paste0(
      "genotype_class_trimmed", target
    )

    if (!coef_name %in% colnames(design)) {
      stop("Could not find coefficient ", coef_name,
           " for ", comp, " / ", model_name)
    }

    # edgeR quasi-likelihood pipeline
    y_model <- estimateDisp(y, design, robust = TRUE)
    fit <- glmQLFit(y_model, design, robust = TRUE)

    test <- glmQLFTest(
      fit,
      coef = which(colnames(design) == coef_name)
    )

    tab <- topTags(test, n = Inf, sort.by = "none")$table %>%
      rownames_to_column("gene_id") %>%
      as_tibble() %>%
      mutate(
        comparison = comp,
        reference = reference,
        target = target,
        model = model_name,
        direction = case_when(
          logFC > 0 ~ paste0("Higher in ", target),
          logFC < 0 ~ paste0("Higher in ", reference),
          TRUE ~ "No estimated difference"
        ),
        significant_FDR_05 = FDR < 0.05,
        significant_FDR_10 = FDR < 0.10
      )

    key <- paste(comp, model_name, sep = "__")
    all_results[[key]] <- tab

    # Save full gene-level result table
    write_csv(
      tab,
      file.path(
        out_dir, "gene_results",
        paste0(comp, "__", model_name, ".csv")
      )
    )

    # Model summary
    model_summaries[[key]] <- tibble(
      comparison = comp,
      reference = reference,
      target = target,
      model = model_name,
      n_samples = ncol(y),
      n_genes_tested = nrow(tab),
      n_FDR_05 = sum(tab$FDR < 0.05, na.rm = TRUE),
      n_FDR_10 = sum(tab$FDR < 0.10, na.rm = TRUE),
      n_up_in_target_FDR_05 =
        sum(tab$FDR < 0.05 & tab$logFC > 0, na.rm = TRUE),
      n_up_in_reference_FDR_05 =
        sum(tab$FDR < 0.05 & tab$logFC < 0, na.rm = TRUE),
      median_abs_logFC = median(abs(tab$logFC), na.rm = TRUE)
    )

    # Basic fitting diagnostics
    fit_diagnostics[[key]] <- tibble(
      comparison = comp,
      model = model_name,
      residual_df_min = min(fit$df.residual),
      residual_df_max = max(fit$df.residual),
      median_dispersion = median(y_model$tagwise.dispersion,
                                 na.rm = TRUE)
    )

    message("  Finished: ", model_name)
  }
}

# --------------------------------------------------
# 4. Combine and save summary outputs
# --------------------------------------------------

results_long <- bind_rows(all_results)
summary_table <- bind_rows(model_summaries)
design_table <- bind_rows(design_checks)
diagnostics_table <- bind_rows(fit_diagnostics)

write_csv(summary_table,
          file.path(out_dir, "model_summary.csv"))
write_csv(design_table,
          file.path(out_dir, "design_checks.csv"))
write_csv(diagnostics_table,
          file.path(out_dir, "fit_diagnostics.csv"))

saveRDS(all_results,
        file.path(out_dir, "all_gene_results.rds"))
saveRDS(results_long,
        file.path(out_dir, "all_gene_results_long.rds"))

# Save priority-model results separately
priority_results <- results_long %>%
  filter(model %in% priority_models)

write_csv(
  priority_results,
  file.path(out_dir, "priority_M1_M3_gene_results.csv")
)

# Print the summary for review
print(
  summary_table %>%
    arrange(comparison, model),
  n = Inf
)

message("All DE models completed. Results saved to: ", out_dir)


#### --- directly compare M1 and M3 --- ####

library(dplyr)
library(readr)
library(tidyr)

out_dir <- "results/DE_model_comparison"

priority <- read_csv(
  file.path(out_dir, "priority_M1_M3_gene_results.csv"),
  show_col_types = FALSE
)

# Compare M1 and M3 gene-level results
m1_m3_comparison <- priority %>%
  filter(model %in% c("M1_session", "M3_session_plate")) %>%
  select(
    comparison, gene_id, model, logFC, PValue, FDR,
    significant_FDR_05
  ) %>%
  pivot_wider(
    names_from = model,
    values_from = c(logFC, PValue, FDR, significant_FDR_05)
  ) %>%
  mutate(
    delta_logFC =
      logFC_M3_session_plate - logFC_M1_session,
    same_logFC_direction =
      sign(logFC_M1_session) == sign(logFC_M3_session_plate),
    significant_in_both =
      significant_FDR_05_M1_session &
      significant_FDR_05_M3_session_plate,
    significant_M1_only =
      significant_FDR_05_M1_session &
      !significant_FDR_05_M3_session_plate,
    significant_M3_only =
      !significant_FDR_05_M1_session &
      significant_FDR_05_M3_session_plate
  )

write_csv(
  m1_m3_comparison,
  file.path(out_dir, "M1_vs_M3_gene_comparison.csv")
)

# Summarize stability of estimates and significance
comparison_stability <- m1_m3_comparison %>%
  group_by(comparison) %>%
  summarise(
    genes_compared = sum(
      !is.na(logFC_M1_session) &
      !is.na(logFC_M3_session_plate)
    ),
    logFC_correlation = cor(
      logFC_M1_session,
      logFC_M3_session_plate,
      use = "complete.obs"
    ),
    median_absolute_logFC_change =
      median(abs(delta_logFC), na.rm = TRUE),
    same_direction_fraction =
      mean(same_logFC_direction, na.rm = TRUE),
    significant_in_both = sum(significant_in_both, na.rm = TRUE),
    significant_M1_only = sum(significant_M1_only, na.rm = TRUE),
    significant_M3_only = sum(significant_M3_only, na.rm = TRUE),
    .groups = "drop"
  )

print(comparison_stability)
write_csv(
  comparison_stability,
  file.path(out_dir, "M1_vs_M3_stability_summary.csv")
)


### --- lets make some volcano plotes --- ###

library(tidyverse)
library(ggplot2)
install.packages("patchwork")
library(patchwork)

# Load results from all models and contrasts
de_long <- readRDS(
  "results/DE_model_comparison/all_gene_results_long.rds"
)

# Inspect the column names first
names(de_long)


library(tidyverse)
library(ggplot2)
library(patchwork)

de_long <- readRDS(
  "results/DE_model_comparison/all_gene_results_long.rds"
)

# Classify genes by significance and direction
plot_data <- de_long %>%
  mutate(
    regulation = case_when(
      significant_FDR_05 & logFC > 0 ~ "Upregulated",
      significant_FDR_05 & logFC < 0 ~ "Downregulated",
      TRUE ~ "Not significant"
    ),
    neg_log10_FDR = -log10(pmax(FDR, .Machine$double.xmin))
  )

regulation_colors <- c(
  "Upregulated" = "#D55E00",
  "Downregulated" = "#0072B2",
  "Not significant" = "grey75"
)

make_volcano <- function(data, contrast_name, model_name) {
  data %>%
    filter(
      comparison == contrast_name,
      model == model_name
    ) %>%
    ggplot(aes(
      x = logFC,
      y = neg_log10_FDR,
      color = regulation
    )) +
    geom_point(alpha = 0.65, size = 0.8) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed"
    ) +
    geom_vline(xintercept = 0, linetype = "dotted") +
    scale_color_manual(values = regulation_colors) +
    labs(
      title = model_name,
      x = "log2 fold change",
      y = expression(-log[10]("FDR")),
      color = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom")
}

models <- c(
  "M0_genotype",
  "M1_session",
  "M2_plate",
  "M3_session_plate",
  "M4_spatial",
  "M5_full"
)

contrasts <- c(
  "RIL_vs_B73",
  "NIL_vs_B73",
  "RIL_vs_NIL"
)

out_dir <- "results/DE_model_comparison/volcano_plots"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

for (contrast_name in contrasts) {

  plots <- lapply(models, function(model_name) {
    make_volcano(plot_data, contrast_name, model_name)
  })

  combined <- wrap_plots(plots, ncol = 3, guides = "collect") +
    plot_annotation(
      title = paste("Differential Expression:", contrast_name),
      subtitle = "Significance threshold: FDR < 0.05"
    )

  ggsave(
    filename = file.path(
      out_dir,
      paste0(contrast_name, "_all_models.png")
    ),
    plot = combined,
    width = 15,
    height = 10,
    dpi = 300
  )
}
