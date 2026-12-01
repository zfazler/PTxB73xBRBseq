
# ============================================================
# 06_B73_correlation_models.R
#
# Purpose:
# Compare B73-to-B73 expression correlations after covariate
# adjustment, preserving the original analysis:
#   - QC-passed samples
#   - TMM-normalized logCPM
#   - Same 2,000 most-variable genes
#   - Pearson correlation across B73 checks
#   - 245 between-plate and 80 within-plate pairs expected
#
# Models:
#   Raw: no adjustment
#   M1: session adjustment
#   M3: session + plate adjustment
#   Spatial: original spatial-only adjustment
#   M5: session + plate + spatial adjustment
# ============================================================

library(tidyverse)
library(edgeR)
library(limma)
library(splines)
library(patchwork)

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

counts_file <- "data/processed/counts_umi.rds"
metadata_file <- "data/metadata.csv"
qc_file <- "data/processed/sample_qc.csv"

out_dir <- "results/DE_model_comparison/B73_correlations"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load data
# ------------------------------------------------------------

counts <- as.matrix(readRDS(counts_file))

meta <- readr::read_csv(
  metadata_file,
  show_col_types = FALSE
) %>%
  select(-any_of(c("...1")))

# Remove duplicated column names if present
meta <- meta[, !duplicated(names(meta)), drop = FALSE]

stopifnot("sample_id" %in% names(meta))
stopifnot(!is.null(colnames(counts)))

# Remove the known empty well, if present
meta <- meta %>%
  filter(sample_id != "PN4_SID331")

# ------------------------------------------------------------
# 3. Apply original sample QC exclusions
# ------------------------------------------------------------

if (file.exists(qc_file)) {

  qc <- readr::read_csv(qc_file, show_col_types = FALSE)
  qc <- qc[, !duplicated(names(qc)), drop = FALSE]

  if (all(c("sample_id", "frac_of_pool_median") %in% names(qc))) {

    good_samples <- qc %>%
      filter(
        !is.na(frac_of_pool_median),
        frac_of_pool_median >= 0.10
      ) %>%
      pull(sample_id)

    meta <- meta %>%
      filter(sample_id %in% good_samples)

  } else {
    stop(
      "QC file does not contain sample_id and frac_of_pool_median. ",
      "Inspect names(qc) and apply the original QC exclusions."
    )
  }

} else {
  stop(
    "Could not find sample_qc.csv at: ", qc_file,
    ". Use the QC file from your original DE workflow."
  )
}

# Keep only samples represented in both files
meta <- meta %>%
  filter(sample_id %in% colnames(counts))

counts <- counts[, meta$sample_id, drop = FALSE]

stopifnot(identical(colnames(counts), meta$sample_id))

# ------------------------------------------------------------
# 4. Prepare covariates
# ------------------------------------------------------------

required <- c(
  "genotype_class", "plate", "run",
  "experimental_group", "row", "column"
)

missing <- setdiff(required, names(meta))
if (length(missing) > 0) {
  stop("Missing metadata columns: ", paste(missing, collapse = ", "))
}

meta <- meta %>%
  mutate(
    genotype_class_trimmed = tolower(trimws(genotype_class)),
    plate = factor(plate),
    chamber_run = interaction(
      run, experimental_group,
      sep = "_", drop = TRUE
    ),
    row = factor(row),
    column_num = as.numeric(as.character(column))
  )

# Check sample totals and B73 count
print(table(meta$genotype_class_trimmed, useNA = "ifany"))

b73_meta <- meta %>%
  filter(genotype_class_trimmed == "b73")

if (nrow(b73_meta) != 26) {
  stop(
    "Expected 26 QC-passed B73 checks, but found ",
    nrow(b73_meta),
    ". Stop here and reconcile sample QC with the original analysis."
  )
}

b73_ids <- b73_meta$sample_id

# ------------------------------------------------------------
# 5. TMM normalization and logCPM
# ------------------------------------------------------------

dge <- DGEList(counts = counts)

keep <- filterByExpr(
  dge,
  group = meta$genotype_class_trimmed
)

dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")

logcpm <- cpm(
  dge,
  log = TRUE,
  prior.count = 2
)

# Select the same set of 2,000 most-variable genes for every model
gene_variance <- apply(logcpm, 1, var, na.rm = TRUE)
top_genes <- names(sort(gene_variance, decreasing = TRUE))[1:2000]

logcpm_top <- logcpm[top_genes, , drop = FALSE]

stopifnot(nrow(logcpm_top) == 2000)

# ------------------------------------------------------------
# 6. Construct spatial covariates
# ------------------------------------------------------------

# Original spatial analysis used row/door and a 3-df spline
# for chamber column/depth.
spatial_design <- model.matrix(
  ~ row + ns(column_num, df = 3),
  data = meta
)[, -1, drop = FALSE]

# Helper: remove nuisance covariates while preserving specified
# effects. This uses limma's removeBatchEffect implementation.
adjust_expression <- function(
    expression,
    nuisance_design,
    protected_design
) {
  removeBatchEffect(
    expression,
    covariates = nuisance_design,
    design = protected_design
  )
}

# Preserve genotype class in all adjusted versions
protected_genotype <- model.matrix(
  ~ genotype_class_trimmed,
  data = meta
)

# Session and plate nuisance matrices
session_design <- model.matrix(
  ~ chamber_run,
  data = meta
)[, -1, drop = FALSE]

plate_design <- model.matrix(
  ~ plate,
  data = meta
)[, -1, drop = FALSE]

# Combined nuisance matrices
session_plate_design <- cbind(
  session_design,
  plate_design
)

session_plate_spatial_design <- cbind(
  session_design,
  plate_design,
  spatial_design
)

# Original spatial-only adjustment:
# preserve genotype, plate, and session while removing spatial terms
protected_original_spatial <- model.matrix(
  ~ genotype_class_trimmed + plate + chamber_run,
  data = meta
)

# ------------------------------------------------------------
# 7. Generate adjusted expression for each model
# ------------------------------------------------------------

expression_by_model <- list(
  Raw = logcpm_top,

  M1_session = adjust_expression(
    logcpm_top,
    nuisance_design = session_design,
    protected_design = protected_genotype
  ),

  M3_session_plate = adjust_expression(
    logcpm_top,
    nuisance_design = session_plate_design,
    protected_design = protected_genotype
  ),

  Spatial_original = adjust_expression(
    logcpm_top,
    nuisance_design = spatial_design,
    protected_design = protected_original_spatial
  ),

  M5_full = adjust_expression(
    logcpm_top,
    nuisance_design = session_plate_spatial_design,
    protected_design = protected_genotype
  )
)

# ------------------------------------------------------------
# 8. Pairwise B73 correlations
# ------------------------------------------------------------

# Calculate plate group for every B73 sample pair
pair_idx <- which(
  upper.tri(matrix(0, nrow = length(b73_ids), ncol = length(b73_ids))),
  arr.ind = TRUE
)

pair_metadata <- tibble(
  sample_1 = b73_ids[pair_idx[, 1]],
  sample_2 = b73_ids[pair_idx[, 2]]
) %>%
  left_join(
    b73_meta %>%
      select(sample_id, plate) %>%
      rename(sample_1 = sample_id, plate_1 = plate),
    by = "sample_1"
  ) %>%
  left_join(
    b73_meta %>%
      select(sample_id, plate) %>%
      rename(sample_2 = sample_id, plate_2 = plate),
    by = "sample_2"
  ) %>%
  mutate(
    plate_pair = if_else(
      plate_1 == plate_2,
      "Within plate",
      "Between plates"
    )
  )

# Verify the pair counts before proceeding
pair_counts <- pair_metadata %>%
  count(plate_pair)

print(pair_counts)

expected_pairs <- c(
  "Between plates" = 245,
  "Within plate" = 80
)

observed_pairs <- setNames(
  pair_counts$n,
  pair_counts$plate_pair
)

if (
  !all(names(expected_pairs) %in% names(observed_pairs)) ||
  any(observed_pairs[names(expected_pairs)] != expected_pairs)
) {
  stop(
    "Pair counts differ from the original analysis. ",
    "Expected 245 between-plate and 80 within-plate pairs. ",
    "Do not interpret model correlations until sample/plate labels ",
    "match the original workflow."
  )
}

# Calculate correlations using the exact same genes and pairs
correlation_results <- list()

for (model_name in names(expression_by_model)) {

  expr <- expression_by_model[[model_name]][
    ,
    b73_ids,
    drop = FALSE
  ]

  correlation_matrix <- cor(
    expr,
    method = "pearson",
    use = "pairwise.complete.obs"
  )

  correlations <- tibble(
    sample_1 = colnames(correlation_matrix)[pair_idx[, 1]],
    sample_2 = colnames(correlation_matrix)[pair_idx[, 2]],
    correlation = correlation_matrix[pair_idx]
  )

  correlation_results[[model_name]] <- pair_metadata %>%
    left_join(correlations, by = c("sample_1", "sample_2")) %>%
    mutate(model = model_name)
}

correlation_results <- bind_rows(correlation_results)

# ------------------------------------------------------------
# 9. Summary table
# ------------------------------------------------------------

correlation_summary <- correlation_results %>%
  group_by(model, plate_pair) %>%
  summarise(
    n_pairs = n(),
    median_correlation = median(correlation, na.rm = TRUE),
    mean_correlation = mean(correlation, na.rm = TRUE),
    q25 = quantile(correlation, 0.25, na.rm = TRUE),
    q75 = quantile(correlation, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

print(correlation_summary)

write_csv(
  correlation_results,
  file.path(out_dir, "B73_pairwise_correlations_all_models.csv")
)

write_csv(
  correlation_summary,
  file.path(out_dir, "B73_correlation_summary_all_models.csv")
)

# ------------------------------------------------------------
# 10. Plot correlations by model
# ------------------------------------------------------------

p <- ggplot(
  correlation_results,
  aes(x = model, y = correlation, fill = plate_pair)
) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    outlier.shape = NA
  ) +
  labs(
    title = "B73 check-to-check expression correlations",
    subtitle = "Same 2,000 variable genes and 325 sample pairs in every model",
    x = NULL,
    y = "Pearson correlation",
    fill = "Pair type"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "bottom"
  )

ggsave(
  file.path(out_dir, "B73_correlations_all_models.png"),
  p,
  width = 11,
  height = 6,
  dpi = 300
)

message("Completed. Results saved in: ", out_dir)
