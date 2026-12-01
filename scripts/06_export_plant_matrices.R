#!/usr/bin/env Rscript
# Plant-level expression matrices for phenotype prediction (corrected sample labels).
# Rows = plants (QC-passed samples, both experimental groups), columns = genes passing
# filterByExpr across those samples. Writes:
#   plant_counts_raw_UMI.csv.gz        raw UMI counts (not normalized)
#   plant_log2CPM_M5_adjusted.csv.gz   TMM log2-CPM with session + plate + row + ns(column,3) removed
#   plant_metadata.csv                 plant ID, genotype, class, session, chamber position, plate, depth
# Run from project root: Rscript scripts/06_export_plant_matrices.R
suppressPackageStartupMessages({ library(data.table) })
source(file.path(Sys.getenv("PROJ", "."), "scripts", "05_DE_setup.R"))
OUT <- file.path(PROJ, "results", "ML_export"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

keep <- !(meta_all$sample_id %in% excl$sample_id)
m  <- droplevels(meta_all[keep, ])
x  <- counts_all[, keep]
y  <- DGEList(x)
kg <- filterByExpr(y, design = model.matrix(~ 0 + class, data = m), min.count = 10)
y  <- calcNormFactors(y[kg, , keep.lib.sizes = FALSE], method = "TMM")
lc <- cpm(y, log = TRUE, prior.count = 2)
nuis <- model.matrix(~ chamber_run + plate + row + ns(column_num, df = 3), data = m)[, -1]
adj  <- removeBatchEffect(lc, covariates = nuis, design = model.matrix(~ 0 + class, data = m))

m$plant_id <- sprintf("%s-%s %s%s", m$run, m$experimental_group, m$row, m$column)   # e.g. "1-1 A10"
stopifnot(!anyDuplicated(m$plant_id))
md <- data.table(plant_id = m$plant_id, sample_id = m$sample_id, genotype = m$genotype,
                 class = as.character(m$class), run = m$run, experimental_group = m$experimental_group,
                 session = as.character(m$chamber_run), chamber_row = m$row, chamber_column = m$column_num,
                 plate = as.character(m$plate), plate_well = m$plate_pos,
                 total_UMIs_all_genes = as.integer(colSums(x)),
                 total_UMIs_kept_genes = as.integer(colSums(x[kg, ])),
                 tmm_norm_factor = round(y$samples$norm.factors, 4))
fwrite(md, file.path(OUT, "plant_metadata.csv"))

raw <- data.table(plant_id = m$plant_id, t(as.matrix(x[kg, ])))
fwrite(raw, file.path(OUT, "plant_counts_raw_UMI.csv.gz"))
adjt <- data.table(plant_id = m$plant_id, round(t(adj), 4))
fwrite(adjt, file.path(OUT, "plant_log2CPM_M5_adjusted.csv.gz"))
cat(sprintf("%d plants x %d genes | classes: %s\n", nrow(raw), ncol(raw) - 1,
            paste(names(table(md$class)), table(md$class), sep = "=", collapse = " ")))
