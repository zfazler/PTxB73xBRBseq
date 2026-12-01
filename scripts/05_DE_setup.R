# ==============================================================================
# 05_DE_setup.R  -- shared inputs for 05a_DE_model_selection.R and
#                   05b_B73_concordance.R (source() this; do not run alone)
#
# One place for: data loading, sample exclusions, session subset, gene filter,
# TMM normalization, covariate coding, and the model formulas M0-M5. Both
# analysis scripts use exactly these samples, genes and model definitions.
# Run from the project root (PTxB73xBRBseq/).
# ==============================================================================

suppressPackageStartupMessages({
  library(Matrix); library(edgeR); library(limma); library(splines)
})

PROJ <- Sys.getenv("PROJ", ".")
pp <- function(...) file.path(PROJ, ...)

OUT_ROOT <- pp("results", "DE_v2")
dir.create(file.path(OUT_ROOT, "qc"), recursive = TRUE, showWarnings = FALSE)

# Experimental group 2 contains RILs only, so class contrasts use the three
# group-1 chamber sessions. B73 and NIL checks are all in group 1.
SESSIONS <- c("1_1", "2_1", "3_1")
LOW_UMI_FRAC <- 0.10            # same rule as the original sample_qc flag

# ---- 1. Load -----------------------------------------------------------------
counts_all <- as.matrix(readRDS(pp("data", "processed", "counts_umi.rds")))
meta_all   <- read.csv(pp("data", "metadata.csv"), stringsAsFactors = FALSE,
                       check.names = FALSE)
meta_all   <- meta_all[, !duplicated(names(meta_all)) & names(meta_all) != "",
                       drop = FALSE]
qc         <- read.csv(pp("data", "processed", "sample_qc.csv"),
                       stringsAsFactors = FALSE)

stopifnot(!anyDuplicated(colnames(counts_all)), !anyDuplicated(meta_all$sample_id))
miss <- setdiff(colnames(counts_all), meta_all$sample_id)
if (length(miss)) stop("Count columns missing from metadata: ", paste(miss, collapse = ", "))

meta_all <- meta_all[match(colnames(counts_all), meta_all$sample_id), ]
stopifnot(identical(meta_all$sample_id, colnames(counts_all)))

# ---- 2. Covariates -----------------------------------------------------------
meta_all$class <- factor(tolower(trimws(meta_all$genotype_class)),
                         levels = c("b73", "nil", "ril"))
meta_all$genotype    <- trimws(meta_all$genotype)
meta_all$plate       <- factor(meta_all$plate)
meta_all$chamber_run <- factor(paste(meta_all$run, meta_all$experimental_group, sep = "_"))
meta_all$row         <- factor(meta_all$row)                        # chamber door row A-H
meta_all$column_num  <- as.numeric(as.character(meta_all$column))  # chamber depth 1-17
meta_all$column_f    <- factor(meta_all$column_num)

# Blocking unit for duplicateCorrelation: the RIL/NIL line. B73 checks are a
# single FIXED genotype (the reference), not a random draw of lines, so each
# B73 plant is its own block; their spread is technical + environmental only,
# which the class-specific variance weights handle.
meta_all$line_block <- ifelse(meta_all$class == "b73", meta_all$sample_id, meta_all$genotype)

# ---- 3. Exclusions (one list, written once) ---------------------------------
qc$low_umi <- !is.na(qc$frac_of_pool_median) & qc$frac_of_pool_median < LOW_UMI_FRAC
low_ids    <- qc$sample_id[qc$low_umi]
empty_ids  <- meta_all$sample_id[is.na(meta_all$class)]
excl <- data.frame(
  sample_id = c(low_ids, empty_ids),
  reason    = c(rep(sprintf("frac_of_pool_median < %.2f", LOW_UMI_FRAC), length(low_ids)),
                rep("empty well / no genotype", length(empty_ids)))
)
excl <- excl[excl$sample_id %in% colnames(counts_all), ]
excl$genotype <- meta_all$genotype[match(excl$sample_id, meta_all$sample_id)]
excl$class    <- as.character(meta_all$class[match(excl$sample_id, meta_all$sample_id)])
write.csv(excl, file.path(OUT_ROOT, "qc", "sample_exclusions.csv"), row.names = FALSE)

keep_s <- !(meta_all$sample_id %in% excl$sample_id) & meta_all$chamber_run %in% SESSIONS
meta   <- droplevels(meta_all[keep_s, ])
counts <- counts_all[, keep_s, drop = FALSE]
stopifnot(identical(meta$sample_id, colnames(counts)))

# ---- 4. Gene filter + TMM (shared by every model and both scripts) ----------
design_class <- model.matrix(~ 0 + class, data = meta)
dge  <- DGEList(counts = counts)
keep_g <- filterByExpr(dge, design = design_class, min.count = 10)
dge  <- calcNormFactors(dge[keep_g, , keep.lib.sizes = FALSE], method = "TMM")
logcpm <- cpm(dge, log = TRUE, prior.count = 2)

# ---- 5. Model definitions ----------------------------------------------------
# SPATIAL is chosen in 05a_DE_model_selection.R (section 3) and saved; the B73
# script reads the saved choice. Override with env SPATIAL=spline|factor|none.
SPATIAL_FILE <- file.path(OUT_ROOT, "spatial_choice.txt")
spatial_choice <- function() {
  s <- Sys.getenv("SPATIAL", "")
  if (s == "" && file.exists(SPATIAL_FILE)) s <- trimws(readLines(SPATIAL_FILE, n = 1))
  if (s == "") s <- "spline"
  match.arg(s, c("spline", "factor", "none"))
}
spatial_terms <- function(s = spatial_choice())
  switch(s, spline = "row + ns(column_num, df = 3)", factor = "row + column_f", none = NULL)

model_terms <- function(s = spatial_choice()) {
  sp <- spatial_terms(s)
  list(M0_genotype      = character(0),
       M1_session       = "chamber_run",
       M2_plate         = "plate",
       M3_session_plate = c("chamber_run", "plate"),
       M4_spatial       = c("chamber_run", sp),
       M5_full          = c("chamber_run", "plate", sp))
}
# Full design (class means + nuisance) and nuisance-only matrix for one model
full_design <- function(terms, d = meta) {
  f <- as.formula(paste("~ 0 + class", if (length(terms)) paste("+", paste(terms, collapse = " + "))))
  mm <- model.matrix(f, data = d); colnames(mm) <- make.names(colnames(mm)); mm
}
nuisance_matrix <- function(terms, d = meta) {
  if (!length(terms)) return(NULL)
  mm <- model.matrix(as.formula(paste("~", paste(terms, collapse = " + "))), data = d)
  mm[, -1, drop = FALSE]
}

CONTRASTS <- c(RIL_vs_B73 = "classril - classb73",
               NIL_vs_B73 = "classnil - classb73",
               RIL_vs_NIL = "classril - classnil")

cat(sprintf("Setup: %d samples (%s) x %d genes after filterByExpr; excluded %d (%d low-UMI, %d empty)\n",
            ncol(dge), paste(names(table(meta$class)), table(meta$class), sep = "=", collapse = " "),
            nrow(dge), nrow(excl), length(low_ids), length(empty_ids)))
