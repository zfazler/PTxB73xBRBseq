
# Recreate the position variables exactly as in 05_DE.R

meta$door <- match(toupper(meta$row), LETTERS[1:8])
meta$depth <- as.numeric(meta$column)

ns_depth <- splines::ns(meta$depth, df = 3)
meta$depth_s1 <- ns_depth[, 1]
meta$depth_s2 <- ns_depth[, 2]
meta$depth_s3 <- ns_depth[, 3]

# Model B: genotype + plate + session
X_B <- model.matrix(
  ~ genotype_class + plate + session,
  data = meta
)

# Model C: add the original position terms
X_C <- model.matrix(
  ~ genotype_class + plate + session +
    door + depth_s1 + depth_s2 + depth_s3,
  data = meta
)

check_design <- function(X, label) {
  cat("\n", label, "\n")
  cat("Columns:", ncol(X), "\n")
  cat("Rank:", qr(X)$rank, "\n")
  cat("Full rank:", qr(X)$rank == ncol(X), "\n")
  cat("Residual df:", nrow(X) - qr(X)$rank, "\n")
  cat("Condition number:", kappa(X), "\n")
  if (qr(X)$rank < ncol(X)) {
    print(limma::nonEstimable(X))
  }
}

check_design(X_B, "Model B")
check_design(X_C, "Model C")
