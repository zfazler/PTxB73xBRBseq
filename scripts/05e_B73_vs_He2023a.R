#!/usr/bin/env Rscript
# ==============================================================================
# 05e_B73_vs_He2023a.R
#
# Do the B73 checks look cold-treated / cold-recovered? Compare their leaf
# expression with He2023a (B73 leaf; 25 C control, 2 C for 72/120 h, and 24 h
# recovery at 25 C after cold), pulled per gene from MaizExpressC.
#
# Our B73: 26 QC-passed checks, unadjusted TMM CPM (4 C x 48 h after 16/12 C
# pre-acclimation, sampled ~3 h after return to 25/20 C).
#
# Logic (no warm control in our experiment, so no fold change of our own):
#   1. Across genes, our B73 level is dominated by each gene's baseline level.
#      Regress our log2 CPM on He2023a CONTROL log2 TPM; the residual is how
#      much higher/lower a gene is in our B73 than its warm baseline predicts.
#   2. If our plants carry a cold/recovery signature, genes He2023a finds UP in
#      cold/recovery should have positive residuals, DOWN genes negative ones.
#      Tested with Spearman (residual vs He log2FC) and Wilcoxon (up vs down).
#   3. Same for RIL and NIL class means (they went through the same treatment).
#
# Input: results/DE_v2/candidates/He2023a_B73_TPM.csv (gene_id + condition cols)
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
source(file.path(Sys.getenv("PROJ", "."), "scripts", "05_DE_setup.R"))
OUT <- file.path(OUT_ROOT, "candidates")

he <- read.csv(file.path(OUT, "He2023a_B73_TPM.csv"), check.names = FALSE)
l2 <- function(x) log2(x + 1)
he <- he |> filter(!is.na(B73_CK), !is.na(B73_T_HF24h)) |>
  mutate(ctrl      = (l2(B73_CK) + l2(B73_CK_72h) + l2(B73_CK_120h)) / 3,
         lfc_cold  = (l2(B73_T_72h) + l2(B73_T_120h)) / 2 - (l2(B73_CK_72h) + l2(B73_CK_120h)) / 2,
         lfc_rec   = l2(B73_T_HF24h) - l2(B73_CK))

# Our class means, log2(CPM + 1), unadjusted TMM on the analysis samples
yy  <- calcNormFactors(DGEList(counts), method = "TMM")
cp  <- cpm(yy)
cls <- as.character(meta$class)
ours <- data.frame(gene_id = rownames(cp),
                   B73 = rowMeans(l2(cp[, cls == "b73"])),
                   NIL = rowMeans(l2(cp[, cls == "nil"])),
                   RIL = rowMeans(l2(cp[, cls == "ril"])))
d <- inner_join(he, ours, by = "gene_id") |> filter(!is.na(ctrl), !is.na(lfc_cold), !is.na(lfc_rec), ctrl > 0 | B73 > 0)
cat("Genes with He2023a + our data:", nrow(d), "\n")

classify <- function(x) cut(x, c(-Inf, -1, 1, Inf), labels = c("down (<-1)", "stable", "up (>1)"))
d$cold_class <- classify(d$lfc_cold); d$rec_class <- classify(d$lfc_rec)
print(table(cold = d$cold_class)); print(table(recovery = d$rec_class))

test_one <- function(grp) {
  fit <- lm(as.formula(paste(grp, "~ ctrl")), data = d)
  d$res <- resid(fit)
  one <- function(lfc, cl) {
    s <- cor.test(d$res, d[[lfc]], method = "spearman", exact = FALSE)
    up <- d$res[d[[cl]] == "up (>1)"]; dn <- d$res[d[[cl]] == "down (<-1)"]; st <- d$res[d[[cl]] == "stable"]
    w <- if (length(up) > 2 && length(dn) > 2) wilcox.test(up, dn)$p.value else NA
    data.frame(group = grp, He_contrast = sub("lfc_", "", lfc), rho = unname(s$estimate), rho_p = s$p.value,
               n_up = length(up), n_down = length(dn),
               median_resid_up = median(up), median_resid_stable = median(st), median_resid_down = median(dn),
               wilcox_up_vs_down_p = w)
  }
  list(stats = rbind(one("lfc_cold", "cold_class"), one("lfc_rec", "rec_class")),
       r2_baseline = summary(fit)$r.squared, res = d$res)
}
tests <- lapply(c("B73", "NIL", "RIL"), test_one); names(tests) <- c("B73", "NIL", "RIL")
stats <- bind_rows(lapply(tests, `[[`, "stats"))
cat("\nR^2 of our level on He2023a control level:",
    paste(names(tests), sprintf("%.2f", sapply(tests, `[[`, "r2_baseline")), collapse = ", "), "\n\n")
print(stats |> mutate(across(where(is.numeric), ~ signif(.x, 3))), row.names = FALSE)
write.csv(stats, file.path(OUT, "B73_vs_He2023a_tests.csv"), row.names = FALSE)

# Which He2023a condition does our B73 profile track best? (Spearman across genes)
conds <- c("B73_CK", "B73_CK_72h", "B73_CK_120h", "B73_T_72h", "B73_T_120h", "B73_T_HF24h")
rc <- sapply(conds, function(k) cor(d$B73, l2(d[[k]]), method = "spearman"))
cat("\nSpearman r, our B73 vs each He2023a B73 condition:\n"); print(round(rc, 3))
set.seed(1)
boot <- replicate(1000, { i <- sample(nrow(d), replace = TRUE)
  cor(d$B73[i], l2(d$B73_T_HF24h[i]), method = "spearman") - cor(d$B73[i], l2(d$B73_CK[i]), method = "spearman") })
cat(sprintf("Recovery minus control r: %.3f (95%% bootstrap CI %.3f to %.3f)\n",
            rc["B73_T_HF24h"] - rc["B73_CK"], quantile(boot, 0.025), quantile(boot, 0.975)))
write.csv(data.frame(condition = conds, spearman_r = rc), file.path(OUT, "B73_vs_He2023a_condition_r.csv"), row.names = FALSE)

d$res_B73 <- tests$B73$res
write.csv(d, file.path(OUT, "B73_vs_He2023a_genes.csv"), row.names = FALSE)

# Figure: residual (our B73 vs warm baseline) by He2023a response class
long <- bind_rows(
  d |> transmute(res_B73, cls = cold_class, panel = "He2023a cold (2 C, 72-120 h)"),
  d |> transmute(res_B73, cls = rec_class, panel = "He2023a recovery (24 h at 25 C)"))
nlab <- long |> count(panel, cls)
p1 <- ggplot(long, aes(cls, res_B73, fill = cls)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_boxplot(outlier.size = 0.5, width = 0.6) +
  geom_text(data = nlab, aes(cls, -Inf, label = paste0("n=", n)), vjust = -0.5, size = 3, inherit.aes = FALSE) +
  scale_fill_manual(values = c("down (<-1)" = "#4F7A8C", stable = "grey85", "up (>1)" = "#c2611f"), guide = "none") +
  facet_wrap(~ panel) + theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank()) +
  labs(x = "Gene's response in He2023a B73 leaf (log2FC)",
       y = "Our B73 level vs warm-baseline prediction\n(residual, log2)",
       title = "Do genes that respond to cold in He2023a sit higher/lower in our B73 checks?")
p2 <- ggplot(d, aes(lfc_rec, res_B73)) + geom_point(size = 0.8, alpha = 0.4, colour = "grey30") +
  geom_smooth(method = "loess", formula = y ~ x, se = TRUE, colour = "#c2611f") +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") + theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank()) +
  labs(x = "He2023a B73 log2FC, recovery vs control", y = "Our B73 residual (log2)")
ggsave(file.path(OUT, "B73_vs_He2023a.png"), p1 + p2 + plot_layout(widths = c(2, 1.1)), width = 13, height = 5, dpi = 300)
cat("Done:", OUT, "\n")
