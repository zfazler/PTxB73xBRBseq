#!/usr/bin/env Rscript
# ==============================================================================
# 05b_B73_replicate_scatter.R
#
# B73 replicate vs replicate expression scatter for each model (M0-M5).
# Replicates = two B73 plants with the same check label (e.g. B73_01), which
# sit in different chamber sessions. Expression = TMM log2-CPM after removing
# that model's nuisance terms (class protected), same as the B73 r analysis.
#
#   B73_replicate_scatter_by_model.png  - one representative pair, 6 models
#   B73_replicate_scatter_all_pairs.png - every replicate pair x every model
#
# Points: all 15,024 filtered genes. Orange = 2,000 most-variable genes
# (the gene set behind the B73 r summary). Solid line = least-squares fit,
# dashed = y = x.
# Run after 05a_DE_model_selection.R:  Rscript scripts/05b_B73_replicate_scatter.R
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
source(file.path(Sys.getenv("PROJ", "."), "scripts", "05_DE_setup.R"))
OUT <- file.path(OUT_ROOT, "B73_correlations")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

MODELS  <- model_terms(spatial_choice())
protect <- model.matrix(~ 0 + class, data = meta)
top2k   <- names(sort(apply(logcpm, 1, var), decreasing = TRUE))[1:2000]

adj <- lapply(MODELS, function(t) {
  nuis <- nuisance_matrix(t)
  if (is.null(nuis)) logcpm else removeBatchEffect(logcpm, covariates = nuis, design = protect)
})

# Replicate pairs: first two plants of each B73 label that has >= 2
b <- meta[meta$class == "b73", ]
b <- b[order(b$genotype, b$chamber_run), ]
pairs <- do.call(rbind, lapply(split(b, b$genotype), function(d)
  if (nrow(d) >= 2) data.frame(label = d$genotype[1], s1 = d$sample_id[1], s2 = d$sample_id[2],
                               sess1 = d$chamber_run[1], sess2 = d$chamber_run[2])))
rownames(pairs) <- NULL

stats <- do.call(rbind, lapply(names(adj), function(m) do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
  x <- adj[[m]][, pairs$s1[i]]; y <- adj[[m]][, pairs$s2[i]]
  data.frame(model = m, pair = i, r_all = cor(x, y), r_top2k = cor(x[top2k], y[top2k]))
}))))
write.csv(merge(pairs, stats, by.x = 0, by.y = "pair") |> rename(pair = Row.names),
          file.path(OUT, "B73_replicate_pair_r.csv"), row.names = FALSE)

# Representative pair = median raw (M0) top-2k r
raw <- stats[stats$model == "M0_genotype", ]
rep_i <- raw$pair[order(raw$r_top2k)][ceiling(nrow(raw) / 2)]

mk_df <- function(i, models = names(adj)) bind_rows(lapply(models, function(m) data.frame(
  model = m, pair = i,
  pair_lab = sprintf("%s: %s (%s) vs %s (%s)", pairs$label[i], pairs$s1[i], pairs$sess1[i], pairs$s2[i], pairs$sess2[i]),
  x = adj[[m]][, pairs$s1[i]], y = adj[[m]][, pairs$s2[i]],
  top = rownames(logcpm) %in% top2k)))

ann <- function(df) df |> group_by(model, pair, pair_lab) |>
  summarise(lab = sprintf("r = %.3f (all)\nr = %.3f (top 2k)", cor(x, y), cor(x[top], y[top])),
            .groups = "drop")

theme_sc <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92"),
        strip.background = element_rect(fill = "grey95", colour = NA))
plot_sc <- function(df, facet) {
  df$model <- factor(df$model, levels = names(adj))
  a <- ann(df); a$model <- factor(a$model, levels = names(adj))
  ggplot(df, aes(x, y)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_point(data = df[!df$top, ], colour = "grey35", alpha = 0.3, size = 0.6, stroke = 0) +
    geom_point(data = df[df$top, ], colour = "#c2611f", alpha = 0.35, size = 0.6, stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.6) +
    geom_text(data = a, aes(x = -Inf, y = Inf, label = lab), hjust = -0.08, vjust = 1.2, size = 3, lineheight = 0.9) +
    coord_equal() + facet + theme_sc +
    labs(x = "B73 replicate 1 expression (log2 CPM, adjusted)",
         y = "B73 replicate 2 expression (log2 CPM, adjusted)")
}

d1 <- mk_df(rep_i)
p1 <- plot_sc(d1, facet_wrap(~ model, nrow = 2)) +
  labs(title = "B73 replicate vs replicate, by model",
       subtitle = paste0(unique(d1$pair_lab), "  |  orange = 2,000 most-variable genes; ",
                         "solid = least-squares fit, dashed = y = x"))
ggsave(file.path(OUT, "B73_replicate_scatter_by_model.png"), p1, width = 12, height = 8.6, dpi = 300)

d2 <- bind_rows(lapply(seq_len(nrow(pairs)), mk_df))
d2$pair_lab <- sub(":.*", "", d2$pair_lab)
p2 <- plot_sc(d2, facet_grid(pair_lab ~ model)) + theme(strip.text.y = element_text(angle = 0)) +
  labs(title = "Every B73 replicate pair x model")
ggsave(file.path(OUT, "B73_replicate_scatter_all_pairs.png"), p2, width = 15, height = 2.5 * nrow(pairs) + 1,
       dpi = 200, limitsize = FALSE)

cat("Replicate pairs:\n"); print(pairs)
cat("\nMedian r across pairs, by model:\n")
print(stats |> group_by(model) |> summarise(r_all = median(r_all), r_top2k = median(r_top2k)) |>
        mutate(model = factor(model, levels = names(adj))) |> arrange(model), digits = 3)

# ---- Simple version for talks: all 10 replicate pairs pooled, one panel per model ----
nice <- c(M0_genotype = "No adjustment", M1_session = "Session", M2_plate = "Plate",
          M3_session_plate = "Session + plate", M4_spatial = "Session + position",
          M5_full = "Session + plate + position")
d3 <- d2; d3$model <- factor(nice[as.character(d3$model)], levels = nice)
r3 <- stats |> group_by(model) |> summarise(r = median(r_all)) |>
  mutate(model = factor(nice[model], levels = nice), lab = sprintf("r = %.2f", r))
p3 <- ggplot(d3, aes(x, y)) +
  geom_point(colour = "grey30", alpha = 0.06, size = 0.4, stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#c2611f", linewidth = 0.9) +
  geom_text(data = r3, aes(x = -Inf, y = Inf, label = lab), hjust = -0.15, vjust = 1.5, size = 4.2) +
  facet_wrap(~ model, nrow = 2) + coord_equal() +
  theme_bw(base_size = 13) +
  theme(panel.grid = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold")) +
  labs(title = "B73 replicates agree under every model",
       x = "B73 plant 1 (log2 CPM)", y = "B73 replicate plant 2 (log2 CPM)")
ggsave(file.path(OUT, "B73_replicates_simple.png"), p3, width = 10, height = 7.2, dpi = 300)
