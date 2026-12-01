#!/usr/bin/env Rscript
# One point per B73 replicate pair: r with no adjustment (x) vs r after each
# model's adjustment (y). Points above the dashed y = x line agree better after
# adjustment. Reads results/DE_v2/B73_correlations/B73_replicate_pair_r.csv
# (from 05b_B73_replicate_scatter.R).
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
OUT <- file.path(Sys.getenv("PROJ", "."), "results", "DE_v2", "B73_correlations")
s <- read.csv(file.path(OUT, "B73_replicate_pair_r.csv"))
nice <- c(M1_session = "Session", M2_plate = "Plate", M3_session_plate = "Session + plate",
          M4_spatial = "Session + position", M5_full = "Session + plate + position")
d <- s |> select(s1, s2, pair_type, model, r_all) |>
  pivot_wider(names_from = model, values_from = r_all) |>
  pivot_longer(all_of(names(nice)), names_to = "model", values_to = "r_adj") |>
  mutate(model = factor(nice[model], levels = nice))
lab <- d |> group_by(model) |> summarise(lab = sprintf("%d of %d pairs improve", sum(r_adj > M0_genotype), n()))
lims <- range(c(d$M0_genotype, d$r_adj))
p <- ggplot(d, aes(M0_genotype, r_adj, colour = pair_type)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 1.6, alpha = 0.75) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.08, vjust = 1.5, size = 3.4) +
  scale_colour_manual(values = c(`Within plate` = "#c2611f", `Between plates` = "grey45"), name = NULL) +
  coord_equal(xlim = lims, ylim = lims) + facet_wrap(~ model, nrow = 1) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.position = "bottom") +
  labs(title = "Each B73 replicate pair: agreement before vs after adjustment",
       subtitle = "One point per pair (325 pairs of 26 B73 plants); above the dashed line = better after adjustment",
       x = "r, no adjustment", y = "r, adjusted")
ggsave(file.path(OUT, "B73_pair_r_before_after.png"), p, width = 15, height = 4.4, dpi = 300)
print(lab)
