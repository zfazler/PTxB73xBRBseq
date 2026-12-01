#!/usr/bin/env Rscript
# Which SIRV/ERCC spike-ins were detected in the B73 checks, and does ERCC detection
# follow input concentration? Run from PTxB73xBRBseq/ after 07b_spike_summary.R:
#   Rscript scripts/07c_spike_detection.R
# Needs: output/spike/spike_counts_per_barcode_gene.tsv, output/spike/spike_per_well.tsv,
#        data/external/SIRV_ERCC_multi-fasta_20250402.fasta, data/external/ERCC_Mix1_conc.tsv
# ERCC_Mix1_conc.tsv = ERCC ExFold Mix 1 concentrations (attomol/uL) from the Bioconductor
# erccdashboard package (ERCCMix1and2); assumes SIRV Set 3 carries ERCC Mix 1.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
out <- "output/spike"
g  <- fread(file.path(out, "spike_counts_per_barcode_gene.tsv"))     # barcode, feature, reads, plate
w  <- fread(file.path(out, "spike_per_well.tsv"))[grepl("^B73", corr_geno), .(plate, barcode, corr_sample)]
fa <- readLines("data/external/SIRV_ERCC_multi-fasta_20250402.fasta")
conc <- fread("data/external/ERCC_Mix1_conc.tsv")
nW <- uniqueN(w$barcode)

all_spikes <- sub("^>(\\S+).*", "\\1", grep("^>", fa, value = TRUE))
b   <- merge(g, w, by = c("plate", "barcode"))
per <- b[reads > 0, .(wells_detected = uniqueN(barcode), total_reads = sum(reads)), by = feature]
per <- merge(data.table(feature = all_spikes), per, all.x = TRUE)
per[is.na(total_reads), `:=`(wells_detected = 0L, total_reads = 0)]
per[, type := fifelse(startsWith(feature, "ERCC"), "ERCC", "SIRV")]
per <- merge(per, conc, by = "feature", all.x = TRUE)
setorder(per, type, -total_reads)
fwrite(per, file.path(out, "spike_detection_per_feature.tsv"), sep = "\t")

cat(nW, "B73 wells\n\nDetection by type:\n")
print(per[, .(n = .N, in_any_well = sum(wells_detected > 0), in_half_of_wells = sum(wells_detected >= nW / 2),
              in_all_wells = sum(wells_detected == nW)), by = type])
cat("\nSIRVs:\n"); print(per[type == "SIRV", .(feature, wells_detected, total_reads)])

e <- per[type == "ERCC"]
e[, bin := cut(log10(mix1_attomol_per_ul), c(-2, -1, 0, 1, 2, 3, 4, 5), right = FALSE)]
cat("\nERCC detection by Mix 1 concentration (attomol/uL, log10 bins):\n")
print(e[, .(n = .N, detected_any = sum(wells_detected > 0), median_wells = as.numeric(median(wells_detected)),
            reads = sum(total_reads)), by = bin][order(bin)])
fit <- glm(cbind(wells_detected, nW - wells_detected) ~ log10(mix1_attomol_per_ul), family = binomial, data = e)
c50 <- 10^(-coef(fit)[1] / coef(fit)[2])
cat(sprintf("\nConcentration at which an ERCC is detected in 50%% of B73 wells: %.3g attomol/uL\n", c50))
dd <- e[total_reads > 0]
if (nrow(dd) > 3) cat(sprintf("Detected ERCCs: Spearman rho(reads, concentration) = %.2f (n = %d)\n",
                               cor(dd$total_reads, dd$mix1_attomol_per_ul, method = "spearman"), nrow(dd)))

p <- ggplot(e, aes(mix1_attomol_per_ul, wells_detected / nW)) +
  geom_point(size = 2, alpha = 0.7, colour = "#1F3B4D") +
  stat_function(fun = function(x) plogis(coef(fit)[1] + coef(fit)[2] * log10(x)), colour = "#c2611f", linewidth = 0.9) +
  geom_vline(xintercept = c50, linetype = 2, colour = "grey50") +
  scale_x_log10() + scale_y_continuous(labels = scales::percent) + theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank()) +
  labs(x = "ERCC Mix 1 concentration (attomol/uL, log scale)", y = sprintf("B73 wells with >=1 read (of %d)", nW),
       title = "ERCC detection follows input concentration", subtitle = "Line = logistic fit; dashed = 50% detection")
ggsave(file.path(out, "ercc_detection_vs_conc.png"), p, width = 6.5, height = 4.5, dpi = 300)
cat("\nWrote", file.path(out, "spike_detection_per_feature.tsv"), "and ercc_detection_vs_conc.png\n")
