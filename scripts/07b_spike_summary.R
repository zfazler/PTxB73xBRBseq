#!/usr/bin/env Rscript
# Summarize spike_screen.sh output: which wells contain SIRV/ERCC reads, and do they line up
# with the B73 checks under the original (row-order) or corrected (column-order + plate 3
# rotated) sample labels? Run from PTxB73xBRBseq/ after all 4 spike jobs finish:
#   Rscript scripts/07b_spike_summary.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
proj   <- "/rsstu/users/r/rrellan/CERCA-Cold/PTxB73xBRBseq"
data   <- file.path(proj, "data")
out    <- file.path(Sys.getenv("OUT", file.path(proj, "output")), "spike")
bc     <- fread(file.path(data, "barcodes.txt"), col.names = c("listed_well", "barcode"))
md_new <- fread(file.path(data, "metadata.csv"))            # corrected
md_old <- fread(file.path(data, "metadata_original.csv"))   # what the first demux used
md_new[, genotype := trimws(genotype)]; md_old[, genotype := trimws(genotype)]

R <- LETTERS[1:8]
rowwise <- as.vector(t(outer(R, sprintf("%02d", 1:12), paste0)))
colwise <- as.vector(outer(R, sprintf("%02d", 1:12), paste0))
bc[, physical_well := colwise[match(listed_well, rowwise)]]

d <- rbindlist(lapply(1:4, function(p) {
  x <- fread(file.path(out, sprintf("pool_%d.tsv", p)), col.names = c("barcode", "feature", "reads"), header = FALSE)
  x[, plate := p]
}))
fwrite(d[feature != "total" & barcode != "unmatched"], file.path(out, "spike_counts_per_barcode_gene.tsv"), sep = "\t")

w <- d[barcode != "unmatched", .(total = sum(reads[feature == "total"]),
                                 ERCC  = sum(reads[startsWith(feature, "ERCC")]),
                                 SIRV  = sum(reads[startsWith(feature, "SIRV")])), by = .(plate, barcode)]
w[, spike := ERCC + SIRV][, spike_pct := 100 * spike / total]
w <- merge(w, bc, by = "barcode")
w[, `:=`(orig_sample = md_old$sample_id[match(paste(plate, listed_well), paste(md_old$plate, md_old$plate_pos))],
         orig_geno   = md_old$genotype[match(paste(plate, listed_well), paste(md_old$plate, md_old$plate_pos))],
         corr_sample = md_new$sample_id[match(paste(plate, physical_well), paste(md_new$plate, md_new$plate_pos))],
         corr_geno   = md_new$genotype[match(paste(plate, physical_well), paste(md_new$plate, md_new$plate_pos))])]
# "spiked" = far above the plate's typical well (cross-talk / index hopping gives a low floor everywhere)
w[, floor_pct := median(spike_pct), by = plate]
w[, spiked := spike_pct > 10 * floor_pct & spike >= 20]
setorder(w, plate, -spike_pct)
fwrite(w, file.path(out, "spike_per_well.tsv"), sep = "\t")

cat("Wells with spike-in reads well above their plate's floor:", w[spiked == TRUE, .N], "(27 B73 checks expected)\n\n")
agree <- w[, .(spiked_wells = sum(spiked),
               B73_original_labels  = sum(spiked & grepl("^B73", orig_geno)),
               B73_corrected_labels = sum(spiked & grepl("^B73", corr_geno)),
               B73_checks_on_plate  = sum(grepl("^B73", corr_geno))), by = plate]
cat("Do the spiked wells line up with the B73 checks?\n"); print(agree, row.names = FALSE)

b73 <- w[grepl("^B73", corr_geno)]
cat(sprintf("\nB73 checks (corrected labels): spike-ins are %.2f%% of reads (median; range %.2f-%.2f%%), %.0f%% ERCC / %.0f%% SIRV\n",
            median(b73$spike_pct), min(b73$spike_pct), max(b73$spike_pct),
            100 * sum(b73$ERCC) / sum(b73$spike), 100 * sum(b73$SIRV) / sum(b73$spike)))
cat(sprintf("Other wells: median %.4f%% spike-in reads (cross-talk floor)\n", median(w[!grepl("^B73", corr_geno), spike_pct])))
cat("\nSpiked wells NOT labeled B73 after correction (should be none):\n")
print(w[spiked & !grepl("^B73", corr_geno), .(plate, listed_well, physical_well, corr_sample, corr_geno, spike_pct = round(spike_pct, 3))])
cat("B73 checks WITHOUT spike-in reads (should be none):\n")
print(w[!spiked & grepl("^B73", corr_geno), .(plate, physical_well, corr_sample, corr_geno, spike_pct = round(spike_pct, 3))])

w[, label := fifelse(grepl("^B73", corr_geno), "B73 check", "other")]
p <- ggplot(w, aes(factor(plate), pmax(spike_pct, 1e-4), colour = label)) +
  geom_jitter(width = 0.2, height = 0, alpha = 0.8, size = 1.6) + scale_y_log10() +
  scale_colour_manual(values = c(`B73 check` = "#b5651d", other = "grey55")) +
  labs(x = "plate", y = "spike-in reads (% of well's reads, log)", colour = NULL,
       title = "SIRV/ERCC spike-ins by well (corrected sample labels)") + theme_bw()
ggsave(file.path(out, "spike_per_well.png"), p, width = 6, height = 4.5, dpi = 300)
cat("\nTables and plot in", out, "\n")
