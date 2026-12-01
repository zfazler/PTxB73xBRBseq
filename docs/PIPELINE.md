# Pipeline: running PTxB73xBRBseq end to end

Project root on Hazel: `/rsstu/users/r/rrellan/CERCA-Cold/PTxB73xBRBseq`.
Run everything from the project root unless noted. Activate the conda env before
submitting jobs:

```bash
module load conda
conda activate /usr/local/usrapps/maize/zglover/brbseq_environment/env
cd /rsstu/users/r/rrellan/CERCA-Cold/PTxB73xBRBseq
```

> **Fix before rerunning preprocessing:** the wrappers in `batch/` still come from the BZea
> template. All three use `#BSUB -q sara` and the conda env `/usr/local/usrapps/maize/hdpil/hdpil`,
> and they call `../scripts/…`, so they must be submitted from inside `batch/`.
> `q_04_merge_pools.sh` also `cd`s into the old `hannah/BZeaBRBseq` path and points
> `STARSOLO_ROOT` at `hannah/starsolo`; change both to this project before using it
> (or run `Rscript scripts/04_merge_pools.R` directly from the project root).

## 1. Inputs

| File | Tracked? | Notes |
|---|---|---|
| Raw pool FASTQs (`PT_B73_Cold_P{1..4}_..._L1_{1,2}.fq.gz`) | no | Novogene delivery |
| `data/barcodes.txt` | yes | Kit barcodes in **row** order (A01, A02, …) |
| `data/metadata.csv` | yes | Corrected metadata: `sample_id, …, genotype, …, plate_pos, plate, run, experimental_group, row, column` |
| `data/starsolo/barcode_whitelist.txt`, `pool_N_barcode_map.tsv` | yes | From step 2; **column-order** mapping |
| STAR index | no | `/rsstu/users/r/rrellan/sara/ref/STAR_index` (B73 v5) |

## 2. Barcode maps (once, or when metadata changes)

```bash
Rscript scripts/02_prepare_barcodes.R
```
Writes the whitelist and per-pool `sample_id ↔ barcode` maps to `data/starsolo/`.
Barcodes are assigned to wells in **column order** (plates were loaded by column).

## 3. Trimming (Trimmomatic)

```bash
cd batch && bsub -J "trim[1-4]" < q_02b_trim.sh && cd ..
```
`scripts/02b_trim_pools.sh` runs Trimmomatic PE (ILLUMINACLIP 2:30:10, LEADING:3,
TRAILING:3, SLIDINGWINDOW:4:15, MINLEN:28) and writes `trimmed/pool_N_R{1,2}.fastq.gz`
and `trimmed/pool_N_trim.log`. Note: the adapter file is `NexteraPE-PE.fa`; confirm this
matches the BRB-seq adapters before the next run.

FastQC before/after: `scripts/run_fastqc_raw.sh`, `scripts/run_fastqc_trimmed.sh` → `QC/`.

## 4. STARsolo (align + demultiplex + UMI count)

```bash
cd batch && bsub -J "STARsolo[1-4]" < q_03_STARsolo.sh && cd ..
```
Per pool → `starsolo/pool_N/`: `Aligned.sortedByCoord.out.bam`, `Log.final.out`,
`Solo.out/Gene/raw/{barcodes.tsv,features.tsv,umiDedup-1MM_Directional.mtx,umiDedup-NoDedup.mtx}`.
Key settings: `CB_UMI_Simple` (barcode R1 1–14, UMI R1 15–28), whitelist `1MM`, no cell
filtering, `--soloStrand Forward`, `--outFilterMultimapNmax 1`, UMI dedup `1MM_Directional`
(+ `NoDedup` for comparison). Delete `starsolo/pool_*/_STARtmp/` after the run.

## 5. Merge pools

```bash
Rscript scripts/04_merge_pools.R       # q_04_merge_pools.sh needs its paths fixed first
```
Writes to `data/processed/`: `counts_umi.rds` (canonical, UMI-collapsed),
`counts_raw.rds` (no dedup), `sample_qc.csv` (per-sample UMIs, `frac_of_pool_median`),
`starsolo_pool_qc.csv`, `sample_metadata.csv`. 39,756 genes × 383 samples.

## 6. Differential expression (local)

Copy `data/processed/counts_umi.rds` and `sample_qc.csv` locally, then:

```bash
Rscript scripts/05a_DE_model_selection.R      # ~15 min; writes results/DE_v2/
Rscript scripts/05b_B73_concordance.R         # needs spatial_choice.txt from 05a
Rscript scripts/05b_B73_replicate_scatter.R
Rscript scripts/05b_B73_pair_r_plot.R
Rscript scripts/05c_pca_adjusted.R
Rscript scripts/05d_candidate_genes.R
Rscript scripts/05d_B73_candidate_expression.R
Rscript scripts/05e_B73_vs_He2023a.R          # needs results/DE_v2/candidates/He2023a_B73_TPM.csv
Rscript scripts/06_export_plant_matrices.R    # writes results/ML_export/
```

All 05/06 scripts `source("scripts/05_DE_setup.R")`, which defines:

- **Exclusions:** samples with `frac_of_pool_median < 0.10` (8) and the empty well.
- **Samples for DE:** group-1 sessions `1_1, 2_1, 3_1` (342 samples).
- **Gene filter:** `filterByExpr(design = ~0 + class, min.count = 10)` → 15,024 genes; TMM.
- **Blocking unit:** RIL/NIL line; each B73 check is its own block.
- **Models M0–M5:** class only → + session → + plate → + session + plate →
  + session + position → + session + plate + position (position = row + ns(column, 3)).

Overrides (environment variables): `SPATIAL=spline|factor|none`, `FINAL_MODEL=M3_session_plate`,
`N_DUPCOR` (genes for the line correlation, default 3000), `N_PERM` (B73 null, default 100).

Main outputs in `results/DE_v2/`: `term_tests_M5.csv`, `BIC_model_preference.csv`,
`fit_diagnostics.csv`, `DE_counts_descriptive.csv`, `gene_results/<contrast>__<model>.csv`,
`all_gene_results_long.rds`, `plots/`, `B73_correlations/`, `pca_adjusted/`, `candidates/`.

## 7. Spike-ins (Hazel)

```bash
bsub < scripts/07a_spike_screen.sh                  # per-pool SIRV/ERCC counts (runs in ril_genotyping/, see #BSUB -cwd)
Rscript scripts/07b_spike_summary.R                 # spike_per_well.tsv / .png, label check
Rscript scripts/07c_spike_detection.R               # per-spike detection, ERCC dose-response
```
Needs `data/external/SIRV_ERCC_multi-fasta_20250402.fasta` and
`data/external/ERCC_Mix1_conc.tsv` (ERCC Mix 1 concentrations from Bioconductor
`erccdashboard`). Spike-ins were added to the B73 checks only.

## 8. Genotyping from the same reads

Separate project: `/rsstu/users/r/rrellan/CERCA-Cold/ril_genotyping/` (STAR two-pass +
WASP, allele counts at PT/B73 diagnostic SNPs, HMM). It demultiplexes into
`PTxB73xBRBseq/demux/` using `data/barcodes.tsv`, which `rerun_fixed_labels.sh` rebuilds
in column order from the corrected metadata.

## 9. eQTL (local or Hazel)

```bash
python scripts/08a_eqtl_build_inputs.py results/ML_export <genotype dir> <pheno_by_unit.tsv> results/eQTL_M5
python scripts/08b_eqtl_scan.py results/eQTL_M5 <dkHMM results/export/genes.tsv> results/eQTL_M5 --fdr 0.05
```
08a joins `plant_log2CPM_M5_adjusted.csv.gz` to the HMM PT-dosage calls on chamber position
(run + group + row + column), applies the two sample-sheet line fixes, drops low-UMI plants and
4 lines with poor SNP capture, and writes `plant_metadata_corrected.csv`, `eqtl_inputs.npz`,
`markers.tsv`, `genes_expr.tsv`. 08b fits y = session + PT dosage + u (LOCO kinship) per gene ×
marker and writes `cis_eqtl.tsv`, `trans_eqtl.tsv`, `hotspots.tsv`, `summary.txt` and figures.
Python ≥ 3.10 with numpy, pandas, scipy.

## Legacy pipeline

`scripts/legacy/` and `batch/legacy/` hold the earlier Buckler-lab pipeline
(BRBseqTools demultiplex, rRNA filtering, STAR, featureCounts, UMI dedup). It is not used
for any current result.
