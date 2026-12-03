# PTxB73xBRBseq

3′ BRB-seq of leaf tissue from B73 × Palomero Toluqueño (PT) lines backcrossed to B73
(RILs, NILs/DHs; ~25% PT) and B73 checks, grown in a cold-chamber experiment
(Rellán-Álvarez lab, NC State). Pipeline: barcodes → trimming → STARsolo (alignment,
demultiplexing, UMI counting) → merge → class-level differential expression with
limma-voom and chamber/batch adjustment.

- 4 plates (= 4 pools), 384 wells: 383 samples + 1 empty well (plate 4, D07)
- Kit: Alithea MERCURIUS BRB-seq (V5B barcodes); 500 ng RNA per sample
- SIRV Set 3 (Iso Mix E0 + ERCC) spike-ins in the B73 checks only
- Sequencing: Novogene, PE150. R1 = 14 nt barcode + 14 nt UMI; R2 = cDNA

Full step-by-step instructions (submit commands, inputs, outputs, reruns) are in
[`docs/PIPELINE.md`](docs/PIPELINE.md).

## Important: sample-label correction

The kit barcode list (`data/barcodes.txt`) is ordered by **row** (A01, A02, …) but the
plates were loaded by **column** (A01, B01, …), and **plate 3 was loaded rotated 180°**.

- `data/starsolo/pool_*_barcode_map.tsv` use the corrected column-order mapping
  (the old row-order maps are kept outside git in `archive/starsolo_old_rowmajor/`).
- `data/metadata.csv` is the corrected metadata (sample IDs stay with their wells; plant
  information was moved). `data/metadata_original.csv` is the original, kept for the record.
- Validated by genotype (B73 checks ~0% PT) and by spike-ins (enriched in 27/27 B73 wells
  under corrected labels vs 3/27 under the original labels).

Anything built from the row-order map or the original metadata (including the first
genotyping demux) must be regenerated.

## Repository layout

```
PTxB73xBRBseq/
├── data/
│   ├── barcodes.txt              # kit barcode list (row order, as supplied)
│   ├── barcodes.tsv              # pool / barcode / sample__genotype map for the genotyping demux
│   ├── metadata.csv              # corrected sample metadata (use this)
│   ├── metadata_original.csv     # original metadata (do not use)
│   ├── starsolo/                 # STARsolo whitelist + corrected per-pool barcode maps
│   ├── external/                 # reference material — gitignored except ERCC_Mix1_conc.tsv
│   └── processed/                # count matrices, sample QC — gitignored
├── scripts/                      # pipeline + analysis scripts (numbered, see below)
│   ├── superseded/               # earlier versions of the DE/QC scripts, kept for reference
│   ├── inherited_BZea/           # scripts inherited from the BZea template (not used here)
│   └── legacy/                   # pre-STARsolo pipeline (BRBseqTools + STAR + featureCounts)
├── batch/                        # LSF wrappers (+ legacy/, inherited_BZea/)
├── docs/PIPELINE.md              # how to run everything
├── results/                      # analysis outputs — gitignored except README files
└── output/                       # slides, figures — gitignored
```

Large files live on Hazel under `/rsstu/users/r/rrellan/CERCA-Cold/PTxB73xBRBseq/`
(`trimmed/`, `starsolo/` incl. BAMs, `demux/`, `output/spike/`) and are not in git.

## Scripts

| Step | Script | What it does | Runs on |
|---|---|---|---|
| 02 | `02_prepare_barcodes.R` | STARsolo whitelist + per-pool barcode maps from metadata + barcodes | local or Hazel |
| 02b | `02b_trim_pools.sh` | Trimmomatic PE on each pool (R1/R2 kept in sync) | Hazel (LSF) |
| 03 | `03_STARsolo_per_pool.sh` | STARsolo: align, demultiplex, UMI-collapse (`1MM_Directional`), count | Hazel (LSF) |
| 04 | `04_merge_pools.R` | Merge pools → `data/processed/counts_umi.rds`, `counts_raw.rds`, `sample_qc.csv`, `starsolo_pool_qc.csv` | Hazel or local |
| 05 | `05_DE_setup.R` | Shared setup, `source()`d by all 05 scripts: exclusions, gene filter, TMM, models M0–M5 | — |
| 05a | `05a_DE_model_selection.R` | QC plots, PCA, spatial form, term F-tests + BIC, voom fits M0–M5, contrasts, p-value histograms, volcanoes | local |
| 05b | `05b_B73_concordance.R` | B73 check-to-check r per model with permutation null | local |
| 05b | `05b_B73_replicate_scatter.R`, `05b_B73_pair_r_plot.R` | B73 replicate plots (all 325 pairs) | local |
| 05c | `05c_pca_adjusted.R` | PCA before/after removing M5 nuisance terms (375 samples) | local |
| 05d | `05d_candidate_genes.R`, `05d_B73_candidate_expression.R` | Candidate-gene expression by class/run; B73 levels and percentiles | local |
| 05e | `05e_B73_vs_He2023a.R` | B73 checks vs He et al. 2023 cold/recovery profiles | local |
| 06 | `06_export_plant_matrices.R` | Plant × gene matrices (raw UMI and M5-adjusted) for ML | local |
| 07a | `07a_spike_screen.sh` | Count SIRV/ERCC reads per barcode (25-mer screen) | Hazel (LSF) |
| 07b | `07b_spike_summary.R` | Spike reads per well; check against B73 labels | Hazel |
| 07c | `07c_spike_detection.R` | Per-spike detection; ERCC dose–response; SIRV E0 check | Hazel |
| 08a | `08a_eqtl_build_inputs.py` | Join M5-adjusted expression to HMM genotypes by chamber position; kinship, markers | local or Hazel |
| 08b | `08b_eqtl_scan.py` | Kinship mixed-model (LOCO) cis/trans eQTL scan, hotspots | local or Hazel |
| — | `demultiplex.sh` | Per-sample cDNA FASTQs for genotyping (uses `ril_genotyping/config.sh`) | Hazel (LSF) |

Run all scripts from the project root. 05-scripts write to `results/DE_v2/`;
`06` writes to `results/ML_export/`; 07-scripts write to `output/spike/`; 08 to `results/eQTL_M5/`.

## Current DE analysis (summary)

- Samples: 375 pass QC (8 removed with < 10% of pool-median UMIs); DE uses the 342 from the
  three group-1 sessions (26 B73, 51 NIL, 265 RIL), since group 2 is RIL-only.
- Genes: edgeR `filterByExpr` (class design, `min.count = 10`) → 15,024 genes; TMM.
- Model M5: `~ 0 + class + session + plate + row + ns(column, 3)`; terms chosen by drop-term
  F-tests (≥ 5% of genes at FDR < 0.05). voom + class sample weights (`arrayWeights`) +
  `duplicateCorrelation` blocking on line; robust eBayes; BH FDR < 0.05.
- Result: RIL vs B73 2,542 DE genes; NIL vs B73 42; RIL vs NIL 1,008.
- Pending: two sample-sheet fixes are applied in the eQTL join but not yet in `data/metadata.csv`
  (PN3 plant at run 2, chamber 1, H1: NIL079DH → LANPT16B207; PN4_SID357: LANPT16B304 → LANPT16B366).
  Update the metadata and rerun 04–06 to carry them into the DE.

## eQTL (summary)

318 plants × 15,346 genes × 2,063 1-Mb PT-dosage markers; rank-normalized M5-adjusted expression,
session covariate, LOCO kinship (EMMAX-style), FDR 0.05. Details and results: `results/eQTL_M5/summary.txt`.
Join note: on plate 3 the expression metadata numbers plants in reverse relative to the genotype
files (expression SID*n* = genotype SID(481 − *n*)); 08a joins on chamber position instead.

## Environment

- Hazel (NCSU, LSF). Conda env: `/usr/local/usrapps/maize/zglover/brbseq_environment/env`
  — activate it before `bsub`.
- STAR index: `/rsstu/users/r/rrellan/sara/ref/STAR_index` (B73 RefGen_v5, Zm00001eb.1).
- Local R ≥ 4.4 with edgeR, limma, splines, data.table, dplyr, tidyr, ggplot2, patchwork.

Genotyping from the same reads lives in a separate project:
`/rsstu/users/r/rrellan/CERCA-Cold/ril_genotyping_dkhmm.
