# Plant-level expression matrices (PT x B73 cold BRB-seq)

One row per plant, one column per gene. Sample labels are the corrected ones (column-order
plate loading, plate 3 rotated 180 degrees).

## Files

| File | Contents |
| --- | --- |
| `plant_counts_raw_UMI.csv.gz` | Raw UMI counts (not normalized), 375 plants x 15,346 genes |
| `plant_log2CPM_M5_adjusted.csv.gz` | TMM-normalized log2-CPM with chamber session, library plate, chamber row and chamber depth (3-df spline) removed; genotype class kept. Same rows and columns |
| `plant_metadata.csv` | Per plant: ID, genotype, class, session, chamber position, plate/well, depth, TMM factor |

## Rows (plants)

- 375 QC-passed plants from both experimental groups: 298 RIL, 51 NIL, 26 B73 checks.
- Excluded: 8 plants with < 10% of their pool's median UMIs, and the empty well.
- `plant_id` = `run-group row+column` in the chamber, e.g. `1-1 A10` (run 1, group 1, row A, column 10).
  Use it, or `genotype` + session, to join to phenotypes.
- The 26 B73 checks are replicates of one genotype; drop them (`class == "b73"`) unless the model needs them.

## Columns (genes)

- B73 RefGen_v5 gene IDs (Zm00001eb). 15,346 genes passing edgeR `filterByExpr`
  (class design, min.count = 10) across the 375 plants.

## Notes for modeling

- Raw counts carry sequencing depth: UMIs per plant range from ~96,000 to ~3.5 million. Normalize
  (e.g. divide by `total_UMIs_kept_genes` and log-transform) or use the adjusted matrix.
- Note for phenotypes and expression: Session and chamber position affect both expression and growth. 

Built by `scripts/06_export_plant_matrices.R` (sources `scripts/05_DE_setup.R`).
