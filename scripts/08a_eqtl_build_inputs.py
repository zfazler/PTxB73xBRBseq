"""
eqtl_01_build_inputs.py
-----------------------
Step 1 of the B73 x PT eQTL: join expression (M5-adjusted) to dkHMM genotypes on the TRUE plant, and build the
matrices for mapping. Nothing is mapped here.

Join: on plate 3 the expression metadata numbers plant SIDs in reverse (expression SID n = genotype SID 481-n);
      plates 1, 2 and 4 use the same IDs. geno_plant_id applies that rule and is checked against chamber position
      (run + experimental_group + row + column <-> chamber_run + chamber + row + col in pheno_by_unit.tsv): every
      position-matched plant agrees, has the same line (after the 2 fixes below) and the same library well.
Corrections carried into plant_metadata_corrected.csv:
      PN3 plant at run 2, chamber 1, H1 (expression PN3_SID238 / genotype PN3_SID243): NIL079DH -> LANPT16B207 (ril)
          (photo RUN2_H1_RIL207; genotype matches B207 SNP capture at 0.997)
      PN4_SID357: LANPT16B304 -> LANPT16B366 (photo RUN3_D8_RIL366; matches the other B366 plant at 0.946 vs 0.66 for B304)
Plants used (eqtl_include = 1): genotyped RILs and NIL/NIL-DHs (VCF), minus
      b73_check (all-B73, uninformative), no_genotype (removed at the genotyping stage: failed/flagged libraries and
      outcrosses), de_low_umi (the 8 low-UMI libraries excluded from the DE), snpcap_mismatch (B102, B135, B139, B189).
Expression: results/ML_export/plant_log2CPM_M5_adjusted.csv.gz (session + plate + spatial removed, class kept),
      rank inverse-normal transformed per gene across the included plants.
Genotype: VCF DS (expected PT dosage 0-2), averaged within 1-Mb bins of reliable genes -> markers.
Covariates: session (run x experimental group) dummies; kinship = VanRaden GRM from the bin dosages.
Inputs : <expr dir> = results/ML_export ; <geno dir> = pt_b73_genotyping_dkhmm/share ; pheno_by_unit.tsv
Outputs: <out>/plant_metadata_corrected.csv, eqtl_inputs.npz (Y, X, K, covariates, ids), markers.tsv, genes_expr.tsv
Run    : python eqtl_01_build_inputs.py <expr dir> <geno dir> <pheno_by_unit.tsv> <out dir>
Author / date: Zehta Glover (Rellan-Alvarez lab), 2026-11-23
"""
import sys, os, gzip, numpy as np, pandas as pd
from scipy.stats import norm, rankdata
EXPR, GENO, PBU, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
SNPCAP_BAD = {'LANPT16B102', 'LANPT16B135', 'LANPT16B139', 'LANPT16B189'}
DE_LOW_UMI = {'PN1_SID78', 'PN1_SID73', 'PN2_SID155', 'PN3_SID210', 'PN3_SID208', 'PN3_SID202', 'PN4_SID322', 'PN4_SID353'}  # expression IDs

# ---- 1. metadata: position join + corrections ----
m = pd.read_csv(f'{EXPR}/plant_metadata.csv', dtype=str)
p = pd.read_csv(PBU, sep='\t', dtype=str)
m['pos_key'] = m.run + '_' + m.experimental_group + '_' + m.chamber_row + m.chamber_column
p['pos_key'] = p.chamber_run + '_' + p.chamber + '_' + p.row + p.col
assert not m.pos_key.duplicated().any() and not p.pos_key.duplicated().any(), 'chamber positions are not unique'
n = m.sample_id.str.extract(r'PN(\d)_SID(\d+)').astype(int)
m['geno_plant_id'] = np.where(n[0] == 3, 'PN3_SID' + (481 - n[1]).astype(str), m.sample_id)   # plate 3 numbered in reverse
q = m.merge(p[['pos_key', 'unit_id', 'line']], on='pos_key', how='left')                       # independent check by position
hit = q.unit_id.notna()
print(f'ID rule vs chamber position: {(q.unit_id[hit] == q.geno_plant_id[hit]).sum()} of {hit.sum()} position-matched plants agree '
      f'({(~hit).sum()} expression positions not in pheno_by_unit, joined by the ID rule only)')
assert (q.unit_id[hit] == q.geno_plant_id[hit]).all()
LINE_FIX = {'PN3_SID243': 'LANPT16B207', 'PN4_SID357': 'LANPT16B366'}                         # keyed by genotype plant ID
m['line_corrected'] = m.geno_plant_id.map(LINE_FIX).fillna(m.genotype)
m['class_corrected'] = np.where(m.geno_plant_id.isin(LINE_FIX), 'ril', m['class'])
fix = m.line_corrected != m.genotype
print('label corrections:\n' + m.loc[fix, ['sample_id', 'geno_plant_id', 'genotype', 'line_corrected']].to_string(index=False))
lab = q[hit].assign(lc=m.line_corrected[hit].values)
print(f'corrected line == pheno_by_unit line at the same position: {(lab.lc == lab.line).sum()} of {hit.sum()}')

# ---- 2. genotypes from the VCF (DS) ----
with gzip.open(f'{GENO}/b73_x_pt_rils_nils_dh.vcf.gz', 'rt') as f:
    rows = []
    for l in f:
        if l.startswith('##'): continue
        if l.startswith('#'): vs = l.rstrip('\n').split('\t')[9:]; continue
        t = l.rstrip('\n').split('\t'); fmt = t[8].split(':'); k = fmt.index('DS')
        rows.append((t[0], int(t[1]), [float(x.split(':')[k]) if x.split(':')[k] != '.' else np.nan for x in t[9:]]))
chrom = np.array([r[0] for r in rows]); pos = np.array([r[1] for r in rows]); D = np.array([r[2] for r in rows])  # genes x plants
m['in_vcf'] = m.geno_plant_id.isin(vs)

reason = np.select([m['class'] == 'b73', ~m.in_vcf, m.sample_id.isin(DE_LOW_UMI), m.line_corrected.isin(SNPCAP_BAD)],
                   ['b73_check', 'no_genotype', 'de_low_umi', 'snpcap_mismatch'], '')
m['exclude_reason'] = reason; m['eqtl_include'] = (reason == '').astype(int)
print('\nplants by status:'); print(m.groupby(['exclude_reason', 'class_corrected']).size().to_string())
m.drop(columns='pos_key').to_csv(f'{OUT}/plant_metadata_corrected.csv', index=False)
inc = m[m.eqtl_include == 1].reset_index(drop=True)

# 1-Mb bins
cols = [vs.index(u) for u in inc.geno_plant_id]
bins = pd.Series([f'{c}:{p // 1_000_000}' for c, p in zip(chrom, pos)])
Dg = pd.DataFrame(D[:, cols]).groupby(bins.values, sort=False).mean()
mk = pd.DataFrame({'marker': Dg.index}); mk[['chrom', 'bin']] = mk.marker.str.split(':', expand=True)
mk['bin'] = mk.bin.astype(int); mk['pos_mb'] = mk.bin + 0.5
mk['n_genes'] = bins.value_counts().reindex(mk.marker).values
X = Dg.to_numpy().T                                     # plants x markers
X = np.where(np.isnan(X), np.nanmean(X, 0), X)
keep = X.std(0) > 0.05                                   # drop monomorphic bins
X, mk = X[:, keep], mk[keep].reset_index(drop=True)
mk.to_csv(f'{OUT}/markers.tsv', sep='\t', index=False)
Z = (X - X.mean(0)) / X.std(0); K = Z @ Z.T / Z.shape[1]
print(f'\ngenotypes: {X.shape[1]} 1-Mb markers (from {len(chrom)} genes) x {X.shape[0]} plants; '
      f'mean PT dosage {X.mean() / 2:.3f}; kinship diag mean {np.diag(K).mean():.2f}')

# ---- 3. expression (M5-adjusted), rank-INT per gene ----
e = pd.read_csv(f'{EXPR}/plant_log2CPM_M5_adjusted.csv.gz').set_index('plant_id').loc[inc.plant_id]
Y = e.to_numpy(float)
Y = norm.ppf((np.apply_along_axis(rankdata, 0, Y) - 0.5) / Y.shape[0])
mm = pd.read_csv(f'{GENO}/marker_map.tsv', sep='\t').set_index('gene_id')
ge = pd.DataFrame({'gene_id': e.columns}); ge['chrom'] = ge.gene_id.map(mm.chrom); ge['pos_bp'] = ge.gene_id.map(mm.pos_bp_v5)
ge.to_csv(f'{OUT}/genes_expr.tsv', sep='\t', index=False)
print(f'expression: {Y.shape[1]} genes x {Y.shape[0]} plants; {ge.chrom.notna().sum()} genes have a v5 position '
      f'(the rest are masked/non-marker genes: positions needed from genes.tsv before the cis scan)')

# ---- 4. covariates ----
S = pd.get_dummies(inc.session, drop_first=True, dtype=float)
Cv = np.column_stack([np.ones(len(inc)), S.to_numpy()])
print(f'covariates: intercept + session ({", ".join(S.columns)}); sessions: {inc.session.value_counts().to_dict()}')
print(f'classes: {inc.class_corrected.value_counts().to_dict()}; lines: {inc.line_corrected.nunique()} '
      f'({(inc.line_corrected.value_counts() > 1).sum()} with >1 plant)')
np.savez_compressed(f'{OUT}/eqtl_inputs.npz', Y=Y.astype(np.float32), X=X.astype(np.float32), K=K, C=Cv,
                    plants=inc.plant_id.to_numpy(), geno_ids=inc.geno_plant_id.to_numpy(), lines=inc.line_corrected.to_numpy(),
                    genes=e.columns.to_numpy(), markers=mk.marker.to_numpy())
print(f'\nwrote {OUT}/plant_metadata_corrected.csv, eqtl_inputs.npz, markers.tsv, genes_expr.tsv')
