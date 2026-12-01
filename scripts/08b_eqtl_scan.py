"""
eqtl_02_scan.py
---------------
Step 2 of the B73 x PT eQTL: genome-wide scan of every expressed gene against every 1-Mb genotype marker with a
kinship mixed model, then cis and trans calls. Inputs come from eqtl_01_build_inputs.py.

Model (per gene, per marker):  y = C b + x g + u + e,   u ~ N(0, s2_g K_loco),  e ~ N(0, s2_e I)
  y : M5-adjusted log2CPM, rank inverse-normal transformed; C : intercept + session; x : PT dosage (0-2) at the marker
  K_loco : kinship from all markers EXCEPT the tested marker's chromosome (LOCO), so a cis effect is not absorbed
  Variance ratio h2 estimated per gene and chromosome by REML on a grid of 41 values (null model, then held fixed:
  EMMAX/P3D-style), then each marker is tested with a 1-df F test in the rotated (GLS) space.
  Effect g = change in y (SD units) per extra PT allele; g < 0 means the PT allele LOWERS expression.
cis   : markers whose 1-Mb bin centre is within 1.5 Mb of the gene midpoint (the gene's bin and its neighbours).
        Gene-level p = min p x number of cis markers (Bonferroni within the window); FDR (BH) across genes.
trans : markers on another chromosome, or on the gene's chromosome > 10 Mb away AND in weak linkage with the gene's own
        locus (r2 < 0.1). RIL segments are tens of Mb long, so same-chromosome peaks in linkage are cis effects seen
        through linkage, not trans. Genome-wide null: 10,000 standard-normal phenotypes
        scanned with the same covariates; their per-phenotype minimum p fitted to Beta(a, b) (tensorQTL-style) to give a
        gene-level p for each chromosome's best trans marker; FDR (BH) across all gene x chromosome peaks.
Mapping-bias flag: for cis-eGenes, reads from PT alleles can align worse to B73 and look under-expressed, so
        'pt_lower' (g < 0) cis effects are flagged; masked genes (reliable = 0 in genes.tsv) are flagged as well.
Inputs : <in dir> = output of eqtl_01 (eqtl_inputs.npz, markers.tsv); <genes.tsv> (dkHMM results/export/genes.tsv)
Outputs: <out>/cis_eqtl.tsv (one row per gene), trans_eqtl.tsv (significant gene x chromosome peaks; same_chrom column marks distal same-chromosome peaks),
         hotspots.tsv (trans peaks per marker), scan_neglog10p.npy + scan_effect.npy (genes x markers), summary.txt
Run    : python eqtl_02_scan.py <in dir> <genes.tsv> <out dir> [--fdr 0.05]
Author / date: Zehta Glover (Rellan-Alvarez lab), 2026-11-23
"""
import sys, os, numpy as np, pandas as pd
from scipy import stats
IN, GENES, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)
FDR = float(sys.argv[sys.argv.index('--fdr') + 1]) if '--fdr' in sys.argv else 0.05
rng = np.random.default_rng(1)
d = np.load(f'{IN}/eqtl_inputs.npz', allow_pickle=True)
Y, X, C = d['Y'].astype(float), d['X'].astype(float), d['C']; genes, markers = d['genes'], d['markers']
mk = pd.read_csv(f'{IN}/markers.tsv', sep='\t'); assert (mk.marker.values == markers).all()
n, G = Y.shape; M = X.shape[1]; p = C.shape[1]; df = n - p - 1
gt = pd.read_csv(GENES, sep='\t').set_index('gene_id')
ge = pd.DataFrame({'gene_id': genes}); ge['chrom'] = ge.gene_id.map(gt.chrom); ge['mid_mb'] = ge.gene_id.map(gt.midpoint) / 1e6
ge['masked'] = ge.gene_id.map(gt.reliable).eq(0)
print(f'{G} genes x {M} markers x {n} plants; {ge.chrom.isna().sum()} genes without a position (cis not tested)')
Z = (X - X.mean(0)) / X.std(0)
CH = [f'chr{i}' for i in range(1, 11)]
H2 = np.linspace(0, 0.98, 41)

def bh(pv):
    pv = np.asarray(pv); o = np.argsort(pv); q = pv[o] * len(pv) / np.arange(1, len(pv) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty_like(q); out[o] = np.minimum(q, 1); return out

def rotate(ch):
    keep = (mk.chrom != ch).values
    K = Z[:, keep] @ Z[:, keep].T / keep.sum()
    s, U = np.linalg.eigh(K); s = np.clip(s, 0, None)
    return s, U

def reml_h2(s, Yr, Cr):
    best = np.full(Yr.shape[1], -np.inf); arg = np.zeros(Yr.shape[1], int)
    for i, h in enumerate(H2):
        v = h * s + (1 - h); w = 1 / v
        A = (Cr * w[:, None]).T @ Cr; B = (Cr * w[:, None]).T @ Yr
        beta = np.linalg.solve(A, B); R = Yr - Cr @ beta
        rss = (w[:, None] * R ** 2).sum(0)
        ll = -0.5 * ((n - p) * np.log(rss) + np.log(v).sum() + np.linalg.slogdet(A)[1])
        up = ll > best; best[up] = ll[up]; arg[up] = i
    return arg

def test(w, Yr, Xr, Cr):                                # returns -log10 p and effect, markers x genes
    sw = np.sqrt(w)[:, None]; Yt, Xt, Ct = Yr * sw, Xr * sw, Cr * sw
    Q, _ = np.linalg.qr(Ct); Yp = Yt - Q @ (Q.T @ Yt); Xp = Xt - Q @ (Q.T @ Xt)
    xx = (Xp ** 2).sum(0); yy = (Yp ** 2).sum(0); xy = Xp.T @ Yp
    b = xy / xx[:, None]; r2 = np.clip(xy ** 2 / (xx[:, None] * yy[None, :]), 0, 0.999999)
    F = r2 * df / (1 - r2)
    return -stats.f.logsf(F, 1, df) / np.log(10), b

NLP = np.zeros((G, M), np.float32); EFF = np.zeros((G, M), np.float32); H2G = np.zeros((G, 10), np.float32)
for ci, ch in enumerate(CH):
    s, U = rotate(ch); Yr, Cr = U.T @ Y, U.T @ C
    cols = np.where(mk.chrom.values == ch)[0]; Xr = U.T @ X[:, cols]
    arg = reml_h2(s, Yr, Cr); H2G[:, ci] = H2[arg]
    for i in np.unique(arg):
        gi = np.where(arg == i)[0]; w = 1 / (H2[i] * s + 1 - H2[i])
        nl, b = test(w, Yr[:, gi], Xr, Cr)
        NLP[np.ix_(gi, cols)] = nl.T; EFF[np.ix_(gi, cols)] = b.T
    print(f'{ch}: {len(cols)} markers scanned; median h2 (LOCO) {np.median(H2[arg]):.2f}')
np.save(f'{OUT}/scan_neglog10p.npy', NLP); np.save(f'{OUT}/scan_effect.npy', EFF)

# ---- cis ----
mchr, mpos = mk.chrom.values, mk.pos_mb.values
rows = []
for j, g in ge.iterrows():
    if pd.isna(g.chrom): continue
    c = np.where((mchr == g.chrom) & (np.abs(mpos - g.mid_mb) <= 1.5))[0]
    if not len(c): continue
    k = c[np.argmax(NLP[j, c])]
    rows.append((g.gene_id, g.chrom, g.mid_mb, g.masked, len(c), mk.marker[k], NLP[j, k], EFF[j, k], H2G[j, CH.index(g.chrom)]))
cis = pd.DataFrame(rows, columns=['gene_id', 'chrom', 'gene_mb', 'masked_gene', 'n_cis_markers', 'top_marker', 'neglog10p', 'effect_per_PT_allele', 'h2'])
cis['p_gene'] = np.minimum(10 ** -cis.neglog10p.astype(float) * cis.n_cis_markers, 1)
cis['q'] = bh(cis.p_gene); cis['cis_egene'] = cis.q < FDR
cis['pt_lower'] = cis.effect_per_PT_allele < 0
cis.sort_values('q').to_csv(f'{OUT}/cis_eqtl.tsv', sep='\t', index=False, float_format='%.4g')

# ---- trans: genome-wide null from 10,000 normal phenotypes ----
Q, _ = np.linalg.qr(C); Xp = X - Q @ (Q.T @ X); xx = (Xp ** 2).sum(0)
mins = []
for _ in range(10):
    E = rng.standard_normal((n, 1000)); Ep = E - Q @ (Q.T @ E); yy = (Ep ** 2).sum(0)
    r2 = np.clip((Xp.T @ Ep) ** 2 / (xx[:, None] * yy[None, :]), 0, 0.999999)
    mins.append(stats.f.sf((r2 * df / (1 - r2)).max(0), 1, df))
mins = np.clip(np.concatenate(mins), 1e-300, 1)
a, b_, _, _ = stats.beta.fit(mins, floc=0, fscale=1)
thr05 = stats.beta.ppf(0.05, a, b_)
print(f'genome-wide null: Beta(a={a:.3f}, b={b_:.1f}); per-gene 5% genome-wide threshold = -log10 p {-np.log10(thr05):.2f}')

R2 = np.corrcoef(X.T) ** 2
trows = []
for j, g in ge.iterrows():
    own = None
    if not pd.isna(g.chrom):
        oc = np.where(mchr == g.chrom)[0]; own = oc[np.argmin(np.abs(mpos[oc] - g.mid_mb))]
    for ch in CH:
        c = np.where(mchr == ch)[0]
        if g.chrom == ch: c = c[(np.abs(mpos[c] - g.mid_mb) > 10) & (R2[own, c] < 0.1)]
        if not len(c): continue
        k = c[np.argmax(NLP[j, c])]
        trows.append((g.gene_id, g.chrom, g.mid_mb, ch, mk.marker[k], mpos[k], NLP[j, k], EFF[j, k]))
tr = pd.DataFrame(trows, columns=['gene_id', 'gene_chrom', 'gene_mb', 'peak_chrom', 'peak_marker', 'peak_mb', 'neglog10p', 'effect_per_PT_allele'])
tr['p_gene'] = stats.beta.cdf(10 ** -tr.neglog10p.astype(float), a, b_)
tr['q'] = bh(tr.p_gene)
tr['same_chrom'] = tr.gene_chrom == tr.peak_chrom
trs = tr[tr.q < FDR].sort_values('q')
trs.to_csv(f'{OUT}/trans_eqtl.tsv', sep='\t', index=False, float_format='%.4g')

hs = trs.groupby('peak_marker').agg(n_trans_genes=('gene_id', 'size'), frac_pt_up=('effect_per_PT_allele', lambda e: (e > 0).mean())).reset_index()
hs = hs.merge(mk[['marker', 'chrom', 'pos_mb']], left_on='peak_marker', right_on='marker').drop(columns='marker')
lam = len(trs) / M
hs['poisson_p'] = stats.poisson.sf(hs.n_trans_genes - 1, lam)
hs['hotspot'] = hs.poisson_p < 0.05 / M
hs.sort_values('n_trans_genes', ascending=False).to_csv(f'{OUT}/hotspots.tsv', sep='\t', index=False, float_format='%.4g')

ce = cis[cis.cis_egene]
lines = [f'plants {n}, genes {G}, markers {M}; FDR {FDR}',
         f'cis: {len(cis)} genes tested; {len(ce)} cis-eGenes ({len(ce) / len(cis):.1%})',
         f'cis-eGenes where the PT allele lowers expression: {ce.pt_lower.mean():.1%} (50% expected without mapping bias)',
         f'  masked genes among cis-eGenes: {ce.masked_gene.sum()} ({ce.masked_gene.mean():.1%}); pt_lower among masked: {ce[ce.masked_gene].pt_lower.mean():.1%}, unmasked: {ce[~ce.masked_gene].pt_lower.mean():.1%}',
         f'trans: {len(trs)} significant gene x chromosome peaks in {trs.gene_id.nunique()} genes ({trs.same_chrom.sum()} distal same-chromosome) (genome-wide 5% per-gene threshold -log10 p {-np.log10(thr05):.2f})',
         f'hotspots (Poisson, Bonferroni over markers; expected {lam:.2f} per marker): {hs.hotspot.sum()}']
lines += ['  ' + r for r in hs[hs.hotspot].sort_values('n_trans_genes', ascending=False).head(15).apply(
    lambda r: f'{r.peak_marker}: {r.n_trans_genes} genes, {r.frac_pt_up:.0%} PT-up', axis=1)]
open(f'{OUT}/summary.txt', 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
