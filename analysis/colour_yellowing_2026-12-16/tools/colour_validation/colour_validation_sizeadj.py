import csv, json, math
import numpy as np
import pyarrow.parquet as pq
from collections import defaultdict
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from scipy.stats import spearmanr
WDX = '/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/rhodo_mannoprotein_2026-12-11'
DIRP = '/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Phenotyping/Heavy_Metals/ArrayedHeavyMetalScreen/Data/Latest'
want = ['Metadata_ImageName','Metadata_Strain','Metadata_Compound','Metadata_Concentration','Metadata_capture_datetime','ColorLab_L*GeoMedian','ColorLab_a*GeoMedian','ColorLab_b*GeoMedian','Size_Area']
t = pq.read_table(DIRP + '/all_metals_measurementmeta.parquet', columns=want).to_pylist()
def ok(v): return v is not None and not (isinstance(v, float) and math.isnan(v))
rows = [r for r in t if ok(r['ColorLab_L*GeoMedian']) and ok(r['ColorLab_a*GeoMedian']) and ok(r['ColorLab_b*GeoMedian']) and ok(r['Size_Area']) and float(r['Size_Area']) >= 800 and not str(r['Metadata_Strain']).startswith('Control')]
# 1. size confound on control colonies
ctl = [r for r in rows if float(r['Metadata_Concentration']) == 0.0]
L = np.array([float(r['ColorLab_L*GeoMedian']) for r in ctl]); a = np.array([float(r['ColorLab_a*GeoMedian']) for r in ctl]); b = np.array([float(r['ColorLab_b*GeoMedian']) for r in ctl]); A = np.array([float(r['Size_Area']) for r in ctl])
C = np.hypot(a, b)
print('control colonies', len(ctl), flush=True)
print('size vs chroma spearman', round(float(spearmanr(A, C)[0]), 3), 'size vs L', round(float(spearmanr(A, L)[0]), 3), flush=True)
# 2. replicate consistency: per strain per image median, control only
from numpy.linalg import lstsq
la = np.log(A)
Xd = np.column_stack([np.ones(len(la)), la, la ** 2])
resid = {}
for nm, v in [('L', L), ('a', a), ('b', b)]:
    beta = lstsq(Xd, v, rcond=None)[0]
    resid[nm] = v - Xd @ beta
print('colour after removing log-area (quadratic): residual SD L %.2f a %.2f b %.2f' % (resid['L'].std(), resid['a'].std(), resid['b'].std()), flush=True)
ctl_rows = ctl
per = defaultdict(lambda: defaultdict(list))
for idx_, r in enumerate(ctl):
    per[str(r['Metadata_Strain'])][str(r['Metadata_capture_datetime'])].append((resid['L'][idx_], resid['a'][idx_], resid['b'][idx_]))
rep = {}
for s, d in per.items():
    vals = [np.median(np.array(v), axis=0) for k, v in d.items() if len(v) >= 1]
    if len(vals) >= 4: rep[s] = np.array(vals)
keysRep = None
print('strains with >=4 replicate images', len(rep), flush=True)
within = []; between_pairs = []
keys = list(rep.keys())
for s in keys:
    V = rep[s]
    for i in range(len(V)):
        for j in range(i + 1, len(V)): within.append(float(np.linalg.norm(V[i] - V[j])))
rng = np.random.default_rng(3)
for _ in range(20000):
    s1, s2 = rng.choice(len(keys), 2, replace=False)
    v1 = rep[keys[s1]][rng.integers(len(rep[keys[s1]]))]; v2 = rep[keys[s2]][rng.integers(len(rep[keys[s2]]))]
    between_pairs.append(float(np.linalg.norm(v1 - v2)))
print('replicate dE (same strain, different plates) median', round(float(np.median(within)), 2), 'mean', round(float(np.mean(within)), 2), flush=True)
print('between-strain dE median', round(float(np.median(between_pairs)), 2), 'mean', round(float(np.mean(between_pairs)), 2), flush=True)
# ICC(1) on strain means of image medians, per channel
for ci, name in enumerate(['L', 'a', 'b']):
    grp = [rep[s][:, ci] for s in keys]
    k = np.mean([len(g) for g in grp]); grand = np.concatenate(grp).mean()
    msb = sum(len(g) * (g.mean() - grand) ** 2 for g in grp) / (len(grp) - 1)
    msw = sum(((g - g.mean()) ** 2).sum() for g in grp) / (sum(len(g) for g in grp) - len(grp))
    icc = (msb - msw) / (msb + (k - 1) * msw)
    print('ICC', name, round(float(icc), 3), flush=True)
# 3. cluster stability by bootstrap on strain colours (normalised file)
cr = list(csv.DictReader(open(WDX + '/color_panel2/strain_colours.tsv'), delimiter='\t'))
X = np.array([[float(r['L']), float(r['a']), float(r['b'])] for r in cr]); Z = (X - X.mean(0)) / X.std(0)
full = KMeans(n_clusters=4, n_init=20, random_state=1).fit(Z).labels_
aris = []
for it in range(100):
    idx = rng.choice(len(Z), int(0.8 * len(Z)), replace=False)
    lab = KMeans(n_clusters=4, n_init=10, random_state=it).fit(Z[idx]).labels_
    aris.append(adjusted_rand_score(full[idx], lab))
print('cluster bootstrap ARI (80% subsample, k=4) median', round(float(np.median(aris)), 3), 'IQR', round(float(np.percentile(aris, 25)), 3), round(float(np.percentile(aris, 75)), 3), flush=True)
json.dump(dict(resid=True, size_chroma=float(spearmanr(A, C)[0]), rep_within=float(np.median(within)), rep_between=float(np.median(between_pairs)), ari_median=float(np.median(aris))), open(WDX + '/colour_validation_sizeadj.json', 'w'))
print('wrote colour_validation.json', flush=True)
