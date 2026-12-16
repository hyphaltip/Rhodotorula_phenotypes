import csv, json, math
import numpy as np
import pyarrow.parquet as pq
from collections import defaultdict
from numpy.linalg import lstsq
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score, adjusted_rand_score
WDX = '/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/rhodo_mannoprotein_2026-12-11'
DIRP = '/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Phenotyping/Heavy_Metals/ArrayedHeavyMetalScreen/Data/Latest'
OUT = WDX + '/color_adj/'
import os; os.makedirs(OUT, exist_ok=True)
want = ['Metadata_Strain','Metadata_Concentration','ColorLab_L*GeoMedian','ColorLab_a*GeoMedian','ColorLab_b*GeoMedian','Size_Area']
t = pq.read_table(DIRP + '/all_metals_measurementmeta.parquet', columns=want).to_pylist()
def ok(v): return v is not None and not (isinstance(v, float) and math.isnan(v))
ctl = [r for r in t if ok(r['ColorLab_L*GeoMedian']) and ok(r['ColorLab_a*GeoMedian']) and ok(r['ColorLab_b*GeoMedian']) and ok(r['Size_Area']) and float(r['Size_Area']) >= 800 and not str(r['Metadata_Strain']).startswith('Control') and float(r['Metadata_Concentration']) == 0.0]
la = np.log(np.array([float(r['Size_Area']) for r in ctl]))
Xd = np.column_stack([np.ones(len(la)), la, la ** 2])
chan = {'L': np.array([float(r['ColorLab_L*GeoMedian']) for r in ctl]), 'a': np.array([float(r['ColorLab_a*GeoMedian']) for r in ctl]), 'b': np.array([float(r['ColorLab_b*GeoMedian']) for r in ctl])}
adj = {}
for nm, v in chan.items():
    beta = lstsq(Xd, v, rcond=None)[0]
    adj[nm] = v - Xd @ beta + v.mean()
print('control colonies used', len(ctl), flush=True)
per = defaultdict(lambda: {'L': [], 'a': [], 'b': []})
for i, r in enumerate(ctl):
    s = str(r['Metadata_Strain'])
    per[s]['L'].append(adj['L'][i]); per[s]['a'].append(adj['a'][i]); per[s]['b'].append(adj['b'][i])
orig = list(csv.DictReader(open(WDX + '/color_panel2/strain_colours.tsv'), delimiter='\t'))
origcls = {r['strain']: (r['name'], r['cls']) for r in orig}
rows = []
for s, d in per.items():
    if len(d['L']) < 5 or s not in origcls: continue
    L_, a_, b_ = np.median(d['L']), np.median(d['a']), np.median(d['b'])
    C_ = math.hypot(a_, b_); h_ = math.degrees(math.atan2(b_, a_)) % 360
    rows.append(dict(strain=s, name=origcls[s][0], n=len(d['L']), L=round(float(L_), 2), a=round(float(a_), 2), b=round(float(b_), 2), C=round(float(C_), 2), h=round(float(h_), 1), cls=origcls[s][1]))
with open(OUT + 'strain_colours_sizeadj.tsv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(rows)
X = np.array([[r['L'], r['a'], r['b']] for r in rows]); Z = (X - X.mean(0)) / X.std(0)
pca = PCA(n_components=3).fit(Z); P = pca.transform(Z)
print('strains', len(rows), 'PCA variance', np.round(pca.explained_variance_ratio_, 3).tolist(), flush=True)
for i in range(3): print(' PC%d loadings (L,a,b)' % (i + 1), np.round(pca.components_[i], 3).tolist(), flush=True)
sil = {}; best = None
for k in range(2, 9):
    km = KMeans(n_clusters=k, n_init=20, random_state=1).fit(Z)
    s_ = silhouette_score(Z, km.labels_); sil[k] = round(float(s_), 3)
    if k >= 3 and (best is None or s_ > best[0]): best = (s_, k, km.labels_)
print('silhouette', sil, flush=True)
s_, kb, lab = best
print('chosen k', kb, flush=True)
rng = np.random.default_rng(5)
full = lab; aris = []
for it in range(100):
    idx = rng.choice(len(Z), int(0.8 * len(Z)), replace=False)
    l2 = KMeans(n_clusters=kb, n_init=10, random_state=it).fit(Z[idx]).labels_
    aris.append(adjusted_rand_score(full[idx], l2))
print('bootstrap ARI median', round(float(np.median(aris)), 3), 'IQR', round(float(np.percentile(aris, 25)), 3), round(float(np.percentile(aris, 75)), 3), flush=True)
for c in range(kb):
    idx = np.where(lab == c)[0]
    m = X[idx].mean(0)
    print('cluster', c, 'n', len(idx), 'L %.1f a %.1f b %.1f' % tuple(m), 'auto', dict(zip(*np.unique([rows[i]['cls'] for i in idx], return_counts=True))), flush=True)
with open(OUT + 'clusters_sizeadj.tsv', 'w') as fh:
    fh.write('strain\tname\tcluster\tpc1\tpc2\tpc3\n')
    for i, r in enumerate(rows): fh.write('\t'.join([r['strain'], r['name'], str(int(lab[i])), '%.4f' % P[i, 0], '%.4f' % P[i, 1], '%.4f' % P[i, 2]]) + '\n')
json.dump(dict(silhouette=sil, k=kb, var=pca.explained_variance_ratio_.tolist(), ari_median=float(np.median(aris))), open(OUT + 'clustering_sizeadj.json', 'w'))
print('done', flush=True)
