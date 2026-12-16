import csv, json, math, os
import numpy as np
import pyarrow.parquet as pq
from collections import defaultdict
from numpy.linalg import lstsq
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
WDX = '/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/rhodo_mannoprotein_2026-12-11'
DIRP = '/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Phenotyping/Heavy_Metals/ArrayedHeavyMetalScreen/Data/Latest'
OUT = WDX + '/induction/'
os.makedirs(OUT, exist_ok=True)
METALS = ['Cadmium','Chromium','Copper','Iron','Lead','Zinc']
want = ['Metadata_Strain','Metadata_Compound','Metadata_Concentration','Metadata_capture_datetime','ColorLab_L*GeoMedian','ColorLab_a*GeoMedian','ColorLab_b*GeoMedian','Size_Area']
t = pq.read_table(DIRP + '/all_metals_measurementmeta.parquet', columns=want).to_pylist()
def ok(v): return v is not None and not (isinstance(v, float) and math.isnan(v))
rows = [r for r in t if ok(r['ColorLab_L*GeoMedian']) and ok(r['ColorLab_a*GeoMedian']) and ok(r['ColorLab_b*GeoMedian']) and ok(r['Size_Area']) and float(r['Size_Area']) >= 800 and not str(r['Metadata_Strain']).startswith('Control')]
CH = {'L': 'ColorLab_L*GeoMedian', 'a': 'ColorLab_a*GeoMedian', 'b': 'ColorLab_b*GeoMedian'}
ctl = [r for r in rows if float(r['Metadata_Concentration']) == 0.0]
lac = np.log(np.array([float(r['Size_Area']) for r in ctl])); Xc = np.column_stack([np.ones(len(lac)), lac, lac**2])
beta = {}; cm = {}
for ch, col in CH.items():
    v = np.array([float(r[col]) for r in ctl]); beta[ch] = lstsq(Xc, v, rcond=None)[0]; cm[ch] = v.mean()
for r in rows:
    la = math.log(float(r['Size_Area'])); x = np.array([1.0, la, la*la])
    r['adj'] = np.array([float(r[CH[c]]) - float(x @ beta[c]) + cm[c] for c in ['L','a','b']])
img = defaultdict(list)
for r in rows: img[str(r['Metadata_capture_datetime'])].append(r)
med = {k: np.median(np.array([r['adj'] for r in v]), axis=0) for k, v in img.items() if len(v) >= 5}
grp = defaultdict(list)
for r in rows:
    k = str(r['Metadata_capture_datetime'])
    if k not in med: continue
    grp[(str(r['Metadata_Strain']), str(r['Metadata_Compound']), float(r['Metadata_Concentration']))].append(r['adj'] - med[k])
cen = {k: (np.median(np.array(v), axis=0), len(v)) for k, v in grp.items() if len(v) >= 10}
strains = sorted(set(k[0] for k in cen))
resp = {}
for s in strains:
    for m in METALS:
        base = cen.get((s, m, 0.0))
        doses = sorted([k[2] for k in cen if k[0] == s and k[1] == m and k[2] > 0])
        if base is None or len(doses) < 2: continue
        d = {dd: cen[(s, m, dd)][0] - base[0] for dd in doses}
        half = len(doses) // 2
        lo = np.mean([d[x] for x in doses[:half]], axis=0); hi = np.mean([d[x] for x in doses[half:]], axis=0)
        resp[(s, m)] = dict(mean=np.mean([d[x] for x in doses], axis=0), lo=lo, hi=hi, ndose=len(doses))
print('strain-metal responses', len(resp), flush=True)
strains_all = sorted(set(k[0] for k in resp))
names = {}
for m_ in json.load(open(WDX + '/colour_explorer/manifest.json')): names[m_['strain']] = m_['name']
with open(OUT + 'strain_metal_response.tsv', 'w') as fh:
    fh.write('strain\tname\tmetal\tndose\tdL\tda\tdb\n')
    for (s, m), v in sorted(resp.items()):
        fh.write('\t'.join([s, names.get(s, ''), m, str(v['ndose'])] + ['%.2f' % x for x in v['mean']]) + '\n')
print('reliability: across strains, correlation of mean shift at low vs high doses (db, da, dL)', flush=True)
for m in METALS:
    ss = [s for s in strains_all if (s, m) in resp and (s, m) in resp]
    for ci, c in enumerate(['dL', 'da', 'db']):
        x = [resp[(s, m)]['lo'][ci] for s in ss]; y = [resp[(s, m)]['hi'][ci] for s in ss]
        print(' ', m, c, 'rho', round(float(spearmanr(x, y)[0]), 3), 'n', len(ss), flush=True)
print('cross-metal correlation of db across strains (spearman)', flush=True)
M = {}
for m in METALS:
    for s in strains_all:
        if (s, m) in resp: M.setdefault(m, {})[s] = resp[(s, m)]['mean'][2]
hdr = [m[:4] for m in METALS]
print('     ' + ' '.join('%6s' % h for h in hdr), flush=True)
for m1 in METALS:
    line = []
    for m2 in METALS:
        common = [s for s in M.get(m1, {}) if s in M.get(m2, {})]
        line.append(round(float(spearmanr([M[m1][s] for s in common], [M[m2][s] for s in common])[0]), 2) if len(common) > 10 else None)
    print('%5s' % m1[:4], ' '.join('%6s' % x for x in line), flush=True)
pair = [s for s in strains_all if all((s, m) in resp for m in METALS)]
print('strains with all six metals', len(pair), flush=True)
X = np.array([np.concatenate([resp[(s, m)]['mean'] for m in METALS]) for s in pair])
pca = PCA(n_components=4).fit(X - X.mean(0)); P = pca.transform(X - X.mean(0))
print('PCA of response profiles variance', np.round(pca.explained_variance_ratio_, 3).tolist(), flush=True)
json.dump(dict(strains=pair, pc=P.tolist(), var=pca.explained_variance_ratio_.tolist()), open(OUT + 'response_pca.json', 'w'))
contrast = []
for s in strains_all:
    if (s, 'Iron') in resp and (s, 'Chromium') in resp and (s, 'Copper') in resp:
        fe = resp[(s, 'Iron')]['mean'][2]; crcu = (resp[(s, 'Chromium')]['mean'][2] + resp[(s, 'Copper')]['mean'][2]) / 2
        contrast.append((fe - crcu, s, names.get(s, ''), fe, resp[(s, 'Chromium')]['mean'][2], resp[(s, 'Copper')]['mean'][2]))
contrast.sort(reverse=True)
print('top yellow on iron relative to Cr/Cu (dB Fe, dB Cr, dB Cu):', flush=True)
for c in contrast[:12]: print(' ', c[1], c[2], 'contrast %.1f' % c[0], 'Fe %.1f Cr %.1f Cu %.1f' % (c[3], c[4], c[5]), flush=True)
print('top pink/red on Cr,Cu relative to Fe:', flush=True)
for c in contrast[-8:]: print(' ', c[1], c[2], 'contrast %.1f' % c[0], 'Fe %.1f Cr %.1f Cu %.1f' % (c[3], c[4], c[5]), flush=True)
t123 = [(m, round(float(resp[('123', m)]['mean'][2]), 1), round(float(resp[('123', m)]['mean'][1]), 1)) for m in METALS if ('123', m) in resp]
print('strain 123 (TFCN_25-333Y-2) mean db and da by metal:', t123, flush=True)
json.dump([dict(strain=c[1], name=c[2], contrast=c[0], fe=c[3], cr=c[4], cu=c[5]) for c in contrast], open(OUT + 'iron_vs_crcu_contrast.json', 'w'))
print('done', flush=True)
