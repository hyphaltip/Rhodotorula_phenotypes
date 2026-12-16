import csv, json, math, os
import numpy as np
import pyarrow.parquet as pq
from collections import defaultdict
from numpy.linalg import lstsq
from scipy.stats import spearmanr
WDX = '/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/rhodo_mannoprotein_2026-12-11'
DIRP = '/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Phenotyping/Heavy_Metals/ArrayedHeavyMetalScreen/Data/Latest'
OUT = WDX + '/induction/'
METALS = ['Cadmium','Chromium','Copper','Iron','Lead','Zinc']
want = ['Metadata_Strain','Metadata_Compound','Metadata_Concentration','Metadata_capture_datetime','Metadata_run_number','ColorLab_L*GeoMedian','ColorLab_a*GeoMedian','ColorLab_b*GeoMedian','Size_Area']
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
rows = [r for r in rows if str(r['Metadata_capture_datetime']) in med]
for r in rows: r['cen'] = r['adj'] - med[str(r['Metadata_capture_datetime'])]
# run x compound correction: subtract the run's median shift for each compound (all strains, all doses)
rc = defaultdict(list)
for r in rows: rc[(str(r['Metadata_run_number']), str(r['Metadata_Compound']))].append(r['cen'])
rmed = {k: np.median(np.array(v), axis=0) for k, v in rc.items() if len(v) >= 20}
print('run x compound cells', len(rmed), 'runs', len(set(k[0] for k in rmed)), flush=True)
for r in rows:
    k = (str(r['Metadata_run_number']), str(r['Metadata_Compound']))
    r['cen2'] = r['cen'] - rmed[k] if k in rmed else r['cen']
grp = defaultdict(list)
for r in rows: grp[(str(r['Metadata_Strain']), str(r['Metadata_Compound']), float(r['Metadata_Concentration']))].append(r['cen2'])
cen = {k: (np.median(np.array(v), axis=0), len(v)) for k, v in grp.items() if len(v) >= 10}
strains_all = sorted(set(k[0] for k in cen))
names = {m_['strain']: m_['name'] for m_ in json.load(open(WDX + '/colour_explorer/manifest.json'))}
with open(OUT + 'strain_metal_response_runadj.tsv', 'w') as fh:
    fh.write('strain\tname\tmetal\tndose\tdL\tda\tdb\n')
    for s in strains_all:
        for m in METALS:
            base = cen.get((s, m, 0.0))
            doses = sorted([k[2] for k in cen if k[0] == s and k[1] == m and k[2] > 0])
            if base is None or len(doses) < 2: continue
            mu = np.mean([cen[(s, m, d)][0] - base[0] for d in doses], axis=0)
            fh.write('\t'.join([s, names.get(s, ''), m, str(len(doses))] + ['%.2f' % x for x in mu]) + '\n')
print('wrote strain_metal_response_runadj.tsv', flush=True)
