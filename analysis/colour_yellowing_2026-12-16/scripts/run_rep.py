import math
import numpy as np
import pyarrow.parquet as pq
from collections import defaultdict
from numpy.linalg import lstsq
DIRP = '/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Phenotyping/Heavy_Metals/ArrayedHeavyMetalScreen/Data/Latest'
want = ['Metadata_Strain','Metadata_Compound','Metadata_Concentration','Metadata_capture_datetime','Metadata_run_number','ColorLab_b*GeoMedian','Size_Area']
t = pq.read_table(DIRP + '/all_metals_measurementmeta.parquet', columns=want).to_pylist()
def ok(v): return v is not None and not (isinstance(v, float) and math.isnan(v))
rows = [r for r in t if ok(r['ColorLab_b*GeoMedian']) and ok(r['Size_Area']) and float(r['Size_Area']) >= 800 and not str(r['Metadata_Strain']).startswith('Control')]
ctl = [r for r in rows if float(r['Metadata_Concentration']) == 0.0]
la = np.log(np.array([float(r['Size_Area']) for r in ctl])); X = np.column_stack([np.ones(len(la)), la, la**2])
bb = lstsq(X, np.array([float(r['ColorLab_b*GeoMedian']) for r in ctl]), rcond=None)[0]; cm = np.mean([float(r['ColorLab_b*GeoMedian']) for r in ctl])
for r in rows:
    l = math.log(float(r['Size_Area'])); r['b'] = float(r['ColorLab_b*GeoMedian']) - float(np.array([1, l, l*l]) @ bb) + cm
img = defaultdict(list)
for r in rows: img[str(r['Metadata_capture_datetime'])].append(r)
med = {k: np.median([r['b'] for r in v]) for k, v in img.items() if len(v) >= 5}
cell = defaultdict(list)
for r in rows:
    k = str(r['Metadata_capture_datetime'])
    if k in med: cell[(str(r['Metadata_Strain']), str(r['Metadata_Compound']), float(r['Metadata_Concentration']), str(r['Metadata_run_number']))].append(r['b'] - med[k])
runs_by_metal = defaultdict(set)
for k in cell: runs_by_metal[k[1]].add(k[3])
print('runs per metal', {m: len(v) for m, v in runs_by_metal.items()}, flush=True)
# per strain x run shift for iron: mean over Fe doses>0 minus control in same run
for metal in ['Iron', 'Copper', 'Cadmium']:
    per = defaultdict(dict)
    for (s, m, d, run), v in cell.items():
        if m != metal or d == 0: continue
        base = cell.get((s, m, 0.0, run))
        if base is None or len(v) < 10 or len(base) < 10: continue
        per[s].setdefault(run, []).append(np.median(v) - np.median(base))
    multi = {s: {r: np.mean(x) for r, x in d.items()} for s, d in per.items() if len(d) >= 2}
    print(metal, 'strains in >=2 runs', len(multi), flush=True)
    if len(multi) >= 10:
        # ICC across runs: between-strain vs within-strain variance of run means
        grp = [np.array(list(d.values())) for d in multi.values()]
        k = np.mean([len(g) for g in grp]); grand = np.concatenate(grp).mean()
        msb = sum(len(g) * (g.mean() - grand) ** 2 for g in grp) / (len(grp) - 1)
        msw = sum(((g - g.mean()) ** 2).sum() for g in grp) / (sum(len(g) for g in grp) - len(grp))
        print(metal, 'run-to-run ICC of strain shift', round(float((msb - msw) / (msb + (k - 1) * msw)), 3), flush=True)
