import csv, json, glob, os, math
import numpy as np
import pyarrow.parquet as pq
from collections import defaultdict
from numpy.linalg import lstsq
from PIL import Image, ImageDraw
import zarr
import multiprocessing as mp
from itertools import groupby
WDX = '/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/rhodo_mannoprotein_2026-12-11'
DIRP = '/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Phenotyping/Heavy_Metals/ArrayedHeavyMetalScreen/Data/Latest'
PROC = '/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Phenotyping/Heavy_Metals/ArrayedHeavyMetalScreen/Data/Processed/'
OUT = WDX + '/breadth_all/'
os.makedirs(OUT, exist_ok=True)
NAME = {m['strain']: m['name'] for m in json.load(open(WDX + '/colour_explorer/manifest.json'))}
want = ['Metadata_ImageName','Metadata_Strain','Metadata_Compound','Metadata_Concentration','Metadata_capture_datetime','Bbox_CenterRR','Bbox_CenterCC','Bbox_MinRR','Bbox_MaxRR','Bbox_MinCC','Bbox_MaxCC','Size_Area','ColorLab_L*GeoMedian','ColorLab_a*GeoMedian','ColorLab_b*GeoMedian']
t = pq.read_table(DIRP + '/all_metals_measurementmeta.parquet', columns=want).to_pylist()
def ok(v): return v is not None and not (isinstance(v, float) and math.isnan(v))
CH = {'L': 'ColorLab_L*GeoMedian', 'a': 'ColorLab_a*GeoMedian', 'b': 'ColorLab_b*GeoMedian'}
rows = [r for r in t if ok(r['ColorLab_L*GeoMedian']) and ok(r['ColorLab_a*GeoMedian']) and ok(r['ColorLab_b*GeoMedian']) and ok(r['Size_Area']) and float(r['Size_Area']) >= 800]
ctl = [r for r in rows if not str(r['Metadata_Strain']).startswith('Control') and float(r['Metadata_Concentration']) == 0.0]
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
rows = [r for r in rows if str(r['Metadata_Strain']) != '' and not str(r['Metadata_Strain']).startswith('Control') and str(r['Metadata_capture_datetime']) in med]
store = {}
for d in glob.glob(PROC + '*/*/results/*/zarr'):
    for n_ in os.listdir(d):
        if n_.endswith('.ome.zarr'): store.setdefault(n_[:-9], os.path.join(d, n_))
by_strain = defaultdict(list)
for r in rows: by_strain[str(r['Metadata_Strain'])].append(r)
TILE = 130; COLS = 8
def build(s):
    try:
        rs = by_strain[s]
        tr = defaultdict(list)
        for r in rs: tr[(str(r['Metadata_Compound']), float(r['Metadata_Concentration']))].append(r)
        keys = sorted([k for k in tr if len(tr[k]) >= 5], key=lambda k: (k[0], k[1]))
        if len(keys) < 2: return s, None
        pick = []
        for k in keys:
            cen = np.median(np.array([r['adj'] - med[str(r['Metadata_capture_datetime'])] for r in tr[k]]), axis=0)
            m = np.median(np.array([r['adj'] for r in tr[k]]), axis=0)
            best = min(tr[k], key=lambda r: np.linalg.norm(r['adj'] - m))
            pick.append((k, best, cen, len(tr[k])))
        slots = []; row = 0
        for comp, grp in groupby(pick, key=lambda p: p[0][0]):
            items = list(grp)
            for start in range(0, len(items), COLS):
                for c, it in enumerate(items[start:start + COLS]): slots.append((row, c, it))
                row += 1
        nrow = row
        im = Image.new('RGB', (COLS * (TILE + 4), nrow * (TILE + 44) + 22), 'white')
        dr = ImageDraw.Draw(im)
        dr.text((4, 4), 'strain ' + s + ' (' + str(NAME.get(s, '')) + ') - one colony per condition, colour size-adjusted and centred on plate', fill='black')
        for rr_, cc_, (k, r, cen, n) in slots:
            gz = zarr.open(store[r['Metadata_ImageName']], mode='r')
            H, W0 = gz['rgb']['labels']['objmap']['0'].shape
            h_ = max(40, int(1.2 * max(r['Bbox_MaxRR'] - r['Bbox_MinRR'], r['Bbox_MaxCC'] - r['Bbox_MinCC']) / 2) + 10)
            cy, cx = int(r['Bbox_CenterRR']), int(r['Bbox_CenterCC'])
            y0, x0 = max(0, cy - h_), max(0, cx - h_); y1, x1 = min(H, cy + h_), min(W0, cx + h_)
            arr = np.clip(np.transpose(np.asarray(gz['rgb']['0'][:, y0:y1, x0:x1]), (1, 2, 0)).astype(np.float32) / 257.0, 0, 255).astype(np.uint8)
            x_, y_ = cc_ * (TILE + 4), 22 + rr_ * (TILE + 44)
            im.paste(Image.fromarray(arr).resize((TILE, TILE), Image.LANCZOS), (x_, y_))
            dr.text((x_ + 2, y_ + TILE + 2), k[0] + ' ' + ('%g' % k[1]) + ' (n%d)' % n, fill='black')
            dr.text((x_ + 2, y_ + TILE + 14), 'L%.0f a%.0f b%.0f' % (cen[0], cen[1], cen[2]), fill='black')
        im.save(OUT + 'breadth_' + s + '.png')
        return s, [dict(compound=k[0], conc=k[1], n=n, L=round(float(cen[0]), 2), a=round(float(cen[1]), 2), b=round(float(cen[2]), 2)) for k, r, cen, n in pick]
    except Exception as e:
        return s, 'ERROR ' + repr(e)
if __name__ == '__main__':
    strains = sorted(by_strain.keys(), key=lambda x: int(x) if x.isdigit() else 0)
    print('strains with colonies', len(strains), flush=True)
    summary = {}; errs = {}
    with mp.Pool(8) as pool:
        for n_, (s, res) in enumerate(pool.imap_unordered(build, strains, chunksize=1), 1):
            if isinstance(res, str): errs[s] = res
            elif res is not None: summary[s] = res
            if n_ % 20 == 0: print('done', n_, 'panels', len(summary), flush=True)
    json.dump(dict(names={s: NAME.get(s, '') for s in summary}, conditions=summary, errors=errs), open(OUT + 'breadth_all_summary.json', 'w'))
    print('panels', len(summary), 'skipped (fewer than 2 conditions)', len(strains) - len(summary) - len(errs), 'errors', len(errs), flush=True)
