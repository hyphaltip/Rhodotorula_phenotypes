import csv, json, sys
import numpy as np
from collections import defaultdict
# Usage: replicate_analysis.py <plate_plan.csv> <measurements.tsv> <out_dir>
# measurements.tsv columns: plate_set, replicate_plate, well_index, Size_Area, dL, da, db
# (colour already size-adjusted and centred on plate, as in the main screen)
def icc1(groups):
    k = np.mean([len(g) for g in groups]); grand = np.concatenate(groups).mean()
    msb = sum(len(g) * (g.mean() - grand) ** 2 for g in groups) / (len(groups) - 1)
    msw = sum(((g - g.mean()) ** 2).sum() for g in groups) / (sum(len(g) for g in groups) - len(groups))
    return (msb - msw) / (msb + (k - 1) * msw)
def run(plan_path, meas_path, out_dir):
    plan = {(r['plate_set'], r['replicate_plate'], r['well_index']): r for r in csv.DictReader(open(plan_path))}
    spots = []
    for r in csv.DictReader(open(meas_path), delimiter='\t'):
        p = plan.get((r['plate_set'], r['replicate_plate'], r['well_index']))
        if p is None or float(r['Size_Area']) < 800: continue
        spots.append(dict(strain=p['strain_id'], cond=p['condition'], dose=p['dose'], set=r['plate_set'], rep=r['replicate_plate'], db=float(r['db']), da=float(r['da'])))
    # per spot, per set, per strain: control-subtracted iron shift
    cell = defaultdict(list)
    for s in spots: cell[(s['strain'], s['cond'], s['dose'], s['set'], s['rep'])].append(s)
    shift = {}
    for k, v in cell.items():
        shift[k] = np.median([x['db'] for x in v])
    result = {}
    for strain in sorted(set(s['strain'] for s in spots)):
        for cond, dose in [('Iron', '10'), ('Iron', '20'), ('Copper', '10'), ('Copper', '20')]:
            per_set = []
            for setid in sorted(set(s['set'] for s in spots)):
                ctl = [shift[k] for k in shift if k[0] == strain and k[1] == 'Control' and k[3] == setid]
                tr = [shift[k] for k in shift if k[0] == strain and k[1] == cond and k[2] == dose and k[3] == setid]
                if ctl and tr: per_set.append(float(np.mean(tr) - np.mean(ctl)))
            result[(strain, cond, dose)] = per_set
    # reproducibility across plate sets for the iron shift at dose 20
    groups = [np.array([result[(s, 'Iron', '20')][i] for s in sorted(set(k[0] for k in result)) if len(result[(s, 'Iron', '20')]) == 3]) for i in range(3)]
    out = {'per_strain_iron20': {k[0]: v for k, v in result.items() if k[1] == 'Iron' and k[2] == '20'}}
    json.dump({'%s|%s|%s' % k: v for k, v in result.items()}, open(out_dir + '/replicate_shifts.json', 'w'), indent=1)
    return result
if __name__ == '__main__':
    run(sys.argv[1], sys.argv[2], sys.argv[3])
