import json, csv, math, sys
import numpy as np
W = '/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/rhodo_mannoprotein_2026-12-11'
cov = json.load(open(W + '/tree277/brownian_cov.json'))
names = [str(x) for x in cov['names']]; C = np.array(cov['C'], dtype=float)
pres = list(csv.reader(open(W + '/fam277_presence.tsv'), delimiter='\t'))
fams = pres[0][2:]
prow = {r[0]: r for r in pres[1:]}
resp = list(csv.DictReader(open(W + '/induction/strain_metal_response.tsv'), delimiter='\t'))
def phi_p(t): return math.erfc(abs(t) / math.sqrt(2))
def run(metal, col, tag):
    tr = {r['strain']: float(r[col]) for r in resp if r['metal'] == metal}
    keep = [i for i, s in enumerate(names) if s in tr and s in prow]
    tips = [names[i] for i in keep]
    Ck = C[np.ix_(keep, keep)]; Ck = Ck + 0.01 * float(np.mean(np.diag(Ck))) * np.eye(len(keep))
    Ci = np.linalg.inv(Ck)
    y = np.array([tr[s] for s in tips])
    res = []
    for fi, f in enumerate(fams):
        x = np.array([1.0 if int(prow[s][fi + 2]) > 0 else 0.0 for s in tips])
        npres = int(x.sum()); nabs = len(x) - npres
        if npres < 3 or nabs < 3: continue
        X = np.column_stack([np.ones(len(x)), x])
        A = np.linalg.inv(X.T @ Ci @ X); b = A @ (X.T @ Ci @ y)
        r = y - X @ b; s2 = float(r @ Ci @ r) / (len(y) - 2)
        se = math.sqrt(s2 * A[1, 1])
        res.append((f, npres, nabs, float(b[1]), se, phi_p(b[1] / se)))
    res.sort(key=lambda r: r[5]); m = len(res)
    q = {r[0]: min(1.0, r[5] * m / (i + 1)) for i, r in enumerate(res)}
    with open(W + '/induction/gls_%s.tsv' % tag, 'w') as fh:
        fh.write('family\tn_present\tn_absent\tbeta\tse\tp\tq_bh\n')
        for r in res: fh.write('%s\t%d\t%d\t%.4f\t%.4f\t%.5f\t%.4f\n' % (r[0], r[1], r[2], r[3], r[4], r[5], q[r[0]]))
    print(tag, 'strains', len(tips), 'families tested', m, 'q<0.05', sum(1 for r in res if q[r[0]] < 0.05), 'q<0.2', sum(1 for r in res if q[r[0]] < 0.2), flush=True)
    for r in res[:8]: print('  ', r[0], 'n', r[1], r[2], 'beta %.2f se %.2f p %.2g q %.3f' % (r[3], r[4], r[5], q[r[0]]), flush=True)
run('Iron', 'db', 'iron_db')
run('Copper', 'db', 'copper_db')
