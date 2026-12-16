import json, csv
import numpy as np
WDX = '/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/rhodo_mannoprotein_2026-12-11'
cov = json.load(open(WDX + '/tree277/brownian_cov.json'))
names = [str(x) for x in cov['names']]; C = np.array(cov['C'], dtype=float)
C = (C + C.T) / 2
ridge = 0.01 * np.mean(np.diag(C))
K = C + ridge * np.eye(len(C))
K = K / np.mean(np.diag(K))
idx_of = {n: i for i, n in enumerate(names)}
resp = list(csv.DictReader(open(WDX + '/induction/strain_metal_response.tsv'), delimiter='\t'))
def trait(metal, col):
    return {r['strain']: float(r[col]) for r in resp if r['metal'] == metal}
def fit(y, K):
    lam, U = np.linalg.eigh(K)
    lam = np.clip(lam, 1e-9, None)
    z = U.T @ y; ones = U.T @ np.ones(len(y))
    best = None
    grid = np.linspace(0, 0.995, 200)
    ll = []
    for h in grid:
        d = h * lam + (1 - h)
        w = 1 / d
        mu = (w * z * ones).sum() / (w * ones * ones).sum()
        r = z - mu * ones
        s2 = (w * r * r).sum() / len(y)
        ll.append(-0.5 * (len(y) * np.log(s2) + np.log(d).sum()))
    ll = np.array(ll); i = int(np.argmax(ll))
    inside = grid[ll >= ll[i] - 1.92]
    return grid[i], inside.min(), inside.max(), ll[i] - ll[0]
def perm_p(y, K, h_obs, n=999, seed=1):
    rng = np.random.default_rng(seed)
    lam, U = np.linalg.eigh(K); lam = np.clip(lam, 1e-9, None)
    def maxll(yy):
        z = U.T @ yy; ones = U.T @ np.ones(len(yy)); best = -1e18
        for h in np.linspace(0, 0.995, 100):
            d = h * lam + (1 - h); w = 1 / d
            mu = (w * z * ones).sum() / (w * ones * ones).sum(); r = z - mu * ones
            s2 = (w * r * r).sum() / len(yy)
            best = max(best, -0.5 * (len(yy) * np.log(s2) + np.log(d).sum()))
        return best
    lam0 = None
    obs = maxll(y)
    # H0: h2 = 0 likelihood
    z = U.T @ y; ones = U.T @ np.ones(len(y))
    null_ll = -0.5 * (len(y) * np.log(((z - (z * ones).sum() / (ones * ones).sum() * ones) ** 2).sum() / len(y)) + np.log(lam * 0 + 1).sum())
    stat = obs - null_ll
    cnt = 0
    for _ in range(n):
        p = rng.permutation(y)
        zp = U.T @ p
        ps = np.mean(p)
        st = (maxll(p) - (-0.5 * (len(p) * np.log(((zp - (zp * ones).sum() / (ones * ones).sum() * ones) ** 2).sum() / len(p)))))
        if st >= stat: cnt += 1
    return (cnt + 1) / (n + 1), stat
out = []
for metal, col, lab in [('Iron', 'db', 'Iron db (yellowing)'), ('Iron', 'dL', 'Iron dL'), ('Iron', 'da', 'Iron da'), ('Copper', 'db', 'Copper db'), ('Cadmium', 'db', 'Cadmium db'), ('Zinc', 'db', 'Zinc db'), ('Lead', 'db', 'Lead db'), ('Chromium', 'db', 'Chromium db')]:
    tr = trait(metal, col)
    tips = [n for n in names if n in tr]
    ii = [idx_of[n] for n in tips]
    y = np.array([tr[n] for n in tips]); y = (y - y.mean()) / y.std()
    Ks = K[np.ix_(ii, ii)]
    h, lo, hi, dll = fit(y, Ks)
    p, stat = perm_p(y, Ks, h, n=499)
    out.append(dict(trait=lab, n=len(tips), h2=round(float(h), 3), ci_lo=round(float(lo), 3), ci_hi=round(float(hi), 3), perm_p=round(float(p), 4)))
    print(lab, 'n', len(tips), 'h2 %.2f (%.2f-%.2f) perm p %.4f' % (h, lo, hi, p), flush=True)
json.dump(out, open(WDX + '/induction/heritability.json', 'w'), indent=1)
