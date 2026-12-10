"""Targeted search: at u<1, tune p so that the entry risks tie (q^d = w_u = E q^{N_U}).
If just after the tie Chain is better (D_C(1) < D_U(1)) while the ultimate tail favours Unpaired,
a small perturbation of p making Chain's entry risk higher gives the pattern +,-,+ (two crossings).
At u=1 Theorem 10 case 1 rules this out. Diagnostic floating point."""
import numpy as np, math, sys, json, itertools
sys.path.insert(0, '.')
from ucross import chain_D, easy_law
from search import unpaired_stationary, unpaired_D, case

def w_u(lam, p, u, cap, ecap):
    q = 1 - p
    P = unpaired_stationary(lam, p, u, cap, ecap)
    H = np.arange(P.shape[0])[:, None]; E = np.arange(P.shape[1])[None, :]
    return float((P * q ** (H + E)).sum()), P

def entry_gap(lam, p, ur, d):
    u = p + ur * (1 - p); q = 1 - p
    cap = int(min(120, math.ceil(12 / p))); el = easy_law(lam, p, u, d, 400)
    ecap = int(min(60, max(10, np.searchsorted(np.cumsum(el), 1 - 1e-16) + 5)))
    w, P = w_u(lam, p, u, cap, ecap)
    return q**d - w

if __name__ == '__main__':
    out = open(sys.argv[1], 'w')
    for lam, ur, d in itertools.product([0.2, 0.4, 0.6, 0.8, 0.9], [0.0, 0.05, 0.2, 0.5, 0.8], range(1, 7)):
        if ur == 0 and d == 1: continue
        lo, hi = 0.02, 0.95
        glo, ghi = entry_gap(lam, lo, ur, d), entry_gap(lam, hi, ur, d)
        if glo * ghi > 0:
            out.write(json.dumps(dict(lam=lam, ur=ur, d=d, note='no tie', glo=glo, ghi=ghi)) + '\n'); continue
        for _ in range(25):
            m = (lo + hi) / 2; gm = entry_gap(lam, m, ur, d)
            if gm * glo > 0: lo, glo = m, gm
            else: hi = m
        p0 = (lo + hi) / 2
        res = dict(lam=lam, ur=ur, d=d, p=p0)
        for eps in (-1e-3, 1e-3):
            c = case(lam, p0 * (1 + eps), p0 * (1 + eps) + ur * (1 - p0 * (1 + eps)), d)
            res['eps%+g' % eps] = (c['t_changes'], c['first'], c['last'], c['j_changes'])
        out.write(json.dumps(res) + '\n'); out.flush()
        if any(v[0] > 1 for k, v in res.items() if k.startswith('eps')): print('MULTI', res, flush=True)
    print('done')
