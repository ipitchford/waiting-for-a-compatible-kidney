"""Search for two or more sign changes of S_C(t)-S_U(t) at imperfect easy compatibility (u<1),
common longest-waiting priority. Floating point; diagnostic only."""
import numpy as np, math, sys, itertools, json
import scipy.sparse as sp, scipy.sparse.linalg as spl
sys.path.insert(0, '.')
from ucross import chain_D, easy_law

def unpaired_stationary(lam, p, u, hmax, emax):
    q, r = 1 - p, 1 - u
    S = (hmax + 1) * (emax + 1)
    idx = lambda h, e: h * (emax + 1) + e
    rows, cols, vals = [], [], []
    for h in range(hmax + 1):
        for e in range(emax + 1):
            n = h + e
            J = ((lam * q**n, 1, 0), ((1 - lam) * r**n, 0, 1), (1 - lam * q**n - (1 - lam) * r**n, 0, 0))
            Sv = ((1 - q**h, -1, 0), (q**h * (1 - r**e), 0, -1), (q**h * r**e, 0, 0))
            for (jw, a1, b1) in J:
                for (sw, a2, b2) in Sv:
                    w = jw * sw
                    if w <= 0: continue
                    h2 = min(max(h + a1 + a2, 0), hmax); e2 = min(max(e + b1 + b2, 0), emax)
                    rows.append(idx(h, e)); cols.append(idx(h2, e2)); vals.append(w)
    P = sp.csr_matrix((vals, (rows, cols)), shape=(S, S))
    A = (P.T - sp.identity(S)).tolil()
    A[0, :] = 1.0
    rhs = np.zeros(S); rhs[0] = 1.0
    pi = spl.spsolve(A.tocsc(), rhs)
    pi = np.maximum(pi, 0); pi /= pi.sum()
    return pi.reshape(hmax + 1, emax + 1)

def unpaired_D(lam, p, P, J):
    q = 1 - p
    hmax, emax = P.shape[0] - 1, P.shape[1] - 1
    H = np.arange(hmax + 1); E = np.arange(emax + 1)
    ph = (P * q ** (H[:, None] + E[None, :])).sum(axis=1)
    v = ph * q**H
    v[:-1] += ph[1:] * (1 - q**H[1:])
    out = [v.sum()]
    for _ in range(J):
        nv = v * q * q**H
        nv[:-1] += v[1:] * (1 - q**H[1:])
        v = nv; out.append(v.sum())
    return np.array(out)

def survival(D, ts, p):
    j = np.arange(len(D)); lf = np.array([math.lgamma(k + 1) for k in j])
    res = []
    for t in ts:
        m = t / p
        if m == 0: res.append(D[0]); continue
        res.append(float(np.sum(D * np.exp(-m + j * math.log(m) - lf))))
    return np.array(res)

def signs(x, tol):
    s = [int(np.sign(v)) for v in x if abs(v) > tol]
    ch = sum(1 for a, b in zip(s, s[1:]) if a != b)
    return ch, (s[0] if s else 0), (s[-1] if s else 0)

def case(lam, p, u, d, J=None):
    q = 1 - p
    J = J or int(math.ceil(40 / p))
    cap = int(min(140, math.ceil(14 / p)))
    # easy cap: where stationary chain easy law tail is negligible
    el = easy_law(lam, p, u, d, 400)
    ecap = int(min(140, max(10, np.searchsorted(np.cumsum(el), 1 - 1e-16) + 5)))
    Dc, ov = chain_D(lam, p, u, d, J, cap, ecap)
    P = unpaired_stationary(lam, p, u, cap, min(ecap, 60))
    bnd = P[-1, :].sum() + P[:, -1].sum()
    Du = unpaired_D(lam, p, P, J)
    dd = Dc - Du
    ts = np.linspace(0, p * J * 0.75, 600)
    S = survival(Dc, ts, p) - survival(Du, ts, p)
    scale = max(abs(dd).max(), 1e-300)
    chj = signs(dd, 1e-12 * scale)
    cht = signs(S, 1e-12 * max(abs(S).max(), 1e-300))
    tailratio = Dc[-1] / Du[-1]
    return dict(lam=lam, p=p, u=u, d=d, j_changes=chj[0], t_changes=cht[0], first=cht[1], last=cht[2],
                tailratio=tailratio, EHc=lam * Dc.sum(), EHu=lam * Du.sum(), ov=float(ov), bnd=float(bnd))

if __name__ == '__main__':
    lams = [0.2, 0.4, 0.5, 0.6, 0.8]
    ps = [0.1, 0.2, 0.3, 0.5]
    us_rel = [0.0, 0.1, 0.3, 0.6, 0.9, 0.97, 0.995]
    out = open(sys.argv[1], 'w')
    for lam, p in itertools.product(lams, ps):
        for ur in us_rel:
            u = p + ur * (1 - p)
            if u >= 1: continue
            for d in range(1, int(min(25, 3 * math.log(1 + lam) / p + 4))):
                if u == p and d == 1: continue
                c = case(lam, p, u, d)
                out.write(json.dumps(c) + '\n'); out.flush()
                if c['t_changes'] > 1 or c['j_changes'] > 1:
                    print('MULTI', c, flush=True)
    print('done')
