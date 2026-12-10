"""Deadline survival of a tagged hard arrival, Chain vs Unpaired, longest-waiting priority,
general easy compatibility u (p <= u <= 1). Floating-point exploration tool (not a certificate).

D_C(j): tag misses d bridges (q^d); reference Chain on (younger hard Y, all easy E) from (0, E0),
E0 ~ stationary easy law; every donor decision that serves a younger hard, an easy patient, or
ends a chain needs an independent tag miss (factor q).
D_U(j): pre-arrival stationary (H,E); entry needs miss q^(H+E); tag's donor serves an older hard
w.p. 1-q^H; afterwards O -> O-1 w.p. 1-q^O, else factor q.
"""
import numpy as np, math, sys

def easy_law(lam, p, u, d, emax):
    q, r = 1 - p, 1 - u
    a, b = lam * q**d, (1 - lam) * r**d
    th = b / (1 - a)
    w = np.zeros(emax + 1); w[0] = 1.0
    for j in range(1, emax + 1):
        w[j] = w[j - 1] * th / (1 - r**j) if r > 0 else 0.0
    return w / w.sum()

def chain_D(lam, p, u, d, J, ymax, emax):
    q, r = 1 - p, 1 - u
    a, b = lam * q**d, (1 - lam) * r**d
    g = 1 - a - b
    M = np.zeros((ymax + 1, emax + 1))
    M[0, :] = easy_law(lam, p, u, d, emax) * q**d
    qy = q ** np.arange(ymax + 1); re = r ** np.arange(emax + 1)
    out = [M.sum()]
    for _ in range(J):
        N = np.zeros_like(M)
        N[1:, :] += a * M[:-1, :]; N[-1, :] += a * M[-1, :]     # (overflow kept at cap; checked small)
        N[:, 1:] += b * M[:, :-1]; N[:, -1] += b * M[:, -1]
        T = g * M.copy()
        # sweep by decreasing y+e: from (y,e): stop q*qy*re ; ->(y-1,e) q(1-qy) ; ->(y,e-1) q*qy*(1-re)
        for s in range(ymax + emax, -1, -1):
            ys = np.arange(max(0, s - emax), min(ymax, s) + 1); es = s - ys
            m = T[ys, es]
            if not m.any(): continue
            N[ys, es] += q * qy[ys] * re[es] * m
            k = ys > 0
            T[ys[k] - 1, es[k]] += q * (1 - qy[ys[k]]) * m[k]
            k2 = es > 0
            T[ys[k2], es[k2] - 1] += q * qy[ys[k2]] * (1 - re[es[k2]]) * m[k2]
        M = N
        out.append(M.sum())
    return np.array(out), M[-1, :].sum() + M[:, -1].sum()

def unpaired_stationary(lam, p, u, hmax, emax, iters=200000, tol=1e-15):
    q, r = 1 - p, 1 - u
    P = np.zeros((hmax + 1, emax + 1)); P[0, 0] = 1.0
    H = np.arange(hmax + 1)[:, None]; E = np.arange(emax + 1)[None, :]
    N = H + E
    jh, je = lam * q**N, (1 - lam) * r**N
    j0 = 1 - jh - je
    sh = 1 - q**H; se = q**H * (1 - r**E); s0 = q**H * r**E
    sh = np.broadcast_to(sh, P.shape); se = np.broadcast_to(se, P.shape)
    for it in range(iters):
        Q = np.zeros_like(P)
        for (jw, dh_j, de_j) in ((jh, 1, 0), (je, 0, 1), (j0, 0, 0)):
            for (sw, dh_s, de_s) in ((sh, -1, 0), (se, 0, -1), (s0, 0, 0)):
                w = P * jw * sw
                dh, de = dh_j + dh_s, de_j + de_s
                hs = np.clip(np.arange(hmax + 1) + dh, 0, hmax); es = np.clip(np.arange(emax + 1) + de, 0, emax)
                np.add.at(Q, (hs[:, None], es[None, :]), w)
        diff = np.abs(Q - P).sum(); P = Q
        if diff < tol: break
    return P / P.sum(), it, diff

def unpaired_D(lam, p, u, J, hmax, emax, P=None):
    q = 1 - p
    if P is None: P, _, _ = unpaired_stationary(lam, p, u, hmax, emax)
    H = np.arange(hmax + 1); E = np.arange(emax + 1)
    # entry weight q^(H+E); then I ~ Bern(1-q^H): O0 = H - I
    v = np.zeros(hmax + 1)
    pe = P * q ** (H[:, None] + E[None, :])
    ph = pe.sum(axis=1)
    v += ph * q**H            # I=0
    v[:-1] += ph[1:] * (1 - q**H[1:])   # I=1 -> O0=H-1
    out = [v.sum()]
    for _ in range(J):
        nv = v * q * q**H
        nv[:-1] += v[1:] * (1 - q**H[1:])
        v = nv; out.append(v.sum())
    return np.array(out), P

def mix(D, t, p):
    m = t / p
    j = np.arange(len(D))
    logw = -m + j * math.log(m) - np.array([math.lgamma(k + 1) for k in j]) if m > 0 else None
    if m == 0: return D[0]
    return float(np.sum(D * np.exp(logw)))

if __name__ == '__main__':
    lam, p, u, d = map(float, sys.argv[1:5]); d = int(d)
    J = 400
    Dc, ov = chain_D(lam, p, u, d, J, 80, 80)
    Du, P = unpaired_D(lam, p, u, J, 80, 80)
    print('chain overflow mass', ov)
    print('EH_C via sum', lam * Dc.sum(), ' EH_U', (P.sum(axis=1) * np.arange(81)).sum(), 'via sum', lam * Du.sum())
    for t in (0, 0.5, 1, 1.39019822, 2, 4):
        print(t, mix(Dc, t, p) - mix(Du, t, p))
