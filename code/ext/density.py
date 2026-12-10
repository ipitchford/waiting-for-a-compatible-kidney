"""Frequency with which one extra bridge is needed (u = 1, common longest-waiting priority).
For p uniform on (eps/2, eps): take the first d at which Chain's mean hard wait is no larger than
Unpaired's; record whether that d has a crossing (tau < q^d < w, Theorem 10 case 3).
Prediction (Corollary): frequency -> beta/2 = lambda(2+lambda)/(2(1+lambda)^2). Floating point, diagnostic."""
import math, sys

def unpaired(lam, p, K=None):
    """Stationary Unpaired law at u=1 in log space (weights overflow double precision for small p)."""
    q = 1 - p
    K = K or int(60 / p)
    lw = [0.0, math.log(lam * (1 + (1 - lam) * q) / (p * (1 - lam * q)))]
    for j in range(2, K):
        lw.append(lw[-1] + math.log(lam) + (2 * j - 2) * math.log(q) - math.log((1 - q**j) * (1 - lam * q**j)))
        if lw[-1] < max(lw) - 800: break
    m = max(lw + [math.log(1 - lam)])
    w = [math.exp(x - m) for x in lw]
    Z = sum(w) + (1 - lam) * math.exp(-m)
    e = (1 - lam) * math.exp(-m) / Z
    EH = sum(h * x for h, x in enumerate(w)) / Z
    W = (1 - p * e) / (1 + lam)
    BU = 1 - p * (lam * W + e)
    return EH, W, BU

def chain_mean(lam, p, d):
    q = 1 - p; a = lam * q**d
    s, k, t = 0.0, 1, a
    while t > 1e-18 * max(s, 1e-300) or k < 5:
        s += t / (1 - q**k); k += 1; t *= a
    return s

def trial(lam, p):
    q = 1 - p
    EH, W, BU = unpaired(lam, p)
    tau = BU / (1 + (lam / q) * BU)
    d = max(1, int(math.log(1 + lam) / p) - 5)
    while chain_mean(lam, p, d) > EH: d += 1
    return tau < q**d < W

if __name__ == '__main__':
    import random
    random.seed(20261210)
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
    for lam in (0.5, 0.8):
        beta = 1 - (1 + lam) ** -2
        for eps in (0.01, 0.0025, 0.001):
            hits = sum(trial(lam, random.uniform(eps / 2, eps)) for _ in range(n))
            print(f'lambda={lam} p in ({eps/2:g},{eps:g}) n={n} frequency={hits/n:.3f} beta/2={beta/2:.4f}', flush=True)
