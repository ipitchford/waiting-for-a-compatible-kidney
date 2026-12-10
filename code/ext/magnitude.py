"""Size of the same-priority reversal at a small hard compatibility (u = 1), double precision.
Two truncation caps are compared; Poisson mixing in log space. Diagnostic illustration."""
import sys, math, numpy as np
sys.path.insert(0, '.')
from ucross import chain_D
from search import unpaired_stationary, unpaired_D, survival

def run(lam, p, d, cap, J):
    Dc, ov = chain_D(lam, p, 1.0, d, J, cap, 2)
    P = unpaired_stationary(lam, p, 1.0, cap, 2)
    Du = unpaired_D(lam, p, P, J)
    return Dc, Du, ov

lam, p = 0.8, 0.01
for d in (59, 60):
    res = []
    for cap in (400, 500):
        Dc, Du, ov = run(lam, p, d, cap, 4500)
        ts = np.linspace(0, 30, 3001)
        dS = survival(Dc, ts, p) - survival(Du, ts, p)
        res.append(dS)
        print(f'd={d} cap={cap} EH_C={lam*Dc.sum():.6f} EH_U={lam*Du.sum():.6f} overflow={ov:.1e}')
    dS = res[1]
    print(f'  max cap difference {abs(res[0]-res[1]).max():.2e}')
    i, k = dS.argmin(), dS.argmax()
    print(f'  min dS*1e5 = {dS[i]*1e5:.2f} at t={ts[i]:.2f}; max dS*1e5 = {dS[k]*1e5:.2f} at t={ts[k]:.2f}')
    s = np.sign(dS[np.abs(dS) > 1e-13]); print('  sign changes on grid:', int((s[1:] != s[:-1]).sum()))
    if (s[1:] != s[:-1]).any():
        j = np.where(np.sign(dS[:-1]) != np.sign(dS[1:]))[0][0]; print('  crossing near t =', ts[j])
