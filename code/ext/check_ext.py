"""Spot checks for the numerical extensions (NumPy, SciPy). Run inside ext/.
1. The u<1 search code reproduces the certified u = 1 example and finds one crossing there.
2. Three u < 1 settings have at most one sign change.
3. The extra-bridge frequency at lambda = 0.8 is near beta/2 for a small sample of p."""
import math, random, sys
sys.path.insert(0, '.')
from search import case
import density
c = case(0.6, 0.25, 1.0 - 1e-12, 2)
assert abs(c['EHc'] - 1.704228) < 2e-6 and abs(c['EHu'] - 1.750846) < 2e-6 and c['t_changes'] == 1, c
for lam, p, u, d in [(0.6, 0.2, 0.3, 1), (0.8, 0.1, 0.73, 3), (0.4, 0.3, 0.37, 2)]:
    r = case(lam, p, u, d)
    assert r['t_changes'] <= 1 and r['j_changes'] <= 1, r
    print('u<1 case', (lam, p, u, d), 'sign changes', r['t_changes'], 'first/last', r['first'], r['last'])
random.seed(1)
lam = 0.8; beta = 1 - 1 / (1 + lam) ** 2
hits = [density.trial(lam, random.uniform(0.005, 0.01)) for _ in range(400)]
f = sum(hits) / len(hits)
print(f'extra-bridge frequency {f:.3f} against beta/2 = {beta/2:.4f} (400 draws)')
assert abs(f - beta / 2) < 0.08
print('PASS: extension spot checks')
