"""Exhaustively compare the two within-type rank laws to all edge subsets."""
from fractions import Fraction as F
from itertools import product
for m in range(11):
    for p in (F(1,1000),F(1,100),F(1,2)):
        oldest=[F(0)]*(m+1)
        uniform=oldest.copy()
        for bits in product((0,1),repeat=m):
            indices=[j for j,bit in enumerate(bits) if bit]
            k=len(indices)
            w=p**k*(1-p)**(m-k)
            if k:
                oldest[indices[0]]+=w
                for j in indices:
                    uniform[j]+=w/k
            else:
                oldest[-1]+=w
                uniform[-1]+=w
        tail=(1-p)**m
        assert oldest==[p*(1-p)**j for j in range(m)]+[tail]
        assert uniform==[(1-tail)/m for j in range(m)]+[tail]
print('PASS: both rules for all sizes 0–10 and three edge probabilities')
