"""Post-analysis sensitivity. Average the eight outcomes within each graph before comparing."""
import csv
from fractions import Fraction
from collections import Counter
if not __debug__:raise RuntimeError("Enable assertions")
import runs_io
reader=runs_io.reader()
next(reader)
total=Counter()
for i in range(4480):
    block=[list(map(int,next(reader))) for _ in range(36)]
    for j in range(24):assert block[j][:4]==[i,j//3,0,j%3]
    for c,cohort in enumerate(['all','hard','equal']):
        d=4+7*c
        assert len({a[d] for a in block[:24]})==1
        gaps=[];excess=[]
        for j in range(0,24,3):
            a,b=block[j:j+2]
            gaps.append(Fraction(a[d+2],a[d+1])-Fraction(b[d+2],b[d+1]))
            excess.append(a[d+4]-b[d+4])  # common denominator 4*N*n
        total[cohort,'mean']+=sum(gaps)>0 and sum(excess)<0
        total[cohort,'every']+=all(x>0 and y<0 for x,y in zip(gaps,excess))
assert next(reader,None) is None
for name,avg,every in [('all',4478,4120),('hard',3832,210),('equal',4235,1873)]:
    assert total[name,'mean']==avg and total[name,'every']==every
    print(name,'of 4480 files, joint signs for arm averages:',avg,'and in all eight pairs:',every)
