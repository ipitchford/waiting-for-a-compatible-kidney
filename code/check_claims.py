"""Cross-check headline quantities against recomputed tables. Standard library only.
Rational interval arithmetic for finite enclosures. Other display tests below use
floating point or rounding and are regression tests, not proof certificates.
"""
from fractions import Fraction as F
from pathlib import Path
from math import log, exp
from csv import DictReader
from finite.certify import certify, S
if not __debug__: raise RuntimeError('Assertions required')
root=Path(__file__).resolve().parent

def table(name):
    with (root/name).open() as f:
        return list(DictReader(f))

def row(rows,**criteria):
    results=[r for r in rows if all(r[k]==v for k,v in criteria.items())]
    assert len(results)==1,criteria
    return results[0]

def enclose(r,k):
    return F(r[k+'_lower']),F(r[k+'_upper'])
def ratio(x,y,L,U):
    assert y[0]>0 and x[0]>0
    assert F(L) < x[0]/y[1] <= x[1]/y[0] < F(U)

bounds=table('finite/bounds.csv')
rare,perfect=[row(bounds,p='1/50',d='1',u=u) for u in ('1/10','1')]
ratio(enclose(rare,'EH'),enclose(perfect,'EH'),'1.0798','1.0799')
ratio(enclose(rare,'VarH'),enclose(perfect,'VarH'),'3.834','3.835')
def total(r):
    return tuple(x+y for x,y in zip(enclose(r,'EH'),enclose(r,'EE')))
ratio(total(rare),total(perfect),'1.504','1.505')
print("PASS: limits on the finite hard count ratio, variance ratio and overall wait ratio.")
for lam,p,u,lo,hi in [('3/5','1/5','3/10','4.06381539589','4.06381539591'),
                      ('1/2','1/100','1/2','68.50753861144','68.50753861146')]:
    q=certify(F(lam),F(p),F(u),1,9)
    assert F(lo)<F(q['low'],S)<=F(q['high'],S)<F(hi)
    print(f'Chain H at {lam}, {p}, {u}, 1 inside [{lo}, {hi}]')
bridges=table('bridges/thresholds.csv')
assert [int(t['first_d']) for t in bridges]==[21,41,82,203,406,812]
for t in bridges:
    assert F(t['Chain_smaller_d_lower'])>F(t['Unpaired_upper'])>=F(t['Unpaired_lower'])>F(t['Chain_at_or_above_d_upper'])
    assert t['also_H']=='True'
case=row(bridges,inverse_p='100')
enclose_text=(case['Unpaired_lower'],case['Unpaired_upper'])
print('Unpaired N at 1/2, 1/100, 1/2 inside',enclose_text)
assert F(enclose_text[0])>F('40.4548') and F(enclose_text[1])<F('40.4608')
def cross(t): return 2/(1+exp(t)) - 2*exp(-t/(3*log(1.5)))/3
assert cross(6.16367116)>0>cross(6.16367118)
assert round(log(2)/log(1.5),5)==1.70951
print('PASS: six bridge decisions, reference ratio and analytic crossing.')
ties=table('tiescheck/summary.csv')
def risk(rule,deadline):
    return 100000*float(row(ties,hard_share='0.5',p_H='0.001',metric='S'+str(deadline),policy=rule)['estimate'])
a,b,c='Chain_oldest','Unpaired_uniform','Unpaired_oldest'
assert risk(a,5)>risk(b,5) and risk(a,8)<risk(b,8)
assert [round(risk(r,8),2) for r in (a,b,c)]==[66.78,92.06,33.50]
assert round(risk(a,8)-risk(b,8),2)==-25.28
assert sum(int(r['cohort_H']) for r in table('simcheck/summary.csv'))==340807361
assert sum(int(r['cohort']) for r in ties if r['policy']==a and r['metric']=='H')==187194864
print('PASS: wait risks at times 5 and 8, cohort denominators.')
sg=table('graphcheck/signs.csv')
def joint(variant,cohort):
    r=row(sg,variant=variant,family='all',cohort=cohort,comparator='uniform')
    return int(r['mean+_excess-']),int(r['streams'])
assert joint('main','all')==(35317,35840) and joint('main','hard')==(19396,35840) and joint('main','equal')==(29990,35840)
assert [joint(v,'hard')[0] for v in ('cut90','cut99','one_donor')]==[3028,1338,2190]
assert [joint(v,'all')[0] for v in ('cut90','cut99','one_donor')]==[4404,4441,4398]
r=row(sg,variant='main',family='all',cohort='hard',comparator='uniform')
assert (int(r['excess_down']),int(r['excess_same']),int(r['excess_up']))==(21844,8367,5629)
r=row(sg,variant='control',family='all',cohort='all',comparator='uniform')
assert (int(r['excess_down']),int(r['excess_same']),int(r['excess_up']))==(3271,1209,0)
print('PASS: graph replay sign frequencies, sensitivity designs and independent-edge control.')
