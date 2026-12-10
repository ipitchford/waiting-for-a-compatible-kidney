"""Calculate run-clustered SEs for marginal and paired contrasts."""
import csv
import math
from pathlib import Path
from statistics import variance
base=Path(__file__).resolve().parent
T=(1,3,5,8,10,12)
laws=('Chain_oldest','Chain_uniform','Unpaired_oldest','Unpaired_uniform')
targets=('zero','p_mean_W',*(f'S{t}' for t in T))
def estimand(rows):
    n=sum(r['cohort'] for r in rows)
    B=rows[0]['B']
    a=rows[0]['lambda']
    H=sum(r['H'] for r in rows)/len(rows)
    pW=sum(r['scaled_wait_sum'] for r in rows)/n
    return dict(H=H,E=sum(r['E'] for r in rows)/len(rows),
                half_diff_H=sum(r['half_diff_H'] for r in rows)/len(rows),
                zero=sum(r['zero'] for r in rows)/n,p_mean_W=pW,
                Little_residual=pW-H/(a*B),
                **{f'S{t}':sum(r[f'above_{t}'] for r in rows)/n for t in T})
def target(a,law,k):
    c=law.startswith('Chain')
    mass=-math.log1p(-a) if c else math.log1p(a)
    initial=1 if c else 1/(1+a)
    if k=='zero': return 1-initial
    if k=='p_mean_W': return mass/a
    if k.startswith('S'):
        t=int(k[1:])
        if law.endswith('uniform'): return initial*math.exp(-t*initial*a/mass)
        return 1/(a+(1-a if c else 1)*math.exp(t))
    return ''
def jack(A):
    R=len(A)
    return (R-1)*math.sqrt(variance(A)/R)
def table(records,name):
    with open(base/name,'w') as f:
        writer=csv.DictWriter(f,records[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)

with open(base/'raw.csv') as f:
    rr=[{k:v if k in ('rule','mechanism') else float(v) for k,v in r.items()} for r in csv.DictReader(f)]
for r in rr:
    assert r['cohort']==r['resolved']
    assert r['cohort']-r['zero']>=r['above_1']
    assert all(r[f'above_{i}']>=r[f'above_{j}'] for i,j in zip(T,T[1:]))
summary=[]; comparisons=[]
for a,B in sorted(set((r['lambda'],r['B']) for r in rr)):
    groups={law:[r for r in rr if r['lambda']==a and r['B']==B and r['mechanism']+'_'+r['rule']==law] for law in laws}
    R=len(groups[laws[0]])
    assert all(len(x)==R for x in groups.values())
    for q in zip(*groups.values()):
        assert len(set(x['seed'] for x in q))==len(set(x['cohort'] for x in q))==1
        for x,y in (q[:2],q[2:]):
            for field in ['H','E','zero','half_diff_H']:
                assert x[field]==y[field]
    header=dict(hard_share=a,p_H=1/B,runs=R,cohort=int(sum(r['cohort'] for r in groups[laws[0]])))
    obs={}; los={}
    for law,subset in groups.items():
        obs[law]=estimand(subset)
        los[law]=[estimand(subset[:i]+subset[i+1:]) for i in range(R)]
        for k,v in obs[law].items():
            se=jack([w[k] for w in los[law]])
            summary.append(dict(**header,policy=law,metric=k,estimate=v,se=se,limiting_value=target(a,law,k)))
    for left,right in [(laws[0],laws[3]),(laws[0],laws[1]),(laws[2],laws[3]),(laws[0],laws[2]),(laws[1],laws[3])]:
        for k in targets:
            delta=obs[left][k]-obs[right][k]
            se=jack([x[k]-y[k] for x,y in zip(los[left],los[right])])
            ref=target(a,left,k)-target(a,right,k)
            comparisons.append(dict(**header,first=left,second=right,metric=k,difference=delta,paired_se=se,limiting_difference=ref))
            if left==laws[0] and right==laws[3]:
                print(a,1/B,k,*(f'{x:.8g}' for x in (obs[left][k],obs[right][k],delta,se,ref)))
table(summary,'summary.csv')
table(comparisons,'differences.csv')
for key in ['Little_residual','half_diff_H']:
    print(key,max(abs(r['estimate']/r['se']) for r in summary if r['metric']==key))
