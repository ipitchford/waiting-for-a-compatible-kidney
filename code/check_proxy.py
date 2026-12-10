"""Additional mode-centred proxy check, optional. Requires mpmath.
Run from the directory containing this script and bridges/thresholds.csv.
The arithmetic here is high precision, not certified. The easy upper bound
is taken from the supplied interval certificate and not independently proved
by the numerical check. The two final columns must both be positive.
"""
from pathlib import Path
from mpmath import mp as m
from csv import DictReader
m.dps=85
def M(q,z):
 s=0
 for i in range(1,2000):
  y=z**i/(1-q**i);s+=y
  if y<m.mpf('1e-77'): return s
 raise ValueError
print('inverse_p first_d proxy_mean lower_margin upper_H_margin')
for row in DictReader((Path(__file__).resolve().parent/'bridges/thresholds.csv').open()):
 B=int(row['inverse_p']);d=int(row['first_d'])
 q=1-m.mpf(1)/B
 phi=lambda i: q**(2*i)/(1-q**(i+1))/(2-q**(i+1))
 i=int(m.log(m.mpf(2)/3)/m.log(q));p=m.mpf(1)
 W={i:p}
 for k in range(i-1,-1,-1): W[k]=W[k+1]/phi(k)
 k=i
 while W[k]>m.mpf('1e-75'):
  W[k+1]=W[k]*phi(k)
  k+=1
 I=m.fsum(k*v for k,v in W.items())/m.fsum(W.values())
 eb=m.mpf(row['easy_count_upper'])
 a=q**d/2;b=m.power(2,-d-1)
 low=M(q,a/q)
 hi=M(q,a/(1-b))+M(m.mpf(1)/2,b/(1-a))
 assert m.mpf(row['Unpaired_lower'])<I<m.mpf(row['Unpaired_upper'])
 assert m.mpf(row['Chain_smaller_d_lower'])<=low and hi<=m.mpf(row['Chain_at_or_above_d_upper'])
 assert low>I+eb and hi<I-eb/2
 print(B,d,m.nstr(I,18),m.nstr(low-I-eb,10),m.nstr(I-eb/2-hi,10))
