"""Finite comparison of mean pool sizes. Standard library, integer outward rounding.
Each pair of integers encloses a nonnegative value in units 2**(-256).
All parameters are exact. Never use binary floating point to certify signs.
"""
from fractions import Fraction as F
from math import isqrt,log1p,ceil
import csv,sys
S=1<<256
def up(n,d): return (n+d-1)//d
class I:
    def __init__(self,x=0,hi=None):
        if hi is not None:
            self.lo,self.hi=x,hi
        elif isinstance(x,I): self.lo,self.hi=x.lo,x.hi
        else:
            x=F(x)
            self.lo,self.hi=x.numerator*S//x.denominator,up(x.numerator*S,x.denominator)
        assert 0<=self.lo<=self.hi
    def __add__(x,y):
        y=I(y)
        return I(x.lo+y.lo,x.hi+y.hi)
    __radd__=__add__
    def __sub__(x,y):
        y=I(y)
        return I(max(0,x.lo-y.hi),x.hi-y.lo)
    def __rsub__(x,y):return I(y)-x
    def __mul__(x,y):
        y=I(y)
        return I(x.lo*y.lo//S,up(x.hi*y.hi,S))
    __rmul__=__mul__
    def __truediv__(x,y):
        y=I(y)
        assert y.lo>0
        return I(x.lo*S//y.hi,up(x.hi*S,y.lo))
    def sqrt(x):return I(isqrt(x.lo*S),isqrt(x.hi*S)+1)
    def __pow__(x,n):
        assert n>=0
        z=I(1)
        for _ in range(n):z=z*x
        return z
def series(q,a):
    s=I(0)
    y,t=q,a
    for k in range(1,20000):
        s=s+t/(1-y)
        y,t=y*q,t*a
        rem=t/(1-y)/(1-a)
        if rem.hi < S//10**24:return I(s.lo,s.hi+rem.hi)
    raise ValueError("tail too large")
def proxy(q,l):
    # after j, all successive probability ratios are bounded by rho_j
    w=z=I(1)
    y=I(1)
    s=I(0)
    for j in range(100000):
        rho=l*y*y/(1-y*q)/(1-l*y*q)
        if rho.hi<S:
            tail=w*rho/(1-rho)
            first=tail*(j+I(1)/(1-rho))
            if first.hi*10**25<z.lo:
                return I((s/(z+tail)).lo,((s+first)/z).hi)
        w=w*rho
        z=z+w
        y=y*q
        s=s+(j+1)*w
    raise ValueError('proxy tail')
def easy_bound(l,q,r,J,M):
    # v_e=E[q^H 1{E=e}]. v_e<=C_e, and v_e<=C_e E[r^N] for e>=1.
    C=y=I(1)
    mass,tail=I(0),I(0)
    for e in range(1,101):
        C=C*(1-l)*y/(1-r*y)/(1-(1-l)*r*y)
        y=y*r
        mass=mass+C*e*e
        if e>J:tail=tail+C
    rr=(1-l)*y/(1-r*y)/(1-(1-l)*r*y)
    rho=rr*4
    assert rho.hi<S
    tail=tail+C*rr/(1-rr)
    mass=mass+10000*C*rho/(1-rho)
    K=1+l/q
    delta=(K*tail).sqrt()
    # bound P(H=i) recursively from i=M-1 downwards
    prob=I(1)
    moment=r**M
    Q=[I(1)];R=[I(1)]
    for _ in range(M):
        Q.append(Q[-1]*q);R.append(R[-1]*r)
    qJ=q**J
    for i in reversed(range(M)):
        prob=delta+(1-Q[i+1])/(l*Q[i]*Q[i]*qJ)*prob
        moment=moment+R[i]*prob
    return (K*mass*I(0,min(S,moment.hi))).sqrt()
def dec(i,high=False,digits=10):
    k=10**digits
    n=up(i*k,S) if high else i*k//S
    return f"{n//k}.{n%k:0{digits}d}"
def certify(B,L="1/2",U="1/2",J=20):
    l,q,r=I(L),I(F(B-1,B)),1-I(U)
    M=14 if B==50 else max(1,int(.24*B))
    if B==50: J=7
    bound=easy_bound(l,q,r,J,M)
    u=proxy(q,l)
    # log and float select candidates only
    centre=ceil(log1p(float(F(L)))/-log1p(-1/B))
    for d in range(max(2,centre-1),centre+4):
        below=series(q,l*q**(d-1))
        a,b=l*q**d,(1-l)*r**d
        above=series(q,a/(1-b))+series(r,b/(1-a))
        if below.lo>u.hi+bound.hi and above.hi<u.lo:
            hard=above.hi < (u-l*bound).lo
            return [L,U,B,J,M,d,dec(below.lo),dec(u.lo),dec(u.hi+bound.hi,True),
                    dec(above.hi,True),dec(bound.hi,True,16),hard]
    return [L,U,B,J,M,'unresolved',None,dec(u.lo),dec(u.hi+bound.hi,True),None,dec(bound.hi,True,16),None]
if __name__=='__main__':
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('lambda,u,inverse_p,J,M,first_d,Chain_smaller_d_lower,Unpaired_lower,Unpaired_upper,Chain_at_or_above_d_upper,easy_count_upper,also_H'.split(','))
    for B in (50,100,200,500,1000,2000):
        out.writerow(certify(B))
