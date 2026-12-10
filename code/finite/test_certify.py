"""Independent rational checks. No floating-point or third-party packages."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import csv
import certify as c

def f(h,k,q):
    return prod((1-q**i for i in range(h-k+1,h+1)), start=F(1)) if h>=k else F(0)

def run(h,j,q):
    return q**j*prod((1-q**i for i in range(j+1,h+1)), start=F(1))

def identities():
    for q in (F(1,3), F(37,40)):
        for h in range(11):
            assert sum(run(h,j,q) for j in range(h+1)) == 1
            mean = square = offset = F(0)
            for k in range(1,13):
                z = q**k
                assert f(h+1,k,q)==z*f(h,k,q)+(1-z)*f(h,k-1,q)
                assert sum(run(h,j,q)*f(j,k,q) for j in range(h+1))==z*f(h,k,q)
                mean += f(h,k,q)/(1-z)
                square += (1+2*offset)*f(h,k,q)/(1-z)
                offset += 1/(1-z)
            assert mean==h and square==h*h

def check_residual():
    q,r,l=F(4,5),F(1,3),F(2,7)
    a,b=l*q,(1-l)*r
    g=1-a-b
    S=c.S
    L,R,U=c.initial(b,1-a,r,c.down(F(1,100)))
    for k in range(1,7):
        z=q**k
        old=L
        pars=a,b,g
        lo=list(map(c.down,pars))
        hi=list(map(c.up,pars))
        Z=c.down(z),c.up(z)
        L=c.subsolve(old,R,U,*lo,*Z)
        for values in (L, L[:1]+[0]*(len(L)-1), old):
            res=c.residual(values,old,R,U,*lo,*hi,*Z)
            # Direct evaluation of every dense transition, including the missing level.
            exact = b*values[-1]
            for j,x in enumerate(values):
                rhs=a*(1-z)*old[j]+a*z*x+(b*values[j-1] if j else 0)
                rhs+=g*sum(values[i]*run(i,j,r)*z**(1+i-j) for i in range(j,len(L)))
                exact+=abs(rhs-x)
            assert exact<=res and res-exact<1000*len(L)**2

def series(t,q,variance=False):
    # Exact rational enclosure using a different sum over geometric components.
    power=1+int(variance)
    base=sum(t*q**j/(1-t*q**j)**power for j in range(140))
    tail=t*q**140/((1-q)*(1-t*q**140)**power)
    return base,base+tail

def special_cases():
    S=c.S
    l,p,d=F(3,7),F(1,2),2
    q=1-p
    for u in (p,F(1)):
        cert=c.certify(l,p,u,d)
        a,b=l*q**d,(1-l)*(1-u)**d
        nl,nh=series(a+b,q)
        el,eh=series(b/(1-a),1-u)
        assert cert['low']<=S*(nl-eh)<=S*(nh-el)<=cert['high']
        assert cert['elow']<=S*el<=S*eh<=cert['ehigh']
        if u==1:
            vl,vh=series(a,q,True)
            assert cert['varlow']<=S*vl<=S*vh<=cert['varhigh']
    zero=c.certify(l,F(1),F(1),d)
    assert all(zero[key]==0 for key in ('high','ehigh','varhigh'))

def published():
    with Path(__file__).with_name('bounds.csv').open() as src:
        rows=list(csv.DictReader(src))
    assert len(rows)==20
    for row,case in zip(rows,c.cases()):
        assert tuple(row[k] for k in ('lambda','p','u','d'))==tuple(map(str,case))
        for label in ['EH','EE','VarH']:
            l,h=(F(row[label+'_'+side]) for side in ('lower','upper'))
            assert 0<=l<=h<=l+F(1002,10**12)
    assert max(F(row['EH_upper'])-F(row['EH_lower']) for row in rows)<=F(3,10**12)

if __name__=='__main__':
    identities()
    check_residual()
    special_cases()
    published()
    print('PASS: finite identities, dense rational residuals, known marginal laws, endpoint, 20 CSV intervals.')
