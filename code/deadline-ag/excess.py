"""Exact brackets for the earlier excess crossing. Requires local certify.py."""
from certify import (F,CASES,SCALE,chains,unpaired,J,require,endpoints,diff)
import csv,sys
def area_series(series,mean,p,lam):
    # Integrated survival = sum_m Poi(t/p)[m] p sum_{j>=m}D(j).
    # Use occupation for the entire sum, subtract the first m terms.
    lo,hi=(v*p/lam for v in mean)
    out=[]
    for l,h in series:
        out.append((max(0,lo),hi))
        lo-=p*F(h,SCALE)
        hi-=p*F(l,SCALE)
        require(hi>=0)
    return out
def area_at(series,limit,t,p):
    # Missing Poisson mass times the overall upper bound B is safe.
    z=t/p
    w=F(1);norm=lower=upper=F(0)
    for m,(a,b) in enumerate(series):
        if m:w*=z/m
        norm+=w;lower+=w*a;upper+=w*b
    require(z<J+1)
    extra=w*z/(J+1-z)
    return lower/(norm+extra),(upper+extra*limit)/norm
def main():
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['lambda','p','d','quantity','t','lower','upper'])
    for lam,p,d,_,_ in CASES:
        C,U=chains(lam,p,d),unpaired(lam,p)
        def model(X):
            B=X[2][1]
            x=area_series(X[3],X[0],p,lam)
            a,b=x[0];l,h=X[0]
            require(a<=p*h/lam and b>=p*l/lam)
            return lambda t:area_at(x,B,t,p)
        c,u=model(C),model(U)
        def gap(t):return diff(c(t),u(t))
        for t in map(F,(0,1,2,3,4,6)):
            writer.writerow([lam,p,d,'scaled_excess_C_minus_U',t,*endpoints(gap(t))])
        lo,hi=F(0),F(2)
        require(gap(lo)[1]<0<gap(hi)[0])
        for _ in range(30):
            mid=(lo+hi)/2
            a,b=gap(mid)
            if b<0:lo=mid
            else:require(a>0);hi=mid
        require(gap(lo)[1]<0<gap(hi)[0])
        writer.writerow([lam,p,d,'unique_excess_crossing','',*endpoints((lo,hi))])
if __name__=='__main__':main()
