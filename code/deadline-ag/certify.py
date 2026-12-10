#!/usr/bin/env python3
"""Outward enclosures for finite longest-waiting examples. Python 3.9+, no packages."""
import csv
import sys
from fractions import Fraction as F

# K excludes the tag. J is the last count of calendar arrivals considered.
K, J, BITS = 64, 140, 144
SCALE = 1 << BITS
CASES = [(F(47,100), F(1,10), 4, 13, 28), (F(3,5), F(1,4), 2, 5, 7)]


def require(test):
    if not test:
        raise ArithmeticError("certificate check failed")


def down(x):
    """Floor a non-negative rational onto a fixed grid, in grid units."""
    require(0 <= x <= 1)
    return x.numerator * SCALE // x.denominator


def mul(m, coeff):
    """Both arguments are non-negative lower bounds in grid units."""
    return (m * coeff) >> BITS


def weights(ratio, extra):
    """Unnormalised weights for (h,0), their partial sum including (0,1),
    and geometric upper bounds for omitted mass and first moment.
    Ratios after K decrease for each distribution considered.
    """
    w = [F(1)]
    for h in range(1, K+1):
        w.append(w[-1] * ratio(h))
    rho = ratio(K+1)
    require(0 < rho < 1)
    tail = w[-1] * rho / (1-rho)
    return w, sum(w)+extra, tail, tail*(K+1/(1-rho))


def mean(w, z, tail, remainder, extra_moment=0):
    m = sum(h*x for h, x in enumerate(w)) + extra_moment
    return m/(z+tail), (m+remainder)/z


def chains(lam, p, d):
    q = 1-p
    a = lam*q**d
    w, z, tail, rem = weights(lambda j: a/(1-q**j), 0)
    hard = mean(w,z,tail,rem)
    constant = q**d / (1-a/q)
    # x[h][k] tracks h older and k younger waiting patients plus the tag.
    def blank():
        return [[0]*(K-h+1) for h in range(K+1)]
    x = blank()
    for h, v in enumerate(w):
        x[h][0] = down(v*q**d/(z+tail))
    absorbed = down(1-q**d)
    birth, trigger = down(a), down(1-a)
    older = [down(1-q**h) for h in range(K+1)]
    kill = [down(p*q**h) for h in range(K+1)]
    stopped = [down(q**(1+s)) for s in range(K+1)]
    younger = [[down(q**(h+1)*(1-q**k)) for k in range(K-h+1)] for h in range(K+1)]
    series = []
    for step in range(J+1):
        live = sum(map(sum,x))
        require(0 <= live <= SCALE-absorbed)
        series.append((live, SCALE-absorbed))
        if step == J:
            break
        nxt = blank()
        run = blank()
        # A birth beyond the triangle contributes to neither lower bound.
        # A successful donor restarts a search at a smaller state within
        # this arrival. Descending loops process each such state only once.
        for h in range(K,-1,-1):
            for k in range(K-h,-1,-1):
                m = x[h][k]
                if h+k < K:
                    nxt[h][k+1] += mul(m,birth)
                v = run[h][k] + mul(m,trigger)
                if h:
                    run[h-1][k] += mul(v,older[h])
                absorbed += mul(v,kill[h])
                if k:
                    run[h][k-1] += mul(v,younger[h][k])
                nxt[h][k] += mul(v,stopped[h+k])
        x = nxt
    return hard, hard, (constant,constant), series


def unpaired(lam, p):
    q = 1-p
    def ratio(j):
        if j == 1:
            return lam*(1+(1-lam)*q)/(p*(1-lam*q))
        return lam*q**(2*j-2)/((1-q**j)*(1-lam*q**j))
    extra = 1-lam
    w,z,tail,rem = weights(ratio,extra)
    hard = mean(w,z,tail,rem)
    total = mean(w,z,tail,rem,extra)
    weighted = sum(v*q**h for h,v in enumerate(w))
    constant = q+p*weighted/(z+tail), q+p*(weighted+tail)/z
    # On a missed incoming match the tag's donor can still serve an
    # older patient. x records only the number of older patients left.
    x = [0]*(K+1)
    x[0] = down(extra*q/(z+tail))
    absorbed = down(extra*p/(z+tail))
    for h,v in enumerate(w):
        hit = 1-q**h
        absorbed += down(v*hit/(z+tail))
        x[h] += down(v*q**(2*h)/(z+tail))
        if h:
            x[h-1] += down(v*q**h*hit/(z+tail))
    older = [down(1-q**h) for h in range(K+1)]
    kill = [down(p*q**h) for h in range(K+1)]
    stay = [down(q**(h+1)) for h in range(K+1)]
    series = []
    for step in range(J+1):
        live = sum(x)
        require(0 <= live <= SCALE-absorbed)
        series.append((live, SCALE-absorbed))
        if step == J:
            break
        nxt = [0]*(K+1)
        for h,m in enumerate(x):
            if h:
                nxt[h-1] += mul(m,older[h])
            absorbed += mul(m,kill[h])
            nxt[h] += mul(m,stay[h])
        x = nxt
    return hard, total, constant, series


def calendar(series, v):
    """v=t/p is the mean number of future arrivals at scaled deadline t."""
    require(0 <= v < J+1 and len(series) == J+1)
    w = F(1)
    z = live = absorbed = F(0)
    for j,(lo,hi) in enumerate(series):
        if j:
            w *= v/j
        z += w
        live += w*lo
        absorbed += w*(SCALE-hi)
    normaliser = SCALE*(z+w*v/(J+1-v))
    return live/normaliser, 1-absorbed/normaliser


def diff(c,u):
    return c[0]-u[1], c[1]-u[0]


def endpoints(bounds, digits=12):
    factor = 10**digits
    lo,hi = bounds
    require(lo <= hi)
    def fixed(i):
        return ("-" if i<0 else "") + str(abs(i)//factor) + "." + str(abs(i)%factor).zfill(digits)
    return fixed((lo*factor)//1), fixed(-((-hi*factor)//1))


def certify(lam,p,d,first,rest,writer):
    q = 1-p
    C, U = chains(lam,p,d), unpaired(lam,p)
    def emit(metric, index, x, digits=12):
        writer.writerow([str(lam),str(p),"1",d,metric,index,*endpoints(x,digits)])
    for i,key in enumerate(("E_H","E_N","tail_constant")):
        for model,X in (("Chain",C),("Unpaired",U)):
            emit(key+"_"+model,"",X[i])
        contrast = diff(C[i],U[i])
        emit(key+"_Chain_minus_Unpaired","",contrast)
        require(contrast[1] < 0 if i < 2 else contrast[0] > 0)
    # A single sign change for the entire sequence is enough. From 'rest'
    # onwards the tilted Chain tail exceeds the Unpaired limit, by the
    # monotone stationary window argument in the accompanying proof.
    require(0 < first <= rest <= J)
    for j in range(rest+1):
        den = SCALE*q**j
        c = tuple(v/den for v in C[3][j])
        u = tuple(v/den for v in U[3][j])
        D = diff(c,u)
        require(D[1] < 0 if j < first else D[0] > 0)
        emit("tilted_difference_after_j_arrivals",j,D)
    slack = diff(c,U[2])
    require(slack[0] > 0)
    emit("tilted_Chain_minus_Unpaired_limit",rest,slack)
    def at(t,report=False):
        c = calendar(C[3],t/p)
        u = calendar(U[3],t/p)
        D = diff(c,u)
        if report:
            emit("S_Chain_at_t",t,c)
            emit("S_Unpaired_at_t",t,u)
            emit("difference_per_100000_at_t",t,tuple(100000*x for x in D),8)
        return D
    for j in (0,1,2,3,4,6):
        D = at(F(j),True)
        require(D[1] < 0 if j < 2 else D[0] > 0)
    # Outward bracket for the unique positive scaled crossing.
    lo,hi = F(1),F(2)
    for k in range(32):
        mid = (lo+hi)/2
        D = at(mid)
        if D[0] > 0:
            hi = mid
        else:
            require(D[1] < 0)
            lo = mid
    require(at(lo)[1] < 0 < at(hi)[0])
    emit("unique_crossing_scaled_t","",(lo,hi))


def main():
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["lambda","p","u","d","quantity","j_or_t","lower","upper"])
    for args in CASES:
        certify(*args,writer)


if __name__ == "__main__":
    main()
