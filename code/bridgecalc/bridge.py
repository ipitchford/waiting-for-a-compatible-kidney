#!/usr/bin/env python3
"""Certified bridge thresholds for u=1 with longest-waiting priority."""
import argparse
import csv
from fractions import Fraction as F
import re
import sys

S = 1 << 224
CAP = 12000
GRID = [("0.47", "0.1"), ("0.6", "0.25"), ("0.1", "0.9")] + [
    (a, p) for a in ("0.2","0.5","0.8")
    for p in ("0.1","0.05","0.02","0.01","0.005","0.001","0.0001")]


def fraction(s):
    if len(s) > 54 or not re.fullmatch(r'(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+|[0-9]+/[0-9]+)', s):
        raise ValueError("enter a finite decimal or a/b, up to 54 characters")
    try:
        return F(s)
    except ZeroDivisionError:
        raise ValueError("zero denominator") from None


def ceil(x,y=1):
    if y <= 0:
        raise ArithmeticError("denominator could not be bounded above zero")
    return -((-x)//y)


def times(lo,hi,t):
    """Positive interval scaled by a non-negative rational."""
    a,b = t.numerator,t.denominator
    return lo*a//b,ceil(hi*a,b)


def unpaired(lam,p):
    """Enclose the mean hard count and the mass of the single easy state."""
    q = 1-p
    L,D = lam.numerator,lam.denominator
    r1 = lam*(1+(1-lam)*q)/(p*(1-lam*q))
    lo = hi = xl = xh = S
    zl,zh = times(S,S,2-lam)  # (0,0) and (0,1), in units of 1/S
    ml = mh = 0
    for j in range(1,CAP+1):
        yl,yh = times(xl,xh,q)
        if j == 1:
            nl = nh = r1.numerator
            dl = dh = r1.denominator
        else:
            # r_j increases with x=q^(j-1) and y=q^j.
            nl,dl = L*xl*xl,(S-yl)*(D*S-L*yl)
            nh,dh = L*xh*xh,(S-yh)*(D*S-L*yh)
        lo = lo*nl//dl
        hi = ceil(hi*nh,dh)
        zl += lo
        zh += hi
        ml += j*lo
        mh += j*hi
        xl,xh = yl,yh
        # For j>=2, the upper bound nh/dh dominates every later ratio.
        if j >= 2 and nh < dh:
            tail = ceil(hi*nh,dh-nh)
            moment = j*tail + ceil(tail*dh,dh-nh)
            if (moment << 155) <= zl:
                mean = F(ml,zh+tail),F(mh+moment,zl)
                easy = (1-lam)*F(S,zh+tail),(1-lam)*F(S,zl)
                return mean,easy,j
    raise ArithmeticError("stationary truncation cap exceeded")


def chain_mean(lam,p,power):
    """Enclose sum_{k>=1} a^k/(1-q^k) at the first entry advantage."""
    al,ah = times(*power,lam)
    if 2*ah >= S:
        raise ArithmeticError("failed to separate a from 1/2")
    l = h = 0
    xl = xh = yl = yh = S
    for k in range(1,201):
        xl,xh = xl*al//S,ceil(xh*ah,S)
        yl,yh = times(yl,yh,1-p)
        l += xl*S//(S-yl)
        h += ceil(xh*S,S-yh)
    rest = F(xh*ah,S*(S-ah))/p
    return F(l,S),F(h,S)+rest


def fmt(bounds,n=14):
    lo,hi = bounds
    if hi < lo:
        raise ArithmeticError("inconsistent enclosure")
    den = 10**n
    def show(x):
        return ("-" if x<0 else "")+str(abs(x)//den)+"."+str(abs(x)%den).zfill(n)
    return show((lo*den)//1),show(ceil(hi*den))


def calculate(lam,p):
    if not isinstance(lam,F) or not isinstance(p,F):
        raise TypeError("use fractions.Fraction arguments")
    if not (0<lam<1 and F(1,10000)<=p<1):
        raise ValueError("require 0 < lambda < 1 and 0.0001 <= p < 1")
    q = 1-p
    U,(el,eh),K = unpaired(lam,p)
    wl,wh = (1-p*eh)/(1+lam),(1-p*el)/(1+lam)
    bl,bh = 1-p*(lam*wh+eh),1-p*(lam*wl+el)
    if bl <= 0 or wl <= 0:
        raise ArithmeticError("insufficient precision for positive constants")
    tl,th = bl/(1+lam*bl/q),bh/(1+lam*bh/q)
    # First d with q^d < w. Prior d must all have q^d >= w.
    l = h = S
    for d in range(1,CAP+1):
        l,h = times(l,h,q)
        if h < S*wl:
            break
        if l < S*wh:
            raise ArithmeticError("entry threshold overlaps the rounding interval")
    else:
        raise ArithmeticError("bridge cap exceeded")
    if h <= S*tl:
        every = d
    elif l > S*th:
        every = d+1  # q*w < tau < w
    else:
        raise ArithmeticError("all-deadline threshold overlaps the rounding interval")
    C = chain_mean(lam,p,(l,h))
    delta = C[0]-U[1],C[1]-U[0]
    if delta[1] < 0:
        mean = d
    elif delta[0] >= 0:
        mean = d+1
    else:
        raise ArithmeticError("mean comparison unresolved")
    if mean>every:
        raise ArithmeticError("mean and deadline checks conflict")
    row = dict(hard_share=str(lam),p=str(p),u=1,entry_d=d,mean_d=mean,
               every_d=every,crossing_d=d if d<every else "none",last_h=K)
    for label,bounds in [("w",(wl,wh)),("B_U",(bl,bh)),("tau",(tl,th)),
                         ("q_power_entry",(F(l,S),F(h,S))),("EH_U",U),
                         ("EH_C_entry",C),("difference_entry",delta)]:
        row[label+"_lo"],row[label+"_hi"] = fmt(bounds)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hard_share",nargs="?",help="hard arrival share lambda")
    parser.add_argument("p",nargs="?",help="compatibility with a hard patient")
    parser.add_argument("--csv",action="store_true",help="include all bounds in CSV format")
    parser.add_argument("--grid",action="store_true",help="run the supplied example grid as CSV")
    args = parser.parse_args()
    if args.grid:
        if args.hard_share is not None or args.p is not None:
            parser.error("--grid takes no positional arguments")
        pairs = GRID
    elif args.hard_share is None or args.p is None:
        parser.error("supply lambda and p, or --grid")
    else:
        pairs = [(args.hard_share,args.p)]
    try:
        rows = [calculate(fraction(a),fraction(b)) for a,b in pairs]
    except (ValueError,ArithmeticError) as err:
        parser.error("no certificate produced. "+str(err))
    if args.csv or args.grid:
        writer = csv.DictWriter(sys.stdout,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    else:
        r = rows[0]
        print("Longest-waiting priority in both mechanisms, u = 1")
        print("Hard share = {hard_share}, hard compatibility = {p}".format(**r))
        print("Smallest Chain bridge count giving strictly lower hard waiting risk")
        print("  Immediately after arrival    {entry_d}".format(**r))
        print("  At every finite deadline     {every_d}".format(**r))
        print("Smallest count giving a strictly lower mean hard wait    {mean_d}".format(**r))
        print("Count at which the two survival curves cross            {crossing_d}".format(**r))
        print("At d = {entry_d}, mean hard count difference (Chain minus Unpaired)".format(**r))
        print("  [{difference_entry_lo}, {difference_entry_hi}]".format(**r))
        print("Use --csv for all bounds. These are model comparisons.")


if __name__ == "__main__":
    main()
