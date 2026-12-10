"""Rigorous finite-parameter ChainMatch mean enclosures. Python 3 standard library."""
from fractions import Fraction as F
import argparse
import csv
import sys
from itertools import count

# All integers used for interval arithmetic denote multiples of 1/S.
S = 1 << 192

def down(x):
    return x.numerator * S // x.denominator

def up(x):
    return -(-x.numerator * S // x.denominator)

def mul(x, y):
    return x * y // S

def mulup(x, y):
    return -(-x * y // S)

def div(x, y):
    if y <= 0:
        raise ArithmeticError('nonpositive denominator')
    return x * S // y

def divup(x, y):
    if y <= 0:
        raise ArithmeticError('nonpositive denominator')
    return -(-x * S // y)

def initial(b, c, r, threshold):
    """Lower stationary E weights and enclosures for r**j."""
    tl, tu = down(b / c), up(b / c)
    rl, ru = down(r), up(r)
    R, U = [S], [S]
    weights = [S]
    last, upper, lower = S, S, S
    while True:
        x, y = mul(R[-1], rl), mulup(U[-1], ru)
        su = divup(tu, S - y)
        if su < S:
            tail = divup(mulup(last, su), S - su)
            if tail <= mul(threshold, lower):
                upper += tail
                break
        R.append(x)
        U.append(y)
        last = mulup(last, su)
        weights.append(mul(weights[-1], div(tl, S - x)))
        upper += last
        lower += weights[-1]
        if len(weights) > 100000:
            raise ArithmeticError('E tail cap reached')
    result = [div(w, upper) for w in weights]
    return result, R, U

def subsolve(L, R, U, a, b, g, z, zu):
    """Backward elimination and forward substitution for the next candidate."""
    size = len(L)
    az, gz, s = mul(a, z), mul(g, z), mul(a, S - zu)
    intercept, slope = [0] * size, [0] * size
    C, B = 0, 0
    for j in reversed(range(size)):
        t = mul(z, S - U[j+1]) if j+1 < size else 0
        u, v = S + mul(t, C), mul(t, B)
        h = mul(gz, R[j])
        den = S - az - mul(h, u)
        slope[j] = div(b, den)
        intercept[j] = div(mul(s, L[j]) + mul(h, v), den)
        C = mul(u, slope[j])
        B = mul(u, intercept[j]) + v
    previous = 0
    for j in range(size):
        previous = intercept[j] + mul(slope[j], previous)
        intercept[j] = previous
    return intercept

def residual(L, old, R, U, a, b, g, au, bu, gu, z, zu):
    """Upper bound on the l1 norm of the signed residual on all E levels."""
    sl, su = mul(a, S-zu), mulup(au, S-z)
    al, ah, gl, gh = mul(a, z), mulup(au, zu), mul(g, z), mulup(gu, zu)
    wl = wh = 0
    res = mulup(bu, L[-1])  # influx into omitted level J+1
    for j in reversed(range(len(L))):
        lower = mul(sl, old[j]) + mul(al, L[j]) + mul(mul(gl, R[j]), L[j]+wl)
        upper = mulup(su, old[j]) + mulup(ah, L[j]) + mulup(mulup(gh, U[j]), L[j]+wh)
        if j:
            lower += mul(b, L[j-1])
            upper += mulup(bu, L[j-1])
        res += max(upper-L[j], L[j]-lower)
        wl = mul(mul(z, S-U[j]), L[j]+wl)
        wh = mulup(mulup(zu, S-R[j]), L[j]+wh)
    return res

def easy_mean(b,c,r,tol):
    """Independent geometric decomposition of the E mean."""
    tl, tu, rl, ru = down(b/c), up(b/c), down(r), up(r)
    x, y, v, w = tl,tu,rl,ru
    lower = upper = 0
    for _ in range(100000):
        lower += div(x,S-v)
        upper += divup(y,S-w)
        x, y, v, w = mul(x,tl),mulup(y,tu),mul(v,rl),mulup(w,ru)
        tail = divup(y,mul(S-tu,S-w))
        if upper+tail-lower <= tol:
            return lower, upper+tail
    raise ArithmeticError('easy mean cap reached')

def certify(lam, p, u, d, digits=9):
    """Return an interval for E[H] at arbitrary rational inputs."""
    if not (0 < lam < 1 and 0 < p <= u <= 1 and d >= 1 and 1 <= digits <= 20):
        raise ValueError('require 0<lambda<1, 0<p<=u<=1, d>=1, 1<=digits<=20')
    q, r = 1-p, 1-u
    a, b = lam * q**d, (1-lam) * r**d
    g, c = 1-a-b, 1-a
    al, bl, gl = down(a), down(b), down(g)
    au, bu, gu = up(a), up(b), up(g)
    ql, qu, eta = down(q), up(q), up(a/(1-b))
    target = down(F(1, 10**digits))
    L, R, U = initial(b, c, r, down(F(1, 10**(digits+12))))
    total = sum(L)
    err = S-total
    low = high = low2 = high2 = Al = Au = 0
    z, zu, pow_eta = S, S, eta
    for k in count(1):
        if k > 100000:
            raise ArithmeticError('H tail cap reached')
        z, zu = mul(z, ql), mulup(zu, qu)
        old = L
        L = subsolve(L, R, U, al, bl, gl, z, zu)
        res = residual(L, old, R, U, al, bl, gl, au, bu, gu, z, zu)
        gap = mul(S-bu, S-zu)
        err = divup(res + mulup(mulup(au, S-z), err), gap)
        total = sum(L)
        lo, hi = div(max(0,total-err), S-z), divup(total+err, S-zu)
        low += lo
        high += hi
        low2 += mul(S+2*Al, lo)
        high2 += mulup(S+2*Au, hi)
        Al += div(S,S-z)
        Au += divup(S,S-zu)
        pow_eta = mulup(pow_eta, eta)
        den = mul(S-eta, S-mulup(zu,qu))
        tail = divup(pow_eta, den)
        tail2 = mulup(tail, S+2*Au+2*divup(eta,den))
        vlow = max(0,low2-mulup(high+tail,high+tail))
        vhigh = high2+tail2-mul(low,low)
        if high-low > target:
            raise ArithmeticError('need a deeper E truncation or higher precision')
        if high+tail-low <= target and vhigh-vlow <= target:
            el, eh = easy_mean(b,c,r,target)
            return dict(J=len(L)-1, K=k, low=low, high=high+tail,
                        residual_width=high-low, tail=tail,
                        varlow=vlow, varhigh=vhigh, elow=el, ehigh=eh)

def cases():
    for u in ('1/10','1/5','1/2','1'):
        for d in (1,2,5,10):
            yield '2/3','1/50',u,d
    for p in ('1/20','1/100','1/500','1/2000'):
        yield '1/2',p,'1/10',1

def show(x, places, upper=False):
    n = (x * 10**places + (S-1 if upper else 0)) // S
    a, b = divmod(n,10**places)
    return f'{a}.{b:0{places}d}'

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', nargs=4, metavar=('lambda', 'p', 'u', 'd'))
    parser.add_argument('--digits',type=int,default=9)
    args = parser.parse_args()
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(('lambda','p','u','d','J','K','EH_lower','EH_upper',
                  'width_before_H_tail_le','H_tail_le','VarH_lower','VarH_upper','EE_lower','EE_upper'))
    for l,p,u,d in ([args.case] if args.case else cases()):
        result = certify(F(l), F(p), F(u), int(d), args.digits)
        n = args.digits + 3
        out.writerow((l,p,u,d,result['J'],result['K'],show(result['low'],n),
            show(result['high'],n,True),show(result['residual_width'],n+4,True),
            show(result['tail'],n+4,True),show(result['varlow'],n),show(result['varhigh'],n,True),
            show(result['elow'],n),show(result['ehigh'],n,True)))
        sys.stdout.flush()

if __name__ == '__main__':
    main()
