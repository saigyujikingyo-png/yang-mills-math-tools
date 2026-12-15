"""Directed integer bounds for a family of marked thermal stretch certificates.

Only the standard library is used. No file I/O or network calls.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt, comb
from argparse import ArgumentParser
from itertools import product

D, U, A = 5000, 10**16, 10**8
PI = F(314159, 100000)
Q = F(4, 3)


def up(n, d):
    return -(-n // d)


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def root_up(x, n=2):
    """Upper bound an nth root by bisection on an integer grid."""
    lo, hi = 0, 2 * U
    target = ceil(x * U**n)
    assert hi**n >= target
    while hi > lo + 1:
        mid = (hi + lo) // 2
        if mid**n >= target:
            hi = mid
        else:
            lo = mid
    return F(hi, U)


def exp_bounds(x):
    """exp(-x), 0 <= x, alternating polynomial at x/256 then squaring."""
    x = F(x)
    assert 0 <= x < 256
    y = -x / 256
    f = sum(y**j / factorial(j) for j in range(17))
    lo = floor((f + y**17 / factorial(17)) * U**2)
    hi = ceil(f * U**2)
    for _ in range(8):
        lo, hi = lo**2 // U**2, up(hi**2, U**2)
    return F(lo, U**2), F(hi, U**2)


# exp(-i/D), enclosed by two recurrences with outward rounding.
EL, EH = [U], [U]
e0, e1 = exp_bounds(F(1, D))
for _i in range(28 * D):
    EL.append(EL[-1] * e0.numerator // e0.denominator)
    EH.append(up(EH[-1] * e1.numerator, e1.denominator))


def gamma(s, z, n):
    """A times upper and lower enclosures of exp(2 asinh(|ns|/(2z)))."""
    x = abs(s * n)
    d = 2 * z * z
    r = isqrt((x*x + 2*d) * A*A)
    return A + (x*x*A + x*r) // d, A + up(x*x*A + x*(r+1), d)


# Weights in thousandths. The cubic of the three distinct cosines of 2 pi j/7
# has just one zero in each of these intervals, in decreasing order.
def verify_cos():
    def poly(x):
        return 8*x**3 + 4*x**2 - 4*x - 1
    for i in (-901, -223, 623):
        assert poly(F(i, 1000)) < 0 < poly(F(i+1, 1000)) or (
            poly(F(i, 1000)) > 0 > poly(F(i+1, 1000)))
    # Machin's formula, alternating series at 1/5 and 1/239.
    assert 16*sum(F((-1)**i, (2*i+1)*5**(2*i+1)) for i in range(6)) - F(4, 239) > PI
    # gamma(4/8) = g, and the 3/13 seam. Bound 1-cos(x) above at
    # 6*pi/13 and 12*pi/13 by the alternating series using pi < 22/7.
    assert (16*sum(F((-1)**i, (2*i+1)*5**(2*i+1)) for i in range(5))
            - 4*(F(1,239)-F(1,3*239**3))) < F(22,7)
    g = F(gamma(4,8,1)[1],A)
    assert F(1640,1000) < F(gamma(4,8,1)[0],A) <= g < F(1641,1000)
    assert (2-g)*PI/4 > F(282,1000) and (3-g)*PI/4 > F(1067,1000)
    assert F(1640,1000)*PI/4 > F(1288,1000)
    assert F(gamma(4,8,2)[1],A)-F(1640,1000) < 1
    assert F(gamma(4,8,2)[1],A) < 3
    assert PI/16 > F(196,1000)
    for k in (1,2,3):
        assert F(ARC[k],1000) * exp_bounds(k*PI/4)[1] < F(56,100)
        if k <= 2:
            y = F(6*k*22, 13*7)
            w = sum((-1)**(j+1)*y**(2*j)/factorial(2*j) for j in range(1,10))
        else:
            w = F(2)
        assert w*exp_bounds(k*PI/4)[1] < F(411,1000)
    assert 2*exp_bounds(3*PI/4)[1] < F(411,1000)
    assert F(219,100)*exp_bounds(PI/4)[1] < 1


ARC = (0, 1223, 1901, 377, 377, 1901, 1223)
THIRD = (0, 1500, 1500)
ALL = (2000,)


@lru_cache(None)
def rays(s, z, t, k, m):
    """One valid path to each |m+n k|, and every reflected copy."""
    ans = {}
    for n in range(-12, 13):
        gl, gh = gamma(s, z, n)
        r = max(0, n*k*A - (gh-A)*m, (gl-A)*m - n*k*A)
        b = (2*D*314159*t*r) // (100000*z)
        h = abs(m+n*k)
        # When two paths coincide use the smaller shear. Either path suffices.
        if h not in ans or gh < ans[h][0]:
            ans[h] = (gh, b)
    return tuple((g, b, 1 if h == 0 else 2) for h, (g, b) in ans.items())


# If P is the cap, retaining a compulsory floor l instead of allowing an
# arbitrary budget costs l*(P**(p-1)-l**(p-1)). Recover the largest possible
# part of this deficit by filling floors in descending order.
def fill(cap, floors, mass, p):
    room = mass - sum(floors)
    if room < 0:
        return -1
    assert cap >= max(floors)
    slope = cap**(p-1)
    lose = 0
    for a in sorted(floors, reverse=True):
        if room >= cap - a:
            room -= cap - a
        elif room:
            lose += min(a*slope - a**p, (a+room)*slope - (a+room)**p)
            room = 0
        else:
            lose += a*slope - a**p
    return mass*slope - lose


@lru_cache(None)
def moment(s, z, t, p, budget, weights, outer=False):
    """Return upper bound of weighted p-sum in U units and lower peak exponent.

    Units of budget are U. Positive active integer k. The other running
    integer m is that of z. Any fixed spectators and ranks are allowed.
    """
    assert p in (2, 3) and 0 <= budget <= U
    if not budget:
        return 0, 14*D
    if outer:
        assert s == 4 and z == 32 and t == 1
    extra_g = gamma(4, 8, 1)[1]
    end = 14*D
    best = 2000 * budget * EH[end]**(p-1)
    earliest = end
    # At most 1/500 relative overcharge when an interval is pruned.
    def cover(cap):
        return cap * 500 <= best * 501

    for k in range(1, 1 + 14*s//(6*t)):
        w = weights[k % len(weights)]
        if not w:
            continue
        for m in range(1 + 14*z//(6*t)):
            x = (2*314159*t*D)**2 * ((k*z)**2+(m*s)**2)
            lo = isqrt(x) // (100000*s*z)
            if lo >= end:
                break
            if lo >= earliest and cover(w*budget*EH[lo]**(p-1)):
                break
            paths = rays(s,z,t,k,m)

            def profile(h):
                vals = []
                for g,b,mul in paths:
                    d = max(h, up(h*g-b, A))
                    if d < len(EL):
                        copies = 2 if outer in (3,4) else 1
                        vals.extend([EL[d]]*(mul*copies))
                        if outer in (2,3,4):
                            # Companions in the full x-family. An equal |y|
                            # uses both zero and outer rows, others use a
                            # distinct nonzero row with a guaranteed gain.
                            more = up(extra_g*d, A)
                            if outer == 2:
                                extra = [(2, k*785)]
                            elif outer == 3:
                                extra = [(1, k*1288), (2,k*282)]
                            else:
                                extra = [(2,1067)]
                            for count, gain in extra:
                                h2 = max(h,more-gain*D//1000)
                                if h2 < len(EL):
                                    vals.extend([EL[h2]]*(mul*count))
                        elif outer:
                            more = up(extra_g*d, A)
                            if more < len(EL):
                                vals.extend([EL[more]]*mul)
                return vals

            # If even the lower floors exceed the budget, this peak is impossible.
            high = end
            if sum(profile(high)) > budget:
                continue
            while high > lo+1:
                mid = (lo+high)//2
                if sum(profile(mid)) > budget:
                    lo = mid
                else:
                    high = mid
            earliest = min(earliest,lo)
            queue = [(lo,end)]
            while queue:
                a,b = queue.pop()
                if cover(w*budget*EH[a]**(p-1)):
                    continue
                v = w*fill(EH[a],profile(b),budget,p)
                if cover(v):
                    continue
                if b-a == 1:
                    best = max(v,best)
                else:
                    i = (a+b)//2
                    queue.extend(((i,b),(a,i)))
    return up(best*501,500*1000*U**(p-1)), earliest


def sigma(a, q):
    x = 1 + (a*q)**2
    hi = root_up(x)
    return hi - F(1,U), hi


def one(q,r,alpha,x):
    """Lower transfer target f_sigma(x), upper c and sigma."""
    lo, hi = sigma(alpha,q)
    assert 1 < lo <= hi < q and r >= 1
    lhs = exp_bounds(x)[0]*(lo - exp_bounds((lo-1)*x)[1])
    c = hi**2*r*(r*q-1)/(q-hi)
    return lhs, c, hi


def use(name, q, r, old, target):
    lhs,c,sig = one(q,r,F(1,3),target)
    rhs = sig*exp_bounds(r*old)[1] + F(3,2)*c*exp_bounds(old)[1]
    print(name, 'ratio <=', ceil(F(10**8)*rhs/lhs)/10**8)
    assert rhs < lhs


def path():
    # Elongate the two equal short sides to 18 and 24, then rotate the shape.
    tail = F(1568,100)
    use("tail",Q,Q**3,tail,tail/Q)
    use("cube second", Q, Q**2, F("18.74"), tail)
    use("cube first", Q, Q, F("20.88"), F("18.74"))
    side = F(8,5)
    use("two axes tail", Q, side**2, F("11.65"), F("11.65")/side)
    use("two axes first", Q, side, F("14.55"), F("11.65"))
    assert F(2,3)*exp_bounds(F("13.92"))[0] > F(1,1700000)
    assert exp_bounds(F("9.7"))[0] > F(1,17000)
    for s, b2, bx in [(8, F('1.956'), F('2.373')), (12, F('1.556'), F('1.612'))]:
        t, p = s/Q, s//4
        use(f"last {s} -> 24", Q, F(24,s), t*b2, s*tail/18)
        lhs,c,sig = one(Q,F(18,s),F(1,3),t*b2)
        b = exp_bounds(3*bx)[1]
        val = 2*moment(s,32,3,p,ceil(b*U/2),THIRD)[0]
        rhs = sig*b**(p*18//s) + c*F(val,U)
        print("square",s,"ratio <=",ceil(10**8*rhs/lhs)/10**8)
        assert rhs < lhs
    by = F('3.276')
    use("4 -> 12 (y first)",Q,3,3*by,3*F('1.612'))
    # Three demands, before paying for the old cold end.
    return [one(Q,2,F(3,13),3*F('2.373'))] + [one(F(s,3),r,F(2,7),3*b) for s,r,b in [
        (4,2,F('2.373')),(8,F(3,2),by)]]


def prices(c, j, options):
    return moment(4 if j != 2 else 8,32,1,3,c,options,j == 1)


@lru_cache(None)
def horizontal_lines():
    """Upper affine functions of b for H_x on the x-only part."""
    g = gamma(4,8,1)[1]
    lines = []
    g2 = gamma(4,8,2)[1]
    # The weights for the 3/13 seam have w_k <= 0.411 exp(pi*k/4).
    # Use lambda=0.275 and include both +/-k and +/-2k.
    for i in range(0,8*D,10):
        slope = up(275*EH[1359*i//1000],1000)
        more = 1204*EL[i+10]  # 2*0.275*2.19 > 1.204
        head = 139*U + more
        fee = head
        for n in range(1,9):
            a = gamma(4,32,n)[1]
            for gain in (0,196*n):
                h = max(0,up((a-A)*(i+10),A) - gain*D//1000)
                if 3*h < len(EH):
                    part = (550*EL[up(g*h,A)]-411*EH[3*h]
                            + more*EL[up(g2*h,A)]//U)
                    fee += max(0,min(head,part))
        debit = 219*fee*EL[3*(i+10)]//100000
        lines.append((slope,debit))
    lines.append((up(275*EH[1359*8*D//1000],1000),0))
    return lines


def branch(cut, demands):
    (at,ac,ass),(xt,xc,xs),(yt,yc0,ys) = demands
    total = ceil(cut*U)
    boxes = [(0,total,0,total)]
    visited = 0
    while boxes:
        alo,ahi,blo,bhi = boxes.pop()
        ahi, bhi = min(ahi,total-blo), min(bhi,total-alo)
        if ahi < alo or bhi < blo:
            continue
        visited += 1
        # a and b denote x but not y, and x and y, respectively.
        x0, peak = prices(ahi,0,ARC)
        xb = 2*prices(up(bhi,2),1,ARC)[0]
        X = floor((xt-xs*cut**6)*U/xc)
        if x0 + xb < X:
            continue
        # Full x-family for the two possible positions of its maximizing row.
        full = min(total,ahi+bhi)
        if (up(2*full*EH[peak]**2,U**2) < X or
                moment(4,32,1,3,full,ARC,2)[0] < X):
            if all(moment(4,32,1,3,full,ARC,h)[0] < X for h in (3,4)):
                continue
        yc = prices(total-alo-blo,2,ARC)[0]
        yb = 2*prices(up(bhi,2),1,ALL)[0]
        # Full old heat at time 3. The complement has budget <= total-a-b.
        zold = prices(ahi,0,ALL)[0] + 2*prices(up(bhi,2),1,ALL)[0]
        old = F(zold,2*U) + F(total-alo-blo,U)**3
        Y = floor((yt-ys*old*root_up(old))*U/yc0)
        X = floor((xt-xs*old**2)*U/xc)
        if x0 + xb < X:
            continue
        if yc + yb < Y:
            continue
        # x-only rows force a reflected pair with y equal to +/- k.
        # w_k exp(-k*pi/4)/2 < 0.28. 3 - gamma(1/2) > 1.359.
        coef = up(28*EH[peak*1359//1000],100)
        if up(bhi*coef,U) + xb < X:
            continue
        W = floor((at-ass*old**2)*U/ac)
        if up(max(k*bhi-d for k,d in horizontal_lines()),U) + yb < W:
            continue
        if max(ahi-alo,bhi-blo) <= U//100000:
            print("unresolved a,b",ahi/U,bhi/U,
                  "X pieces",x0/U,xb/U,"Y pieces",yc/U,yb/U)
            return False
        if ahi-alo >= bhi-blo:
            mid = (alo+ahi)//2
            boxes.extend(((alo,mid,blo,bhi),(mid,ahi,blo,bhi)))
        else:
            mid = (blo+bhi)//2
            boxes.extend(((alo,ahi,blo,mid),(alo,ahi,mid,bhi)))
    print("budget rectangles",visited)
    return True


def polynomial_checks():
    # Descending coefficients are unnecessary: P(y)=sum L[j] y**j.
    aa = [F(1,45),F(43,35),F(29,15),F(8,3)]
    lam = F(24,961)*sum(a*(4**i) for i,a in enumerate(aa))
    assert lam == F(520472,100905)
    assert exp_bounds(PI/32)[1] < F(907,1000)
    assert (lam-1)*F(129,800) > F(11,20)

    def nonnegative(l, fee, lo, hi):
        # Coefficients of (1+u)^64 P((lo+hi*u)/(1000*(1+u))).
        coeff = [F(0)]*65
        for j,mult in [(2,1),(33,-2),(64,1)]:
            coeff[j] += l*mult
        coeff[0] -= fee
        for i,a in enumerate(aa):
            for j,mult in [(2,2),(4,-3),(8,1)]:
                coeff[j*2**i] -= 2*a*mult
        out = [0]*65
        for j,c in enumerate(coeff):
            if c:
                scale = c*1000**(64-j)
                for k in range(j+1):
                    q = scale*comb(j,k)*lo**(j-k)*hi**k
                    for h in range(65-j):
                        out[h+k] += q*comb(64-j,h)
        assert min(out) >= 0
        if fee:
            assert out[0] > 0 and out[-1] > 0
    nonnegative(lam,0,0,1000)
    nonnegative(F(1),0,0,400)
    nonnegative(lam,F(11,20),400,907)
    print("pressure multiplier",lam,"marked debit > 11/20")


def reverse_checks():
    # Exhaust the finite optimizer on toy boxes. One fractional heat weight
    # is also a counterexample to extending the power step to all positive masses.
    assert F(1,2)*F(1,3)**2 > (F(1,2)*F(1,3))**2
    sigma0 = F(17,16)
    assert sigma0*1 - 1 == F(1,16) < 1
    for p in (2,3):
        for low in product(range(3),repeat=3):
            for b in range(sum(low),11):
                actual = max(sum(x**p for x in pool)+(b-sum(pool))*3**(p-1)
                             for pool in product(*(range(i,4) for i in low)) if sum(pool)<=b)
                assert actual == fill(3,low,b,p)


def main():
    if not __debug__:
        raise SystemExit('Assertions must be enabled. Run without -O.')
    parser = ArgumentParser()
    parser.add_argument('--search', action='store_true',
                        help='also bisect the accepted budget to a width below 0.0001')
    args = parser.parse_args()
    verify_cos()
    reverse_checks()
    polynomial_checks()
    cut = F(516003,3200000)
    assert cut * (1-exp_bounds(F(31,2))[1])**2 > F(129,800)
    assert exp_bounds(1)[0]*(1-exp_bounds(3)[1])**2 > F(129,800)
    need = path()
    assert branch(cut,need)
    print("certified M(1) >",cut,"and liminf X_n J_n > 129/800")
    if args.search:
        low, high = cut,F(18,100)
        for _ in range(8):
            mid = (low+high)/2
            if branch(mid,need):
                low = mid
            else:
                high = mid
        print("verified budget",low,"next search endpoint",high)


if __name__ == "__main__":
    main()
