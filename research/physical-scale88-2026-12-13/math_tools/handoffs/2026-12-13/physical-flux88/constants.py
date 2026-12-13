"""Integer certificates for the magnetic-phase test. Decimal output is for reading only."""
from fractions import Fraction as F
from math import isqrt

Q = 8
POWERS = [1] + [j*j for j in range(1-Q, Q+1) if j]
EVEN = [1] + [j*j for j in range(1-Q, Q+1) if j and j % 2 == 0]
LOW = [(4,34282),(5,39825),(6,45344),(7,48941),(8,51353),(9,54452),
       (10,56958),(12,59607),(16,64095),(20,67349),(24,69238),
       (32,70498),(40,72332),(48,73562),(64,75123),(80,76074),
       (96,76714),(128,77523),(160,78012),(256,78751)]


def poly(x, ns):
    return sum(x**n for n in ns)


def above_root(test, bits=28):
    lo, hi = F(0), F(1)
    assert not test(lo) and test(hi)
    for _ in range(bits):
        mid = (lo+hi)/2
        if test(mid):
            hi = mid
        else:
            lo = mid
    return lo, hi


def fee(k, d, m):
    """Sup of 2 y^(m-1) (k-d sum_even y^j). Bound maximizer in a dyadic cell."""
    def full(x):
        return d*poly(x, POWERS) >= k

    def negative(x):
        return d*sum((m-1+n)*x**n for n in EVEN) >= (m-1)*k
    lo, hi = above_root(lambda x: full(x) or negative(x))
    # hi is the smaller of the two thresholds rounded up
    assert d*poly(lo, POWERS) < k and not negative(lo)
    assert full(hi) or negative(hi)
    return 2*(k-d*poly(lo, EVEN))*hi**(m-1)


def one_circle(m, k):
    n = int(k)
    rhs = n + (k-n)**m + 56*(k/8)**m + 3*fee(k,2,m) + 13*fee(k,4,m)
    assert rhs < 8, (m, float(rhs))
    return (n+(k-n)**2)/k**2


def up(x, bits=160):
    n = 2**bits
    return F(-(-x.numerator*n//x.denominator), n)


def sqrt_up(x, bits=160):
    n = 2**bits
    return F(isqrt(x.numerator*n*n//x.denominator)+1,n)


def double(k, m):
    assert k in (8, F(17,2)) and m >= 8
    p = F(33,32)
    assert k**29 < F(37,4)**28
    z = [F(7,8), F(2,3), F(2,5)]
    for d, x in zip([2,4,8], z):
        assert d * poly(x, POWERS) > F(37,4)
    h = up(F(37,2)*(z[0]**(m-1)+2*z[1]**(m-1)+z[2]**(m-1)))
    t = up(k*(F(k)/9)**(m-1))
    tp = up(k*(F(k)/9)**(int(p*m)-1))
    def both(t,tp):
        # 9/8 > (K/8)^(p-1).
        b1 = sqrt_up(112*(7*h+8*tp+p*F(9,8)*t)/(p*(p-1)))
        if t+7*h/8 > 1:
            return F(7)
        b2 = 7*((8*t/7+2*h)/(F(3,4)*(p-1))+h)+t
        return up(min(F(7),max(b1,b2)))
    b = both(t,tp)
    if k == 8:
        for _ in range(6):
            tm = up(min(t*b/8,b**m if b<1 else t))
            tpm = up(min(tp*b/8,b**int(p*m) if b<1 else tp))
            b = min(b,both(tm,tpm))
    if b >= 1:
        return b, None
    # 1-(1-b)^(1/m) <= b/[m(1-b)].
    d = min(b, b/(m*(1-b)))
    return b, 7*d*d/(8*(8-d)**2)


def main():
    for m,n in LOW:
        k = F(n,10000)
        u = one_circle(m,k)
        print(f"m>={m:3d}  K>{float(k):.4f}  P<{float(up(u,34)):.10f}")
        if m == 9:
            assert u < F(17533,100000)
    for m in (64,80,96,112,128,160,192,224,256,320,384,512,768,1024):
        x,y = double(8,m)
        z,_ = double(F(17,2),m)
        print(f"m>={m:4d}  B8={float(x):.6g}  excess={float(y) if y is not None else None}  B8.5={float(z):.6g}")


if __name__ == "__main__":
    main()
