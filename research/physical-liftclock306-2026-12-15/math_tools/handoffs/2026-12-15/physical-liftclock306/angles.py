"""Deterministic finite checks for HT1--11. All comparisons are exact."""
from fractions import Fraction as F
from math import comb


def check_scales():
    n, s, r, D, b = F(1, 12), F(17, 100), F(7, 40), F(19, 100), F(1, 1000)
    e, d, e1 = b - F(1, 2), -F(11, 50), -F(43, 100)
    d0 = e + 2*r - n
    assert 2*e1 + 4*r == -F(4, 25)
    assert -1 + 8*r - (r+3*n) == -F(1, 40)
    assert 2*r - (r+3*n) < 0
    assert 3*b+d0 < d and 6*b+r+d0 < 0 and 3*b+r+d < 0
    assert e < 2*d < e1 < -2*r
    assert 1 + 4*r < 2 and 2*s + 4*(r-s) < 2
    assert d+s < 0 and e+D+s < 0
    assert r-s == F(1, 200) and D-s >= 2*b == F(1, 500)
    assert F(1, 2)-s-4*n == -F(1, 300)
    assert n-s == -F(13, 150)
    direct_d = -F(141, 1000)-n
    direct_e1 = -F(89, 200)
    assert 3*b+d0-direct_d == -F(1, 200)
    assert 2*direct_d-direct_e1 == -F(11, 3000)
    assert e < direct_e1 and direct_e1+direct_d+3*r < 0
    assert direct_e1+direct_d+2*r+(n+3*r)/2 == -F(91, 6000)
    print("Scale margins, including thin J^2, verified.")


def lazy_mass(j, endpoint):
    # Choose axis counts (multinomial) and use 1-D central binomial walk.
    counts = [1] + [0]*j
    for i, x in enumerate(endpoint):
        nxt = [0]*(j+1)
        choices = [0 if a < abs(x) else comb(2*a, a+x) for a in range(j+1)]
        for t in range(j+1):
            nxt[t] = sum(comb(t, a)*choices[a]*counts[t-a]
                         for a in range(abs(x), t+1))
        counts = nxt
    return F(counts[-1], 16**j)


def check_walk():
    assert lazy_mass(1, (0, 0, 0, 0)) == F(1, 2)
    assert lazy_mass(1, (1, 0, 0, 0)) == F(1, 16)
    worst = F(1)
    tested = 0
    for s in (4, 5, 6, 8, 10, 12):
        for j in (s*s, (3*s*s)//2, 2*s*s):
            # Given four axis counts each endpoint mass decreases with |x_i|.
            p = lazy_mass(j, (s, s, s, 0))
            assert 0 < p < lazy_mass(j, (0, 0, 0, 0))
            worst = min(worst, s**4*p)
            tested += 1
    print("Lazy walk endpoint tests", tested, "minimum tested s^4 mass", float(worst))


def check_windings():
    # R = Ad(c + i y), S arbitrary product of rotations around j and k.
    # If h has real and i parts a,b then tr Ad((c+i y)^p h)=4(a c_p-b y_p)^2-1.
    # Pairing +/-p makes the calculation exact without complex arithmetic.
    tested = 0
    for h in range(1, 13):
        c, y = F(169-h*h, 169+h*h), F(26*h, 169+h*h)
        assert c*c+y*y == 1
        cp, yp, cumul = F(1), F(0), F(1)
        for P in range(1, 121):
            cp, yp = c*cp-y*yp, y*cp+c*yp
            cumul += 2*cp*cp
            if P < 16 or P*y < 4:
                continue
            count = 2*P+1
            bound = 1+2/(count*y)
            for a, b in [(F(1), F(0)), (F(0), F(1)), (F(15, 65), F(48, 65)),
                         (F(-24, 65), F(33, 65))]:
                actual = 4*(a*a*cumul+b*b*(count-cumul))/count-1
                assert actual <= bound <= F(3, 2)
                tested += 1
    print("Symmetric winding trace checks", tested)


def mul(a, b):
    return tuple(tuple(sum(x*y for x,y in zip(row, col))
                       for col in zip(*b)) for row in a)


def power(a, k):
    acc = ((1,0), (0,1))
    while k:
        if k % 2:
            acc = mul(acc, a)
        a = mul(a, a)
        k //= 2
    return acc


def trace(a):
    return a[0][0]+a[1][1]


def check_reflection():
    T = ((3,1), (1,2))
    A = ((1,2), (4,1))
    gram = mul(tuple(zip(*A)), A)
    tested = 0
    for D in range(1, 16):
        for R in range(4*D, 183):
            k = 1 << ((R//(2*D)).bit_length()-1)
            assert R < 4*k*D <= 2*R and k >= 2
            lhs = trace(mul(A, power(T,R-D)))**k
            rhs = (trace(mul(power(gram,k//2),power(T,R-k*D)))
                   * trace(power(T,R))**(k-1))
            assert lhs <= rhs
            tested += 1
    print("Dyadic reflection checks", tested)


if __name__ == "__main__":
    check_scales()
    check_walk()
    check_windings()
    check_reflection()
