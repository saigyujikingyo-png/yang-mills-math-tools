"""Exact finite checks for Axis.md. Run with python3 -IB axis.py."""
from fractions import Fraction as F
from math import comb, factorial, atan, pi, log
import random
from collections import Counter

counts = Counter()


def choose(a, j):
    value = F(1)
    for i in range(j):
        value *= (a - i) / F(i + 1)
    return value


def direct_cosine(n, freq, degree):
    # Real and imaginary Taylor coefficients of exp(i freq b/[N(1+b)]).
    # (1+b)^2 f' = i(freq/N) f.
    c, s = [F(1)], [F(0)]
    for i in range(degree):
        c.append((-F(freq, n)*s[i] - 2*i*c[i] - max(i-1,0)*c[i-1])/(i+1))
        s.append(( F(freq, n)*c[i] - 2*i*s[i] - max(i-1,0)*s[i-1])/(i+1))
    return c


def check_taylor():
    for n in [5, 13, 37]:
        for k in [-5, 0, 2, 113]:
            cosine = direct_cosine(n, k, 16)
            for exponent in [F(-1), F(0), F(2), F(7), F(1,2), F(-3,4)]:
                # F(b,t) = (Y/N)^exponent cos(k b/Y), Y=t(1-b^2).
                # k includes the angular unit for this polynomial identity.
                def angle(l):
                    return (-1)**l * F(k,n)**(2*l) / factorial(2*l)

                def jet(i, j):
                    # Coefficient of b^i (t-N)^j.
                    if i % 2:
                        return F(0)
                    return sum(
                        angle(l)*choose(exponent-2*l, j)/n**j *
                        (-1)**(i//2-l)*choose(exponent-2*l, i//2-l)
                        for l in range(i//2+1)
                    )

                for p in range(1, 9):
                    r = 2*p
                    direct = sum(choose(exponent,j)*cosine[r-j] for j in range(r+1))
                    by_length = sum(angle(l)*choose(exponent-2*l,r-2*l)
                                    for l in range(p+1))
                    by_shear = jet(r,0) + sum(
                        comb(r-i-1,j-1) * n**j * jet(i,j)
                        for i in range(r) for j in range(1,r-i+1)
                    )
                    assert direct == by_shear == by_length
                    counts["Taylor (5) and (6)"] += 1
                    if k and p>1:
                        assert direct != direct-angle(p)
                        counts["top coefficient"] += 1


def check_forward_difference():
    for m in range(1,9):
        for i in range(m+1):
            j = m-i
            for r,s in [(i,j),(i-1,j+1),(i+1,j-1),(i+1,j),(i,j+1)]:
                if min(r,s)<0:
                    continue
                step = F(1,13)
                value = sum(
                    (-1)**(m-u-v)*comb(i,u)*comb(j,v) *
                    (u*step)**r*(v*step)**s
                    for u in range(i+1) for v in range(j+1)
                ) / step**m
                if (r,s)==(i,j):
                    target = factorial(i)*factorial(j)
                elif r+s==m+1:
                    target = factorial(r)*factorial(s)*step*(i if r>i else j)/2
                else:
                    target = 0
                assert value == target
                counts["mixed forward difference"] += 1


def check_shift():
    rng = random.Random(426)
    for _ in range(1000):
        n = rng.randrange(5,301)
        b = F(rng.randrange(-9,10),100)
        t = n/(1-b)
        a,c = (1,b), (b,1)
        moved = tuple(t*(c[i]-a[i])+n*a[i] for i in [0,1])
        assert moved == (0,n*(1+b)) and moved[1] == t*(1-b*b)
        counts["periods"] += 1
        y = n + F(rng.randrange(0,1000),1000)
        ell = rng.randrange(1,10)
        d = rng.randrange(1,20)
        x = F(rng.randrange(0,1001),1000)*(ell+d)*y
        mu = ell*y - x
        ratio = 1 + 2*(y-n)/n
        for xnew in (x/ratio,x*ratio):
            new_mu = ell*n - xnew
            assert abs(new_mu-mu) <= ell+3*(ell+d)
            counts["Transfer (6)"] += 1
        z = F(rng.randrange(-50,51),100)
        coeffs = (1,z,-z*z/(z-1))
        assert sum(coeffs) == 1/(1-z)
        assert 1-z**3/(z-1)*x*x*(1-x) == (1-z*x)*sum(
            coeffs[i]*x**i for i in range(3))
        counts["platform subtraction"] += 1


def check_rates():
    assert 4/pi*atan(1/4)<.5
    for y in [5,7,10,15,32,61,120,240,1024]:
        assert 4/pi*atan(1/(4*y)) < 1/y
        counts["harmonic measure"] += 1
        # h=ceil(exp(y^2)), k=ceil(exp(y)), mu=-y.
        # log k in [y, y+exp(-y)], log h >= y^2.
        for p in range(1,9):
            log_m_upper = log(2)+(2*p-1)*y+2*p/y
            assert log_m_upper <= (1+2*p)**4*y
            if y >= 4*p:
                assert log_m_upper-y*y <= -y
                assert log_m_upper <= 2*p*y*y/log(2+y*y)
                counts["large-platform scalar example"] += 1
    # For normalized weights with log Z>=aY and H<=C(1+Y)Z,
    # check the sign when the H factor is absorbed.
    for y in [5,13,65,357]:
        for delta in [F(1,10),F(1,3),F(3,5)]:
            for a in [F(0),F(1,7),F(9)]:
                for z in [a*y,1+a*y,y*y+a*y]:
                    assert (a+delta)*y+(delta-1)*z <= (1+a)*delta*y
                    counts["normalization"] += 1


def weights_abscissae(point_count, derivative):
    # Coefficients of the derivative at zero of the cardinal polynomials.
    weights = []
    for center in range(point_count):
        polynomial, denominator = [1], 1
        for j in range(point_count):
            if j == center:
                continue
            polynomial = [-j*a+b for a,b in zip(polynomial+[0],[0]+polynomial)]
            denominator *= center-j
        weights.append(F(factorial(derivative)*polynomial[derivative],denominator))
    return weights


def check_quantitative():
    for m in range(1,9):
        size = 4*m
        step = F(1,37)
        jets = []
        for order in range(m+1):
            weights = weights_abscissae(size, order)
            jets.append([sum(w*(step*j)**d for j,w in enumerate(weights))/step**order
                         for d in range(size)])
        for i in range(m+1):
            j = m-i
            for u in range(size):
                for v in range(size-u):
                    target = factorial(i)*factorial(j) if (u,v)==(i,j) else 0
                    assert jets[i][u]*jets[j][v] == target
                    counts["Lagrange tensor moments"] += 1
        assert F(1,2)-F(m,2*size) == F(size-m,2*size) == F(3,8)
        assert F(3,8)-F(1,24)==F(1,3)
    for n in [5,10,100,10**4,10**6,10**12]:
        for b in [.6, 5, n**.45, n**.75, n/3, 3*n, n**2, 1e18]:
            delta = min(.125,max(n**(-.25),b/n))
            q = n**.75+b*log(2+n/b)
            loss = n*delta+delta**(-3)+b*log(2+1/delta)
            assert loss <= 250*q
            counts["contour optimization"] += 1
            for y in [n*.75,n*1.25]:
                assert y**.75+b*log(2+y/b)<=2*q
                counts["relative disk growth"] += 1
    for delta in [2.**(-k) for k in range(3,17)]:
        for r in [.1,.5,.9,1.0,1.25,3.0]:
            f = r*r*(1-r)
            if abs(f)>delta/2:
                count_upper = 4/delta**2
                assert 3*count_upper*2*(delta**3/48) < delta
                counts["cubic exclusion size"] += 1
    for p in range(1,9):
        for l in [1, 2, 10, 300, 3000, 10**5, 10**11]:
            for radius in [1,3,10,10**4]:
                # max_{x>0} x log(2R) - x log(x)/3 = (2R)^3/(3e).
                assert l*log(2*p*radius)-l*log(l)/3 <= (p*radius)**3
                counts["coefficient tail"] += 1
        for log_h in [1, 10, 1e3, 1e8, 1e55, 1e215]:
            b = log_h/log(2+log_h)
            cutoff = 64*(1+p)*(1+b)
            assert (p+1)*log_h <= cutoff*log(2+cutoff)/24
            counts["factorial cutoff"] += 1


if __name__ == "__main__":
    check_taylor()
    check_forward_difference()
    check_shift()
    check_rates()
    check_quantitative()
    for item,n in sorted(counts.items()):
        print(item, n)
    print("all checks passed", sum(counts.values()))
