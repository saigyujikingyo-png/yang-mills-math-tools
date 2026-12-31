"""Finite checks for Omni.md. Run with python3 -IB check.py."""
from collections import defaultdict
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product
from math import (cos, cosh, exp, factorial, floor, fsum, gcd, hypot, isqrt, lcm,
                  log, log1p, pi, prod, sqrt)
from random import Random


def grid_checks():
    count = 0
    for D in range(5, 9):
        stride = factorial(D)
        root = (2*D**2)**5 * stride * 128
        Y = root**2
        for s in (1, 2, 31, root//2, root):
            lo = Y//(2*D*D*s)
            moduli = [1+stride*j for j in range((lo+stride-1)//stride,
                                                (lo+stride-1)//stride+60)]
            assert 2*D*D*s*min(moduli) >= Y and D*D*s*max(moduli) <= Y
            for i in range(len(moduli)-4):
                window = moduli[i:i+5]
                assert all(gcd(q, stride) == 1 for q in window)
                assert all(gcd(q, r) == 1 for q in window for r in window if q != r)
                assert prod(window) > Y**2
                q = window[0]
                for t in (s, Fr(3*s, 2), 2*s):
                    for d in (q, D+1):
                        sides = [(d*t, Fr(Y,d)), (D*t, Fr(Y,D)), (D*d*t, Fr(Y,D*d))]
                        assert all(a*b == t*Y and min(a,b) >= D*s for a,b in sides)
                        count += 1
    return count


def kernel_checks():
    count = 0
    for e in range(30, 78):
        for n in (2**e, 2**e+158):
            m = n//8
            d = isqrt(n * 512**2 - 1)+1
            h = n//(4*d)
            assert h >= 1 and 2*(m-1)+h*(d-1) <= n
            # pi < 22/7. Test the tail and the mass on |angle| <= 1/n.
            assert (32*22)**2*n*4 < (7*d)**2
            assert 2*m*m < n*n
            assert 2*h*d*d < n*n
            count += 1
    def convolution(a,b):
        z = [0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                z[i+j] += x*y
        return z
    # Direct Fourier coefficients for the same product, at small kernel orders.
    for m,d,h in product(range(3,10), range(2,9), range(1,6)):
        z = [1]
        for r in [m, m]+[d]*h:
            z = convolution(z, [r-abs(i) for i in range(1-r,r)])
        assert z == z[::-1]
        assert len(z)//2 == 2*(m-1)+h*(d-1)
        assert sum(z) == m**4*d**(2*h)
        assert max(z) == z[len(z)//2] > 0
        count += 1
    return count


def moments_and_thresholds():
    rnd = Random(479)
    count = 0
    for n in (4, 8, 12, 16):
        for _ in range(32):
            # xi = y**n. The moment combinations are exact rationals.
            ys = [Fr(1)] + [Fr(rnd.randrange(1,21), 20) for _ in range(7)]
            coeff = [rnd.randrange(-10,11) for _ in range(n+1)]
            left = sum(y**n * sum(c*y**j for j,c in enumerate(coeff)) for y in ys)
            right = sum(c*sum(y**(n+j) for y in ys) for j,c in enumerate(coeff))
            assert left == right
            count += 1
            threshold = Fr(1,2)
            qs = (11,13,17,19)
            q0 = qs[rnd.randrange(len(qs))]
            for q in qs:
                y1 = [y**n for y in ys]
                y2 = [Fr(rnd.randrange(1,21),20)**n for _ in range(6)]
                cut = sorted({threshold, Fr(1), *(w for w in y1+y2 if w >= threshold)})
                for low,high in zip(cut,cut[1:]):
                    b = (low+high)/2
                    a = sum(y>=b for y in y1)
                    c = sum(y>=b for y in y2)
                    assert a >= 1 and q*abs(c-Fr(q0,q)*a) >= min((q0*a)%q,(-q0*a)%q)
                    count += 1
    return count


def large_power_checks():
    count = 0
    rnd = Random(10479)
    for K in range(1,6):
        for n in (4, 8, 12, 16):
            for _ in range(7):
                comp = [Fr(rnd.randrange(1,11),5) for _ in range(K)]
                table = [Fr(rnd.randrange(1,11),5) for _ in range(K+2)]
                coeff = [1]
                for b in comp*2:
                    coeff = [a-b*c for a,c in zip([0]+coeff, coeff+[0])]
                def power(j):
                    return sum(z**j for z in table)-sum(b**j for b in comp)
                direct = sum(z**n*prod((z-b)**2 for b in comp) for z in table)
                assert direct == sum(c*power(n+j) for j,c in enumerate(coeff))
                assert direct >= 0
                # Polynomial interpolation of z**(-n/2) at distinct big points.
                big = sorted({z for z in comp+table if z>1})
                def P(z):
                    return sum(b**(-n//2)*prod((z-a)/(b-a) for a in big if a != b)
                               for b in big)
                for values in (table, comp):
                    assert sum(z**n*P(z)**2 for z in values) >= sum(z>1 for z in values)
                    assert all(z**n*P(z)**2 == 1 for z in values if z>1)
                count += 1
    return count


def occupation_checks():
    """Cycle recurrence j h_j=sum_{v=1}^j tr(X^v) h_{j-v}, by characters."""
    modes = [((1,1,0),Fr(1,2)), ((0,-1,0),Fr(1,3)), ((-1,0,1),Fr(2,5)),
             ((1,0,-1),Fr(3,7)), ((1,1,0),Fr(1,2))]
    count = 0
    for q in range(2,10):
        zero = (0,0,0)
        for power in (1,2,3):
            series = [{zero:Fr(1)}]
            for j in range(1,7):
                lhs, rhs = defaultdict(Fr), defaultdict(Fr)
                for v in range(1,j+1):
                    for label, weight in modes:
                        for k,h in series[j-v].items():
                            row = tuple((u+v*b)%q for u,b in zip(k,label))
                            rhs[row] += weight**(power*v) * h / j
                for occ in product(range(j+1), repeat=len(modes)):
                    if sum(occ)!=j:
                        continue
                    row = tuple(sum(m[0][axis]*a for m,a in zip(modes,occ))%q
                                for axis in range(3))
                    lhs[row] += prod(m[1]**(a*power) for m,a in zip(modes,occ))
                assert lhs == rhs
                series.append(dict(lhs))
                count += len(lhs)
    return count


LABELS = ((0,0),(1,0),(-1,0),(0,1),(0,-1))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def add(a,b,c=1):
    return tuple(x+c*y for x,y in zip(a,b))


def scale(a,c):
    return tuple(c*x for x in a)


def real_log_bose(r,w):
    return -0.5*log1p(r*r-2*r*cos(2*pi*w))


@lru_cache(maxsize=1024)
def B(M,S=1.,angle=0.):
    """Rapidity quadrature for B_M(S,eta). Integrand even on the real line."""
    def f(t):
        E = M*cosh(t)
        return E*real_log_bose(exp(-S*E),angle)
    step = 0.018
    return step/pi*(f(0)/2+fsum(f(i*step) for i in range(1,450)))


def log_Z(M,u,S,theta,psi,xi):
    def at(label):
        x = dot(psi,label)
        phases = dot(xi,label)
        N = 3+int(abs(x)+50*S/(2*pi*u))
        return u*B(M,S,x)+fsum(real_log_bose(exp(-u*hypot(M,2*pi*(k-x)/S)),
                                              k*theta+phases) for k in range(-N,N+1))
    return fsum(at(L) for L in LABELS)


def transform(u,S,theta,psi,xi,A):
    """Euclidean cycle change and decomposition into a new thermal trace."""
    a,b,c,d = A
    assert abs(a*d-b*c)==1
    alpha = add(xi,psi,theta)
    E,F = (u,theta*S), (0.,S)
    E1,F1 = add(scale(E,a),F,b), add(scale(E,c),F,d)
    alpha1,beta1 = add(scale(alpha,a),psi,b), add(scale(alpha,c),psi,d)
    S1 = hypot(*F1)
    theta1 = dot(E1,F1)/S1**2
    return u*S/S1, S1, theta1, beta1, add(alpha1,beta1,-theta1)


def rotations():
    count = 0
    largest = 0.
    for M,(u,S),theta,psi,xi in product(
            (1.25,3.25), ((1.,2.),(1.25,1.75),(sqrt(2),3/sqrt(2))),
            (0.,1/3,-2/5), ((0.,0.),(1/3,-1/5)), ((0.,0.),(.125, .2))):
        value = log_Z(M,u,S,theta,psi,xi)
        for A in ((0,1,1,0), (1,2,0,1), (1,0,1,1), (2,-1,3,-2), (-1,1,2,-3)):
            other = log_Z(M,*transform(u,S,theta,psi,xi,A))
            largest = max(largest,abs(value-other))
            assert abs(value-other)<2e-10
            count += 1
        for v in ((1,0),(-1,2)):
            other = log_Z(M,u,S,theta,add(psi,v,-1),add(xi,v,theta))
            largest = max(largest,abs(value-other))
            assert abs(value-other)<2e-10
            count += 1
    for q in range(2,10):
        S = q*1.2
        psi = (1/5,-1/7)
        for p in range(1,q):
            if gcd(p,q)!=1:
                continue
            d = pow(p,-1,q)
            for v in ((0,0),(1,0),(0,1),(2,-3)):
                value = log_Z(2.,1.,S,p/q,psi,scale(v,1/q))
                other = log_Z(2.,S/q,q,d/q,(0,0),scale(add(psi,v,d),1/q))
                largest = max(largest,abs(value-other))
                assert abs(value-other)<2e-10
                count += 1
    return count,largest


def asymptotic_checks():
    count = 0
    a = 1/20
    assert 2*B(1.)>4*a
    limits = []
    for x in (6,8,10,12,16,24,32,48,64,96,128,192,256,384,512):
        T = exp(x)
        M = x+log(x)/2
        coeff = T*B(M)
        limits.append(coeff)
        assert coeff < 0.53 and coeff > 1/sqrt(2*pi)
        if x <= 32:
            for s in (1,x,T**0.25,sqrt(T)):
                eps = log(16)/s
                k = floor(T/(2*pi)*sqrt(2*M*eps+eps*eps))
                ratio = (2*k+1)/(T*sqrt(x/s))
                assert 0.7<ratio<1.1
                assert (2*pi*k/T)**2 <= 2*M*eps+eps**2+1e-12
                count += 1
    assert abs(limits[-1]-1/sqrt(2*pi)) < .002
    return len(limits),count,limits[-1]


def spectral_readout():
    count = 0
    for Y in (10**n+23 for n in range(1,45)):
        Q = int(4*log(Y))+1
        moduli = range(Q,2*Q)
        assert lcm(*moduli)*factorial(Q-1)>=prod(moduli)
        assert prod(moduli)>=2**(Q-1)*factorial(Q-1)
        assert 2**(Q-1)>Y**2
        for k in (1, Y, Y**2, Q*(Q+1), Y*(Y-1)):
            if k>Y**2:
                continue
            q = next(q for q in moduli if k%q)
            assert 1-cos(2*pi*(k%q)/q) >= 8/q**2-1e-14
            count += 1
    # An exact finite toy mass comparison, with repeated entries and zero modes.
    for D in (3,5,10):
        for t in range(3,12):
            for j in range(1,10):
                x = Fr(j,50)
                y = x/D**2
                # Truncated exponential difference, all terms nonnegative.
                poly = sum((x**n-y**n)/factorial(n) for n in range(1,t+1))
                assert (1-Fr(1,D**2))*x<=poly<=2*x
                count += 1
    return count


if __name__ == "__main__":
    print("modulus and area checks",grid_checks())
    print("kernel checks",kernel_checks())
    print("moment and threshold checks",moments_and_thresholds())
    print("large-power polynomial checks",large_power_checks())
    print("occupation coefficient checks",occupation_checks())
    print("rotations and changes of representative, largest log error",rotations())
    print("pressure, window counts and last scaled pressure",asymptotic_checks())
    print("spectral readout checks",spectral_readout())
