"""Finite checks for Rotation413. Only standard-library modules are used."""
import cmath
import math
from fractions import Fraction as Q
from random import Random

tau = 0.1
tilt = 8
pi = math.pi
rng = Random(413)


def assert_close(x, y, tol=3e-10):
    assert abs(x-y) <= tol * (1 + abs(x) + abs(y)), (x, y)


def roots_of(u, m):
    if u == 0:
        return [0j]*m
    v = cmath.log(u)
    return [cmath.exp((v+2j*pi*k)/m) for k in range(m)]


def packet(n, b):
    branches = []
    for u, k in ((b*b, 0), (1j*tau*b/math.sqrt(n), 1),
                 (-1j*tau*b/math.sqrt(n), -1)):
        for x in roots_of(u, n*n):
            branches.append((1-n+n*x, k))
    return branches


def Aj(n, t, j):
    m = n*n
    return m*math.exp(-n*t+m*j*math.log(n*t)-math.lgamma(m*j+1))


def shifted_formula(n, t, b, phase):
    w = cmath.exp(1j*phase)
    v = 1j*tau*b/math.sqrt(n)
    return sum(Aj(n,t,j)*(b**(2*j)+w*v**j+w.conjugate()*(-v)**j)
               for j in range(65))


def direct_sum(n, t, b, phase):
    return sum(cmath.exp(t*(s-1) + 1j*k*phase) for s,k in packet(n,b))


def mixed_coefficients(n, N):
    a1, a2 = Aj(n,N,1), Aj(n,N,2)
    return -2*tilt*N+2*a1-4*tau**2*a2/n, 4*pi*tau*a1/math.sqrt(n)


def coalescing_pair(m, q, N):
    # Integer traces of a split pair and one reciprocal-step residue.
    w = Q(1,q)
    t = Q(N)-w
    mth = t**m
    # A polynomial in N of degree m has vanishing (m+1)-st difference.
    assert sum((-1)**j*math.comb(m+1,j)*(t+j)**m
               for j in range(m+2)) == 0
    assert sum((-1)**j*math.comb(m,j)*(t+j)**m
               for j in range(m+1)) == (-1)**m*math.factorial(m)
    assert mth > 0


def det_factor(s, v):
    return (1-v)*cmath.exp(sum(v**i/i for i in range(1,s)))


def determinant_check(q):
    rho = complex(rng.uniform(-0.85,0.85),rng.uniform(-0.35,0.35))
    y = complex(rng.uniform(-0.8,0.8),rng.uniform(-0.2,0.2))
    assert_close(math.prod(det_factor(3*q, y*rho*cmath.exp(2j*pi*k/q))
                           for k in range(q)), det_factor(3,(y*rho)**q))


def main():
    counts = {}
    for q in range(1,25):
        for _ in range(8):
            determinant_check(q)
            counts["R4"] = counts.get("R4",0)+1
        for m in range(1,18):
            coalescing_pair(m,q,11)
            counts["pole"] = counts.get("pole",0)+1
    for p in range(2,10):
        for _ in range(60):
            r = Q(rng.randrange(-15,16),17)
            z = Q(rng.randrange(-15,16),19)
            zeta = z**(p+1)/(z-1)
            poly = sum((z*r)**k for k in range(p+1))-zeta*r**p
            assert (1-z*r)*poly == 1-zeta*r**p*(1-r)
            counts["M12"] = counts.get("M12",0)+1
    for n in range(5,40):
        for _ in range(20):
            v,a,c,d1,d2 = [Q(rng.randrange(-150,151),23) for _ in range(5)]
            bb,bu,uu,u = n*n*d2-v,c-n*d2,d2-a,-d1
            assert bb+2*n*bu+n*n*uu == -v+2*n*c-n*n*a
            assert bu+n*uu-u == c-n*a+d1
            counts["M15"] = counts.get("M15",0)+1
    for n in (8,13,19,24):
        for b in (0,0.21,-0.32,0.3+0.15j):
            for t in (3,n-0.13,n,n+0.23,2*n,3*n+0.1):
                for phase in (2*pi*t,0.43,-2.1):
                    check = shifted_formula(n,t,b,phase)
                    direct = direct_sum(n,t,b,phase)
                    assert_close(check,direct)
                    if not complex(b).imag:
                        assert 1+check.real > 0.5
                    counts["P1"]=counts.get("P1",0)+1
        for q in (1,2,3,5,12,31,64,101):
            b = 0.29
            for N in (n,n+1,2*n):
                t = N-1/q
                x = direct_sum(n,t,b,2*pi*t)-direct_sum(n,t,-b,2*pi*t)
                y = 0j
                for s,k in packet(n,b):
                    z = s-1
                    left, right = (cmath.exp((z+2j*pi*j)/q) for j in (k,-k))
                    assert_close(left**q, cmath.exp(z))
                    assert_close(right**q, cmath.exp(z))
                    y += cmath.exp(z*N)*(1/left-1/right)
                assert_close(x,y)
                counts["R9"]=counts.get("R9",0)+1
        for N in (n-1,n,n+1,2*n,3*n):
            bb,u = mixed_coefficients(n,N)
            # Remove the exponential and the constant terms before differences.
            def trace(t,b):
                return shifted_formula(n,t,b,2*pi*t).real
            h = 1e-4
            gbb = (trace(N,h)+trace(N,-h)-2*trace(N,0))/(h*h)-2*tilt*N
            gbt = sum(i*j*trace(N+i*h,j*h) for i in (-1,1)
                      for j in (-1,1))/(4*h*h)
            assert_close(gbb,bb,2e-6)
            assert_close(-gbt,u,2e-6)
            assert bb < -4*N
            counts["P2"]=counts.get("P2",0)+1
    for n in (40,80,160,320,640,1280):
        gamma=1.5
        m = n**2
        rho=math.exp((-gamma*n+math.log(tau)-0.5*math.log(n))/m)
        large = 0
        for j in range(math.ceil(n**1.5/(2*pi))):
            theta=(2*pi*j+pi/2)/m
            s=1-n+n*rho*cmath.exp(1j*theta)
            if abs(math.sin(s.imag)) >= 0.5:
                assert s.real > -gamma-1
                large += 1
        assert large > 0.055*n**1.5
        _,u = mixed_coefficients(n,n)
        ratio = u / (math.ceil(math.exp(n/3))*math.exp(-n)+2+3*m*math.exp(-m))
        assert abs(ratio/math.sqrt(n)-math.sqrt(2*pi)*tau) < 5e-5
        print(f"n={n:4d}  count={large:5d}  u_n/(Z(n)*sqrt(n))={ratio/math.sqrt(n):.7f}")
    print("passed",counts)


if __name__ == "__main__":
    main()
