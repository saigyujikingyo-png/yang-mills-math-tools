"""Check the finite-circle mode ratios and a reversible thermal masking example."""
from fractions import Fraction as F
from itertools import product
from math import cos, pi, sin, sinh, log


def ising_circle():
    tests = 0
    for size in (4, 6, 8):
        half = size // 2
        for s in (F(1, 4), F(3, 5), F(9, 10)):
            total = F(0)
            corr = [F(0)]*size
            for spins in product((-1, 1), repeat=size):
                weight = F(1)
                for i in range(size):
                    weight *= (1+s*spins[i]*spins[i-1])/2
                total += weight
                word = [F(spins[i]+spins[(i+1)%size],2) for i in range(size)]
                for i in range(size):
                    corr[i] += weight*word[0]*word[i]
            assert total == 1+s**size
            corr = [x/total for x in corr]
            S0 = sum(corr)
            SH = sum((-1)**i*x for i,x in enumerate(corr))
            assert SH == 0
            assert size*corr[half]/S0 == half*(1/s-s)/(s**(-half)-s**half)
            for j in range(1, half):
                sj = sum(float(x)*cos(2*pi*j*i/size) for i,x in enumerate(corr))
                u = float((1-s)**2/(2*s))
                a = 1-cos(pi*j/half)
                q = cos(pi*j/size)**2*u/(u+a)
                assert abs(sj/float(S0)-q) < 3e-15
                tests += 1
    return tests


def mode_example(size, mode, t):
    h = size // 2
    zeta = t/h
    u = 2*sinh(zeta/2)**2
    q = cos(pi*mode/size)**2 * u/(u+2*sin(pi*mode/size)**2)
    return dict(j=mode, H_zeta=t, Dj_over_D0=q, Y_over_D0=h*sinh(zeta)/sinh(t))


def thermal_mask(size):
    L = size
    s = 1-F(1,L*L)
    fast = F(1,2)
    states = L**8+2
    Z = 1+(states-1)*s**L
    def corr(j):
        slow_trace = ((s**j+s**(L-j))/2+s**L)/Z
        return 2*L*slow_trace+(fast**j+fast**(L-j))/(1+fast**L)
    def vacuum(j):
        return L*s**j+fast**j
    inverse = L*(1/s-s)+(1/fast-fast)
    assert inverse < 3 and vacuum(0)-vacuum(2) >= F(3,4)
    assert F(0) <= corr(0)-corr(2) < 3
    assert 2*L*(1+s**L)/Z <= F(6, L**7)
    assert vacuum(2) > L/2 and corr(2) < 1
    assert Z*(1+fast**L) <= 3*states
    # Twenty evenly spaced insertions up to integer rounding. Y exchanges the
    # symmetric and antisymmetric states of the first two labels.
    gaps = [L*(j+1)//20 - L*j//20 for j in range(20)]
    arms = [s**j for j in gaps]
    from math import prod
    trace20 = sum(prod((1+x)/2 if (i%2)==parity else x for i,x in enumerate(arms))
                  for parity in (0,1))
    assert trace20 >= 2*s**L and trace20 >= 2- F(2,L)
    return dict(slow_twenty_point=float((2*L)**10*trace20/Z), size=L, vacuum_W2=float(vacuum(2)), circle_W2=float(corr(2)),
                circle_mid=float(corr(L//2)), inverse_vacuum=float(inverse),
                p0=float(1/(Z*(1+fast**L))))


def direct_mask():
    # Vary the spectator dimension independently to check the trace formula on a small matrix.
    import numpy as np
    n=7
    s=F(15,16)
    omega=np.sqrt([.25,.25]+[.5/(n-2)]*(n-2))
    op=float(s)*np.eye(n)+(1-float(s))*np.outer(omega,omega)
    y=np.diag([1.,-1.]+[0.]*(n-2))
    for L in (4,6,10):
        for j in range(L+1):
            tr=np.trace(np.linalg.matrix_power(op,j)@y@np.linalg.matrix_power(op,L-j)@y)
            assert abs(tr-float((s**j+s**(L-j))/2+s**L)) < 1.e-13


def checks():
    direct_mask()
    examples = {}
    for size in (128, 4096, 65536):
        base = log(size)
        j = int(2*base)
        examples[str(size)] = mode_example(size, j, 25/8*base+2*log(base))
        m = mode_example(size, int(base*base), (25/8+6)*base)
        assert m["Y_over_D0"]/m["Dj_over_D0"] < size**(-25/8)
    return dict(ising_modes=ising_circle(), critical_modes=examples,
                thermal_mask=[thermal_mask(n) for n in (4,8,16,32,64,128)])


if __name__ == "__main__":
    print(checks())
