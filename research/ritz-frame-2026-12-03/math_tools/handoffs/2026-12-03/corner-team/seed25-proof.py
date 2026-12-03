"""Independent half-wall checks. Standard library, read-only, no project imports."""
from fractions import Fraction as Q
from math import (asinh, atan, comb, cos, cosh, erf, exp, fsum, pi, sin,
                  sinh, sqrt)


def gauss(n, lo, hi):
    """Gauss-Legendre nodes and weights on an interval."""
    assert n % 2 == 0
    mid, half = (hi+lo)/2, (hi-lo)/2
    out = []
    for j in range(n//2):
        x = cos(pi*(j+0.75)/(n+0.5))
        for _ in range(16):
            p, q = 1., x
            for ell in range(2, n+1):
                p, q = q, ((2*ell-1)*x*q-(ell-1)*p)/ell
            slope = n*(p-x*q)/(1-x*x)
            dx = q/slope
            x -= dx
            if abs(dx) < 2e-16:
                break
        w = 2*half/((1-x*x)*slope*slope)
        out.extend(((mid+half*x, w), (mid-half*x, w)))
    return sorted(out)


def half(e, d, z, k, size=72, bound=16.):
    """Integrate the real-space half-line via its regularized sine kernel.
    e=1/sqrt(mT), d=delta/sqrt(m), z=s*sqrt(m). Only dimensionless inputs.
    Includes the smooth limit of the divided difference on the diagonal.
    """
    longitudinal = gauss(size, -bound, bound)
    mass, excess = [], []
    for r, wr in gauss(size//2, 0., bound):
        a = sqrt(1+(e*r)**2)
        row = []
        norm, odd = [], []
        for q, w in longitudinal:
            b = sqrt(1+e*e*(r*r+q*q))
            amp = exp(-(r*r+q*q)/(2*(1+b)))/sqrt(b)
            angle = z*q - d*asinh(e*q/a)/e + 0.5*atan(e*q/a)
            diag = z - d/b + 0.5*e*a/(b*b)
            norm.append(w*amp*amp)
            odd.append((w*amp)**2*diag)
            odd.append(2*w*amp*fsum(v*sin(angle-t)/(q-u) for u,t,v in row))
            row.append((q, angle, w*amp))
        mass.append(wr*r**(2*k+1)*fsum(norm))
        excess.append(wr*r**(2*k+1)*fsum(odd))
    return 0.5 + fsum(excess)/(2*pi*fsum(mass)), fsum(mass)


def graph(e, d, z, k):
    """Separate check using the rapidity Fourier transform and rank-one projection."""
    us = gauss(144, 0., 3.6)
    ws = gauss(144, 0., 36.)
    mass, pred = [], []
    for r, wr in gauss(56, 0., 22.):
        a = sqrt(1+(e*r)**2)
        data = [(u, (d*u-z*a*sinh(u))/e,
                 w*exp(-(a*cosh(u)-1)/(2*e*e))) for u,w in us]
        for omega, wo in ws:
            plus = fsum(v*cos(t-omega*u) for u,t,v in data)
            minus = fsum(v*cos(t+omega*u) for u,t,v in data)
            lam = exp(-pi*omega)
            weight = (2/(pi*e))*wr*r**(2*k+1)*wo
            mass.append(weight*(plus*plus+minus*minus))
            pred.append(weight*(minus+lam*plus)**2/(1+lam*lam))
    return fsum(pred)/fsum(mass), fsum(mass)


def taylor(e, d, z, k):
    y, n = 2*(z-d), 2*k+2
    pdf = exp(-y*y/2)/sqrt(2*pi)
    leading = 0.5*(1+erf(y/sqrt(2)))
    lin = pdf*e
    quad = pdf*e*e*(((2*n+1)*y-y**3)/8 + d*(n+4/3-y*y/3))
    return leading, leading+lin, leading+lin+quad


def exact_checks():
    # In the standard normal variable Y, twice the centered correction
    # b(Y/2) is C'(Y)-Y*C(Y). Expanding Phi(Y+e) adds -Y/2.
    for k in range(16):
        n = 2*k+2
        for d in (Q(-2), Q(0), Q(7, 5)):
            c = [d*(Q(n)+Q(4,3)), Q(2*n+5,8), -d/3, Q(-1,8)]
            derivative = [j*c[j] for j in range(1,4)] + [0,0]
            got = [v-w for v,w in zip(derivative, [0]+c)]
            want = [Q(2*n+5,8), -d*(n+2), -Q(2*n+8,8), d/3, Q(1,8)]
            assert got == want
    vals = [Q(1,2)+Q(comb(2*k+2,k+1), 2*4**(k+1)) for k in (0,8)]
    assert vals == [Q(3,4), Q(77691,131072)]
    print("massless delta=0, k=0,8:", *(str(x) for x in vals))


def main():
    exact_checks()
    for d,z,k in ((0.,0.,0), (0.65,0.2,2), (-0.25,0.1,8)):
        a,v = half(0.32,d,z,k,144,22.)
        b,w = graph(0.32,d,z,k)
        print(f"finite e=.32, d={d}, z={z}, k={k}: x={a:.12f}, graph={b:.12f}")
        assert abs(a-b) < 2e-8 and abs(v/w-1) < 2e-8
    for d,z,k in ((0.,0.,0), (0.65,0.2,2), (-0.25,0.1,8)):
        for e in (0.08,0.04,0.02,0.01):
            val,_ = half(e,d,z,k)
            check,_ = half(e,d,z,k,96,18.)
            a,b,c = taylor(e,d,z,k)
            print(f"e={e:.2f}, d={d}, z={z}, k={k}: p={val:.11f}, "
                  f"residual/e^3={(val-c)/e**3:+.6f}")
            assert abs(val-check)<2.e-10
            assert abs(val-c) < (2*k+5)*e**3
            if e <= 0.02:
                assert abs(val-b) < abs(val-a)
                if d:
                    assert abs(val-c) < abs(val-b)
    print("Exact polynomial checks and numerical comparisons OK (not interval bounds).")


if __name__ == "__main__":
    main()
