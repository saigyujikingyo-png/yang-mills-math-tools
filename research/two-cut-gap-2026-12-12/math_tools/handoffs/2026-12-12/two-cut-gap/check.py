"""Exact scalar and finite-rank cross-checks for the two Wilson cut surfaces.

Run with python3 -B check.py. Uses SymPy. No files are written.
Fractions or symbolic identities certify the inequalities, floats just print.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod, isqrt
import json
from pathlib import Path
import sys
import sympy as sp


def identities():
    l, q, v, u, t, b = sp.symbols("l q v u t b", real=True)
    z = 1+2*l
    assert sp.expand(4*z*(1+l)-2*z-z**2-z**2) == 0
    assert sp.expand(4*l*(1+l)**3 - (z**2-1)*(1+l)**2) == 0
    assert sp.expand(z**2-(1+l)**3-l*(1+l-l**2)) == 0
    G = sp.Matrix([[1, q], [q, q**2]])
    assert sp.expand((sp.Matrix([[1,-q],[-q,q**2]])-G)[0,1]+2*q) == 0
    # Gaussian equality and the sign of the q-dependent Schur remainder.
    assert sp.simplify(4*q*(1+l)-2*q-q**2-z**2+(q-z)**2) == 0
    r = sp.symbols("r", positive=True)
    c = (1-r)/(2*r)
    assert sp.cancel(1/(1+2*c)-r) == 0
    assert sp.cancel(r/(1-r*r)*2*(1+r)*c-1) == 0
    # S^3 vMF gap. Compute independently as logarithmic derivatives.
    a = 1-t**2
    drift = b*a-3*t
    angular = -t/a-b/5
    radial = -2*b/5
    def op(h, d, p):
        return -a*(sp.diff(h,t)+h*h)-d*h-p
    assert sp.cancel(op(angular,drift,-2/a)-3-4*b**2*a/25) == 0
    assert sp.cancel(op(radial,drift+sp.diff(a,t),sp.diff(drift,t))-3-6*b**2*a/25) == 0
    # Propagation with the full accumulated weak error.
    squared, wgt = Q(1), Q(0)
    for j in range(201):
        l = Q(j % 23, 23)
        r2 = 1/(1+2*l)**2
        squared *= r2
        wgt = r2*wgt + 4*(1+l)**3*r2*l
        assert wgt <= 4*(1-squared)
    return "OU angular and derivative barriers, two-end optimization, 201 cuts"


def hermite():
    # Compare the exact four-dimensional coefficients of a shifted polynomial
    # against the gradient formula, including all square-free supports.
    x = sp.symbols("x0:4")
    def indices(n):
        for i in range(n+1):
            for j in range(n-i+1):
                for k in range(n-i-j+1):
                    yield (i,j,k,n-i-j-k)
    s = (Q(2,3), Q(1,2), Q(-3,5), Q(3,4))
    ss = sum(t*t for t in s)
    for n in range(1, 12):
        n0 = n1 = Q(0)
        for a in indices(n):
            base = prod(t**i for t,i in zip(s,a))
            cost = prod(factorial(i) for i in a)
            n0 += base**2 / cost
            n1 += sum((base*i/t)**2 for t,i in zip(s,a)) / cost
        assert n0 == ss**n/factorial(n)
        assert n1 == (n+3)*ss**(n-1)/factorial(n-1)
    # Independent raw Hermite integral for three 1D edges.
    z = sp.symbols("z0:3")
    y = sp.symbols("y0:3")
    H = (y[0]-y[1]*y[2])**3 + 4*y[1]*y[0]*y[2] + y[0]**2*y[1]
    shifted = H.subs({u:u+v for u,v in zip(y,z)})
    def gauss(P):
        return sum(c*prod(0 if i % 2 else sp.factorial2(i-1) for i in a)
                   for a,c in sp.Poly(P,*y).terms())
    h = gauss(shifted)
    for bits in product([0,1], repeat=3):
        p = gauss(shifted*prod(u**bit for u,bit in zip(y,bits)))
        d = h
        for v,bit in zip(z,bits):
            if bit:
                d = sp.diff(d,v)
        assert sp.expand(p-d) == 0
    cuts = []
    for side, beta in [(4,Q("2.299188")), (6,Q("2.510363")), (12,Q("2.299188")), (48,Q(32))]:
        D = 6*side**3
        m = max(-(-32*beta//1), 32*D.bit_length())
        assert 2*(m+5) <= 2**(m//2)
        cap = Q(2*(m+5),2**m)
        first = (m+5)*(4*beta)**m / factorial(m)
        assert first*2 <= cap
        # dyadic square-root enclosure; use (1+delta)^D-1 <= 2D*delta
        t = isqrt((cap.numerator << (2*m))//cap.denominator)+1
        delta = Q(t,2**m)
        assert delta**2>=cap and D*delta < Q(1,2)
        eps = 2*D*delta
        assert eps <= Q(2*D,(D+1)**8)
        cuts.append(dict(side=side,beta=str(beta),degree=m,eps_upper_display=float(eps)))
    return cuts


def moment(beta, j):
    # Positive expansion of E_{Beta(3/2,3/2)} z^j exp(2 beta z).
    v = prod((Q(3,2)+i)/(3+i) for i in range(j))
    s = v
    n = int(7*beta+80)
    for k in range(1, n+1):
        v *= (2*beta/k)*(Q(1,2)+j+k)/(2+j+k)
        s += v
    r = 2*beta/(n+1)
    assert 0<r<1
    return s, s+v*r/(1-r)


def pure(beta):
    p = [moment(beta,j) for j in range(4)]
    lo = [u/p[0][1] for u,_ in p]
    hi = [v/p[0][0] for _,v in p]
    r0,r1 = 2*lo[1]-1,2*hi[1]-1
    a0 = (9*lo[1]-6*hi[2]+lo[3])/4
    a1 = (9*hi[1]-6*lo[2]+hi[3])/4
    b0 = (36-36*hi[1]+12*lo[2])/16
    b1 = (36-36*lo[1]+12*hi[2])/16
    assert 0<r0<r1<1 and 0<a0<a1 and 0<b0<b1
    assert r1**4 < beta/(beta+6)
    assert (1+b0/(beta*a1))**4-1>3/beta
    assert 0<r1-r0<Q(1,10**28)
    ratio = (1+b1/(beta*a0))**4-1
    return dict(beta=str(beta), exact_transfer_display=float(r1**4),
                upper_transfer_display=float(beta/(beta+6)),
                scaled_trial_upper_display=float(beta*ratio))


def thermal():
    # A rational interval at one undecorated positive cut on a long circle.
    beta, L, b, j = Q(32), 4096, 3*12**3, 1024
    r = 2*moment(beta,1)[1]/moment(beta,0)[0]-1
    ru = Q(int(10**9*r)+1,10**9)
    assert ru>r
    k = min(2*j, L-2*j-2)
    x = Q(1,10**40)
    assert ru**k < x
    q = (1+x)/(1-x)**3-1
    # Bounding by geometric series avoids a power with 10^6 digits.
    y = 2*q/(1-q)
    assert 2*b*y<Q(1,2)
    excess=(2*b*y)/(1-2*b*y)
    assert excess < Q(1,10**34)
    return dict(beta=32,T=L,b=b,cut=j,ratio_excess_lt="1e-34")


def hidden_sign():
    # A fixed loop channel in the product prior; these identities use only
    # Haar character orthogonality and the first convolution coefficient.
    out=[]
    for n in (16,32,64,128):
        beta = Q(2)
        m = n**3//4
        a = (1+(2*moment(beta,1)[0]/moment(beta,0)[1]-1))/2
        variance_lo = a**8/64
        # A0 <= 1, and the gradient polynomial increment is increasing.
        energy_hi = ((1+1/beta)**4-1)/(4*m)
        r = n*energy_hi/variance_lo
        if out:
            assert r == last/4
        last=r
        out.append(dict(L=n,upper_L_times_quotient=float(r)))
    return out


def raw():
    module_dir = str(Path(__file__).resolve().parent)
    sys.path.insert(0, module_dir)
    try:
        import links, measure, return_matrix
        orbit=links.examples()
        assert orbit == dict(derivative_cross_checks=20,face_gram_raw=136,
                             derivative_raw_by_order=[45,15,5,1])
        data=measure.report()
        assert data['input_sha256_concatenated']=="9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
        assert abs(data['electric_face']-0.6023789852918662)<1e-12
        ratio={}
        for name,pair in zip(('scalar_even','scalar_odd','shear_even','shear_odd'),
                             ((2.42684,3.55991),(2.91289,4.27290),(6.20448,13.5944),(5.4080,11.84929))):
            got=data['tests'][name]['values'][-2:]
            assert max(abs(a-b) for a,b in zip(pair,got))<6e-5
            ratio[name]=got
        return dict(algebra=orbit, exploratory_ratios=ratio,
                    transfer=return_matrix.check())
    finally:
        sys.path.remove(module_dir)


def groups():
    # G1. The coefficient bound is univariate for both axial and transverse outputs.
    e17=sum(Q(17,16)**k/factorial(k) for k in range(20))
    assert e17+2*Q(17,16)**20/factorial(20)<4
    for n in range(1,48):
        # Resolution of the squared norm of the shifted Hermite chaos.
        a=Q(3,4)
        u=sum(Q(comb(n,j),factorial(j))*a**j for j in range(n+1))
        assert u <= 2**n*sum(a**j/factorial(j) for j in range(n+1))
    for m in [1,2,8,33,127,512]:
        x=Q(m,32)
        for k in range(m,m+12):
            assert 2**k*x**k*e17/factorial(k)<=Q(1,4**k)
        avg=sum(Q(m+2+i,2**(i+1)) for i in range(30))
        assert avg+Q(m+33,2**30)==m+3
    return "G1, 47 scalar chaos norms and six cutoffs"


def report():
    return dict(identities=identities(),hermite=hermite(),thermal=thermal(), groups=groups(),raw=raw(),
                pure=[pure(Q(b)) for b in ("0.5","2.299188","2.510363",8,32,64,256)],
                hidden_sign=hidden_sign())


if __name__=="__main__":
    print(json.dumps(report(), ensure_ascii=False, indent=2))
