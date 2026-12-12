"""Integrality, denominator and exponent checks for the two-arm bound."""
import math
from fractions import Fraction as F
from itertools import product

import numpy as np

import wilson


def grid():
    # A strictly positive reversible PSD transition can have a negative square root entry.
    t = np.array([[750,249,1],[249,502,249],[1,249,750]],float)/1000
    lam, r = np.linalg.eigh(t)
    b = (r*np.sqrt(lam)) @ r.T
    assert min(lam) > 0 and b[0,2] < -0.01
    assert np.max(abs(b@b-t)) < 5e-15
    print("fractional transition entry",format(b[0,2],'.10f'))

    # Discrete nonnegative quadratic data. Some are negative between nodes.
    ncase, negative_between = 0, 0
    for d,j,l,p,q in product([16,128,1024,8192],range(-3,4),range(-3,4),[0,1,3],[2,5,12]):
        a = F(1,d)
        def g(i, offset, noise):
            z = (i-offset)*a
            return z*(z-a)+noise
        small = a**q
        pairs = [(g(i,j,p*small),g(i,l,small)) for i in (0,1)]
        h = [x+y for x,y in pairs]
        f = [(x-y)/(x+y) for x,y in pairs]
        assert all(x>=0 and y>0 for x,y in pairs)
        for i in (0,1):
            assert h[i]*(f[1]-f[0])**2 <= 80*a**2
        negative_between += int(g(F(j)+F(1,2),j,p*small)<0)
        ncase += 1
    print("small denominator grid and interior negatives",ncase,negative_between)

    # The coefficient 1-delta/4 in CROSS is needed when the diagonal pressure is positive.
    for j in range(1,64):
        delta = F(j,128)
        assert (1-2*delta)/4 + 3*(1+delta/3)/4 == 1-delta/4
        assert (1-delta/4) + delta/2/2 == 1


def extrapolate():
    for k in range(1,49):
        w = [math.comb(k+j-1,j) for j in range(k)]
        assert sum(w) == math.comb(2*k-1,k-1)
        d = [0]*(2*k)
        for i in range(k+1):
            for j,x in enumerate(w):
                d[i+j] += (-1)**i * math.comb(k,i) * x
        assert d[:k] == [1]+[0]*(k-1)
        assert sum(abs(c) for c in d) <= 8**k
        assert all(sum(c*i**p for i,c in enumerate(d))==0 for p in range(k))
    print("causal extrapolation exact orders 1..48")


def free():
    # Integer modes are counted with multiplicity. Check the examples in SHARP.
    for mass,R,t in ((1.,500.,40.),(1.,1200.,100.),(1/1000,1000.,50.)):
        cut = 128
        coords = np.arange(cut+1)
        mult = np.where(coords==0,1.,2.)
        square = (coords[:,None]**2+coords[None,:]**2)*(2*np.pi/R)**2
        w = mult[:,None]*mult[None,:]
        st = 0.
        for i,mul in enumerate(mult):
            en = np.sqrt(mass**2+square+(i*2*np.pi/R)**2)
            st += mul*np.sum(w*(-np.log1p(-np.exp(-t*en))))
        if mass == 1.:
            leading = R**3*(mass/(2*np.pi*t))**1.5*math.exp(-t*mass)
            assert 1 < st/leading < 1.05
        else:
            leading = (R/t)**3*math.pi**2/90
            assert 0.99 < st/leading < 1.01
        print("free finite-sum ratio to asymptotic",mass,R,t,format(st/leading,'.8g'))


def relative():
    # Classical finite-states loop checks, as opposed to a continuous vacuum.
    rng = np.random.default_rng(826124)
    count = 0
    for size in range(2, 8):
        for tilt in (0., .01, 2., 25., 5000.):
            r = rng.uniform(.01,1.,(size,size))
            T = r @ r.T + tilt*np.eye(size)
            T /= np.linalg.eigvalsh(T)[-1]
            R = 24
            K = [np.linalg.matrix_power(T,i) for i in range(R+1)]
            Z = np.trace(K,axis1=1,axis2=2)
            S = np.log(Z)
            pi = np.diag(K[R]) / Z[R]
            base = np.sqrt(pi[:,None]*pi[None,:])
            H = S - S[R]
            h = {b: np.sum(K[b]*K[R-b]/Z[R]*np.log(K[b]/base)) for b in range(1,R)}
            for b in range(1,R):
                assert S[R]-1e-11 <= h[b] <= S[b]+1e-11
                if b <= R//3:
                    assert h[b]-S[R] <= H[2*b]+H[R-b]+1e-11
            for b in range(1,R//3 + 1):
                for ell in range(1,R-b):
                    prob = K[ell][:,:,None]*K[b][None,:,:]*K[R-ell-b][:,None,:]/Z[R]
                    independent = prob.sum(2,keepdims=True)*prob.sum(1,keepdims=True)/pi[:,None,None]
                    cmi = np.sum(prob*np.log(prob/independent))
                    assert abs(cmi - (h[b]+S[R]-h[ell+b]-h[R-ell])) < 2e-11
                    assert -1e-11 <= cmi <= (R-b)*H[2*b]/(R-2*b) + 2e-11
                    count += 1
    print("conditional entropy checks", count)


if __name__ == '__main__':
    grid()
    extrapolate()
    free()
    relative()
    wilson.run()
