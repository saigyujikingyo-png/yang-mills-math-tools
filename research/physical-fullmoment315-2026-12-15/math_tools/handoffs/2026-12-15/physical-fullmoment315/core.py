"""Finite independent tests for W1--8 and S1. No Wilson measurements."""
from fractions import Fraction as F
from itertools import product
from math import exp, expm1, log, sqrt, tanh
import numpy as np


def rational():
    n = 0
    for u, v, L, y, b in product(range(1,16), range(1,12), (2,8,33,101), (-1, 0, 3), (1,5,17)):
        u, v, L, y, b = map(F, (u,v,L,y,b))
        p = v/(u+v)
        assert p*(y-u)+(1-p)*(y+v) == y
        assert p*u*u+(1-p)*v*v == u*v
        # The apparent loss exp(A sqrt L) cancels exactly before normalization.
        w = (p*((y-u)*b+6*L)+(1-p)*((y+v)*b+4*L))+u*v/L
        assert w == b*y+(4+2*p)*L+u*v/L
        # Both sides of the central difference use the same center.
        sec = (v-u)/(2*b)
        d = L*b+(v+u-2*y)/(2*b)
        assert d+sec == (v-y)/b+L*b
        assert d-sec == (u-y)/b+L*b
        # Log variance mixture, independent of the center chosen.
        assert p*(u*u+v)+(1-p)*(y*y+L)-(p*u+(1-p)*y)**2 == (
            p*v+(1-p)*L+p*(1-p)*(u-y)**2)
        n += 1
    print("W6 W8 S1 exact scalar checks", n)


def weights(x):
    # Normalized divided differences of the exponential, including multiplicity.
    w = np.exp(x-x.max())
    w /= w.sum()
    g = np.abs(x[:,None]-x)
    a = np.maximum(w[:,None],w)
    r = np.divide(-np.expm1(-g), g, out=np.ones_like(g), where=g>0)
    return w, a*r


def variance(ts, H, J):
    w, m = weights(ts*H)
    p = w @ J.diagonal()
    return (m*(J-p*np.eye(len(w)))**2).sum()


def finite_heads():
    gen=np.random.default_rng(315)
    n = m = 0
    for d,t,gap in product((1,2,4,9), (0.5,1.,6.,64.,1e4), (0,1e-14,1e-6,0.1,1.,300.)):
        for _ in range(12):
            D=np.sort(gen.random(d)*gap)
            D -= D.min()
            if d>=4:
                D[1]=0
            a=gen.standard_normal((d,d))
            J=(a+a.T)/2
            q=variance(t,-D,J)
            w,M=weights(-t*D)
            assert np.allclose(M.diagonal(),w)
            for z in (1.,1.01,4.,16.,100.):
                w2,M2=weights(-z*t*D)
                assert np.max(w2-d*w)<=1e-14 and np.max(M2-d*M)<=1e-14
                assert variance(t*z,-D,J) <= d*q+1e-12
                n += 1
            for r in (1e-4,0.025,0.2,1):
                # H(v)=-D+vJ. The exact upper chord on each side.
                A,B=(np.linalg.eigvalsh(np.diag(-D)+s*r*J)[-1] for s in (1.,-1.))
                p = (A-B)/(2*r)
                b = max(0,(A+B)/(2*r))
                tdiff = J-p*np.eye(d)
                R=b+D/r
                assert np.all(tdiff**2 <= R[:,None]*R + 1e-8*(1+gap))
                assert np.all((M*tdiff**2) <= 8*(b+1/(t*r))**2+1e-8)
                assert q <= 8*d*d*(b+1/(t*r))**2+1e-8
                m += 1
    print("P8 W6 temperature comparisons",n,"S1 matrix chords",m)


def independent_derivatives():
    gen=np.random.default_rng(5415)
    n=0
    # Compare a real symmetric flow against a five-point stencil.
    for d,t,split in product((1,2,3,9), (1.,3.,10.),(0,1e-6,.25)):
        for _ in range(8):
            H=np.sort(gen.random(d))*split
            J,K=[(v+v.T)/(2*d) for v in gen.standard_normal((2,d,d))]
            w,_=weights(t*H)
            desired=t*t*variance(t,H,J)+t*(w @ K.diagonal())
            def l(x):
                lam=t*np.linalg.eigvalsh(np.diag(H)+x*J+x*x*K/2)
                return lam[-1]+log(np.exp(lam-lam[-1]).sum())
            r=.003/t
            obs=(-l(2*r)+16*l(r)-30*l(0)+16*l(-r)-l(-2*r))/(12*r*r)
            assert abs(obs-desired) <= 2e-7*(1+t*t)
            n+=1
    print("W6 second derivatives",n)


def peaks():
    n=0
    for L,u in product((8,32,128,512),(.125,.25,.625,2.)):
        # The integrated bound and the pointwise obstruction have different scales.
        span=10/(u*L)
        xs=np.linspace(-span,span,24001)
        H2=(u*L/np.cosh(u*L*xs))**2
        obs=(H2[1:]+H2[:-1]).sum()*span/(len(xs)-1)
        assert abs(obs/(2*L*u)-tanh(10))<1e-12
        assert abs(H2[len(xs)//2]-(u*L)**2)<1e-11
        for q in (.1,.35,.9):
            count=np.sum(H2>=q*(u*L)**2)
            assert count*(2*span/(len(xs)-1)) <= (2/np.sqrt(q)+.002)/(u*L)
            n+=1
    print("W7 two-slope concentration",n)


if __name__=="__main__":
    rational()
    finite_heads()
    independent_derivatives()
    peaks()


def head_checks():
    # Head (2)--(4) and the order of the first noncommuting correction.
    rng = np.random.default_rng(1414)
    n = 0
    for dim, step in product((3,5,8), (64,512,4096,32768)):
        for _ in range(20):
            z=rng.normal(size=(dim,dim))
            G=z@z.T/(4*dim)
            J=np.linspace(-1,1,dim)
            v=G[:-1,-1]
            corr=float(v @ (v/(1-J[:-1])))
            lam=np.linalg.eigvalsh(-G+step*np.diag(J-1))
            # Schur complement times the large parameter.
            resolvent=lam[-1]*np.eye(dim-1)+G[:-1,:-1]+step*np.diag(1-J[:-1])
            change=lam[-1]+G[-1,-1]
            assert abs(change-v@np.linalg.solve(resolvent,v)) < 2e-9
            assert change>=-1e-11
            if step==32768:
                assert abs(change*step-corr)<1e-4*(1+corr)
            n+=1
    p=np.array([1/4,1/2,1/4])
    assert abs(-0.5*(p@np.log(p))-0.75*log(2))<1e-14
    for u in range(-24,25):
        h0=np.cosh(u/2)**2
        assert abs(p@np.exp(u*np.array([-1,0,1]))/h0-1)<2e-14
    print("Head Rayleigh correction",n,"three weights",49)


if __name__=="__main__":
    head_checks()
