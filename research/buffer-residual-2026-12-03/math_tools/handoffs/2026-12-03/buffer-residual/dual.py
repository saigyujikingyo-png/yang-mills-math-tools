"""Finite positive insertion pairs, signed opposing arms, and quantitative cuts."""
from fractions import Fraction as Q
from itertools import product
import json
import numpy as np
def triple():
    w=lambda u:Q(u*(4-u),4)
    F=lambda u:1/(u+Q(1,4))-1/(u+Q(3,5))
    x=[w(u)*F(u) for u in [1,2,3]]
    b=[Q(1)/w(1),-Q(4)/w(2),Q(3)/w(3)]
    assert x[0]/9<=x[1]/4<=x[2]
    assert sum(i*j for i,j in zip(x,b))>0
    for j in range(501):
        s=Q(j,17)
        a=sum(b[u-1]*w(u)*(4-u)/(s+u) for u in [1,2,3])
        assert a==-2*s*(s+4)/((s+1)*(s+2)*(s+3))
    t=Q(1,1000)
    v=sum(c*t*r/(1+t*r) for r,c in zip(b,x))/sum(x)
    assert v>0
    return str(v)
def pairs():
    n=0
    for L in range(6,28,2):
        q=2*np.pi*np.arange(1,L//2+1)/L
        u=2-2*np.cos(q)
        weight=(4-u)*u/4
        for z in [.0003,.037,.27,.655,.92,.999,1-1e-7]:
            # No zero-step virtual moment in this implementation
            a=[0]+[z**(i-1)+z**(L-i-1) for i in range(1,L)]
            R=np.fft.fft(a).real[1:L//2+1]
            s=(1-z)**2/z
            W=(1-z*z)*(1-z**L)/z**2
            assert np.max(abs(R-R[-1]-W*(4-u)/((s+u)*(s+4))))<1e-11
            R=R-R[-1]+.37
            assert np.min(np.diff(weight[:-1]*R[:-1]/(4-u[:-1])**2))>=-1e-11
            n+=1
    return n
def dual():
    gen=np.random.default_rng(48631)
    n=0
    for L,z in product((8,10,12,20,24,30,44,56),(.13,.5,.91,.9999)):
        u=2-2*np.cos(np.arange(1,L//2)*2*np.pi/L)
        w=u*(4-u)/4
        R=gen.uniform()+gen.uniform()*(4-u)/(u+(1-z)**2/z)
        p=w*R
        for j in range(len(u)-2):
            v=1/u[j:j+3]
            c=(v[1]-v[2])/(v[0]-v[2])
            b=np.array([c,-1,1-c])/w[j:j+3]
            g=np.sqrt(p[j:j+3])*np.exp(1j*gen.uniform(size=3)*6.28)
            assert b@(abs(g)**2)<1e-9
            for a in [.05,.43,.95]:
                t=-a/min(b)
                m=gen.normal(size=3)+1j*gen.normal(size=3)
                bound=(t*b/(1+t*b))@(abs(m)**2)
                val=np.linalg.norm(m-g)**2+t*(b@(abs(g)**2))
                assert val>=bound-1e-8
                assert abs(val-bound-np.sum((1+t*b)*abs(g-m/(1+t*b))**2))<1e-8
                n+=1
    return n
def packed():
    n=0
    gen=np.random.default_rng(35001)
    for L in range(6,42,2):
        x=np.arange(L)
        for w in range(1,L//2+1):
            K=L//w
            # Vector translated along a circle. Odd inside the retained strip.
            f=gen.normal(size=w); f=f-f[::-1]
            if w==1:f=np.ones(1)
            a=np.zeros(L);a[:w]=f
            C=np.fft.ifft(abs(np.fft.fft(a))**2).real
            assert np.max(abs(C[w:L-w+1]))<1e-12
            z=.69
            M=np.array([[(z**j+z**(L-j)) for j in x],-C])
            skew=np.zeros(L)
            skew[w:L-w+1]=-M[0,w:L-w+1]
            skew[0]=1+abs(skew).sum()
            for j in (C,skew):
                assert min(np.fft.fft(j).real)>-1e-11
                for v in [.002,.2,1,3]:
                    r=(np.exp(-x*v)+np.exp(-(L-x)*v))/(2*np.sinh(v)*(-np.expm1(-L*v)))
                    lam=4*np.sinh(v/2)**2
                    h=r-r[L//2]
                    assert min(h)>-1e-10 and abs(h[0]-np.tanh(L*v/4)/(2*np.sinh(v)))<2e-10
                    assert max(abs(np.fft.fft(h).real[1:]*(lam+2-2*np.cos(2*np.pi*x[1:]/L))-1))<1e-8
                    d=j*h
                    S=sum(d[((l-k)*w)%L] for k in range(K) for l in range(K))
                    assert K*K*sum(d)/L<=S+1e-8 and S<=K*d[0]+1e-8
                    n+=1
    return n
if __name__=='__main__':
    print(json.dumps(dict(three_cut=triple(),pairs=pairs(),dual=dual(),packing=packed()),indent=2))
