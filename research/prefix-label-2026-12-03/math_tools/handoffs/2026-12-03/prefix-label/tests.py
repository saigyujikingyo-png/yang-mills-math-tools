"""Exact scalar, finite-law, positive transfer and group-covariant controls."""
from fractions import Fraction as F
import numpy as np
from math import log, exp, pi, sqrt, tanh, cos, atan, tan
from itertools import product
import json
from window import phi_n,cutoff,first_three,harmonic,gaussian,ceiling
import mpmath as mp

def tails():
    for n in range(2,1002):
        P=F(3,(2*n-3)*(2*n-1))
        Q=F(3,(2*n-1)*(2*n+1))
        w=F(16,(2*n-3)*(2*n-1)*(2*n+1))
        assert F(4,3)*(P-Q)==w
        assert F(2,2*n+1)-F(4,2*n-1)+F(2,2*n-3)==w
        assert F(8,3)*Q==cutoff(n)
        assert P==F(3,2)*(F(1,2*n-3)-F(1,2*n-1))
    vals=[j/256 for j in range(-255,256) if j]+[sign*(1-2.**(-k)) for k in (12,20,38,51) for sign in (-1,1)]
    ns=(2,3,5,15,45)
    worst={str(n):0 for n in ns}
    for d in vals:
        val=(1+d)*log((1+d)/(1-d))-2*d
        assert val>=d*d
        lo=2*d*d+2*d**3/3
        assert val>=lo-1.e-14
        for n in ns:
            err=abs(phi_n(d,n)/val-1)
            assert err<=float(cutoff(n))+1.e-11
            worst[str(n)]=max(worst[str(n)],err)
    return dict(telescoping=1000,truncations=len(vals)*len(ns),max_rel=worst)

def path(aa,bb):
    a,b=aa.reshape(-1),bb.reshape(-1)
    D=a@np.log(a/b)
    v0=0.
    s=np.zeros(3)
    for i in range(aa.ndim):
        pa=aa.reshape(2**i,2,-1).sum(axis=2)
        pb=bb.reshape(2**i,2,-1).sum(axis=2)
        pref=pa.sum(axis=1)
        ca=pa/pref[:,None];cb=pb/pb.sum(axis=1)[:,None]
        d=(ca-cb)/(ca+cb)
        m=(ca+cb)/2
        for k in range(2,5):
            s[k-2]+=pref@np.sum(m*d**k,axis=1)
        v0+=pref@np.sum(m*((1+d)*np.log(ca/cb)-2*d),axis=1)
    assert abs(D-v0)<1.e-12
    return D,s

def circle():
    # Positive matrices with separate left/right Z2 averaging. All six permutations of each 2-bit face? use all 24.
    from itertools import permutations
    rng=np.random.default_rng(2034)
    count=0
    largest=0.
    for i in range(6):
        H=rng.random((4,5))+.01
        K=H@H.T+np.eye(4)*2
        J=np.eye(4)[[1,0,3,2]]
        K=(K+J@K@J)/2
        Proj=(np.eye(4)+J)/2
        for neutral in (0,1):
            f,g=K@K,np.linalg.matrix_power(K,5)
            if neutral:
                wrong=(f*f)@Proj
                f=f@Proj;g=g@Proj
                assert np.linalg.norm(wrong/wrong.sum()-f*f/(f*f).sum())>1.e-10
            p=f*f/(f*f).sum();q=g*g/(g*g).sum();r=f*g/(f*g).sum()
            aff=(f*g).sum()/sqrt((f*f).sum()*(g*g).sum())
            assert np.allclose(r,np.sqrt(p*q)/aff)
            for perm in permutations(range(4)):
                a,b,c=(v.reshape(2,2,2,2).transpose(perm) for v in (p,q,r))
                e1,s1=path(c,a)
                e2,s2=path(c,b)
                val=e1+e2;s2,s3,s4=s1+s2
                assert abs(val+2*log(aff))<1.e-12
                assert 2*s2+2*s3/3-1.e-13<=val<=2*s2+2*s3/3+24*s4+1.e-13
                count+=1
                largest=max(largest,val)
    # Arbitrarily large log loss at bounded S2.
    controls=[]
    for j in (2,8,32,128):
        a=np.array([.5,.5]);b=np.array([exp(-j),1-exp(-j)])
        z,ss=path(a,b)
        controls.append([j,2*z,2*ss[0]])
    assert controls[-1][1]>120 and controls[-1][2]<2
    return dict(ordered_chains=count,max_cost=largest,endpoint_bias=controls)

def pin():
    # S3 Haar z=2 I1/r. Analytically integrate w at interpolation s for discrete pin mixtures.
    with mp.workdps(38):
        def z(r):
            return 2*mp.besseli(1,r)/r if r else mp.mpf(1)
        def dlog(r):
            return mp.besseli(2,r)/mp.besseli(1,r) if r else mp.mpf(0)
        def check(g):
            def deriv(s):
                ws=[w*mp.exp(s*u)*z((1-s)*l) for w,u,l in g]
                return sum(t*(u-l*dlog((1-s)*l)) for t,(w,u,l) in zip(ws,g))/sum(ws)
            cond=sum(w*mp.exp(u) for w,u,l in g)/sum(w*z(l) for w,u,l in g)
            err=abs(mp.quad(deriv,[0,1])-mp.log(cond))
            assert err<mp.mpf('1e-30')
            return cond
        a=check([(1,2,3),(5,-4,6),(2,0,0)])
        b=check([(3,-3,7),(1,1,1)])
        cap=mp.exp(7)/z(7)
        assert abs(((a-b)/(2*cap))/((a+b)/(2*cap))-(a-b)/(a+b))<mp.mpf('1e-30')
        return dict(pin_mixtures=2,posterior=float((a-b)/(a+b)))

def finite_group():
    # In the momentum basis A_j=U^j A_0 U^(-j), with rank >1 and arbitrary phases.
    rng=np.random.default_rng(1551)
    count=0
    for M in (5,8,13,24):
        j=np.arange(M)
        U=np.exp(2j*pi*j/M)
        for rank in (1,2,3):
            V=rng.normal(size=(M,rank))+1j*rng.normal(size=(M,rank))
            V/=np.linalg.norm(V,axis=1)[:,None]
            V*=np.sqrt(rng.random(M))[:,None]
            A=(V@V.conj().T)/M
            u=rng.normal(size=M)+1j*rng.normal(size=M)
            u/=np.linalg.norm(u)
            alpha=np.abs(u)**2*np.diag(A).real*M
            v=np.stack([u*U**(-i) for i in range(M)])
            p=np.einsum('ij,jk,ik->i',v.conj(),A,v).real
            assert min(p)>-1.e-12 and abs(p.sum()-alpha.sum())<1.e-12
            for l,t in enumerate(np.fft.fft(p)):
                a=np.roll(alpha,l)
                bound=np.sqrt(alpha*a).sum()
                assert abs(t)<=bound+1.e-12
                for k in (1,2,4):
                    def coarse(t):return np.bincount(k*j%M,weights=t,minlength=M)
                    assert bound<=np.sqrt(coarse(a)*coarse(alpha)).sum()+1.e-12
                count+=1
    return count

def phase():
    # Positive Lorentz-invariant radial pairs. A single mass or continuous mass via m=m0+Exp(1).
    # D_m(T)=exp(-mT)/T for a 3D free scalar; continuous mixture adds 1/(T+1).
    records=[]
    for delta in (0.,.3):
        for power in (0,1):
            for q in (128,1024,8192,65536):
                th=2*pi/q; T=1/tan(th); e=1/sqrt(T)
                x=1.31
                n=round(x/e)
                def exact(r):
                    h=r*r/(sqrt(T*T+r*r)+T)
                    return T/(T+h)*exp(-delta*h)*((1+T)/(1+T+h))**power
                C=exact(n)
                rot=exact(T*tan(n*th))
                p=2*T*(1-exact(1))
                assert abs(C-rot)<(delta+2/T)*abs(n-T*tan(n*th))+1.e-12
                records.append([delta,power,q,p,C])
                if q==65536:
                    assert abs(p-delta)<.00021
                    assert abs(C-exp(-delta*x*x/2))<.002
    return records

def gauss():
    # Equality in the complete window, and genuine mode loss for a subnormalized measurement.
    x=np.linspace(-22.,22.,24001)
    count=0
    for d in (.25,1.,2.):
        g=np.exp(-x*x/(2*d))/sqrt(2*pi*d)
        psi=np.sqrt(g)
        pos=np.sqrt(2*d/pi)*np.exp(-2*d*x*x)
        for r in (1.,np.minimum(1,np.abs(x)/2),np.exp(-x*x/2)):
            amp=psi*np.sqrt(r)
            area=lambda v:float(np.dot(np.ones_like(x),v)*(44./24000))
            w=min(1,area(amp*amp))
            for offset in (1,360,1600):
                s=44.*offset/24000
                z=exp(-s*s/(8*d))
                B=area(amp*np.roll(amp,offset))
                assert B<=min(w,z-(1-w)*z*z)+1.e-11
                if np.isscalar(r):
                    assert abs(B-z)<2.e-12 and abs(area(pos*np.cos(s*x))-z)<2.e-12
                    assert abs(harmonic(s,z,1)-d)<1.e-8
                count+=1
            for l in (.5,1.,2.):
                spec=np.fft.fft(amp)
                freq=np.fft.fftfreq(len(amp),44./24000)*2*pi
                paid=area(abs(spec)**2*np.exp(-freq**2/(2*l*l)))/len(amp)
                limit=ceiling(l,d,w)
                assert paid<=limit+1.e-11
                if np.isscalar(r):
                    assert abs(paid-limit)<1.e-11 and abs(gaussian(l,limit)-d)<1.e-12
                count+=1
    # Delocalized layer readout A_j=I/M gives zero nontrivial harmonics even for gapped inputs.
    assert np.max(abs(np.fft.fft(np.ones(64)/64)[1:]))==0
    return count

def strong():
    # Rational upper at beta=31/400. Chebyshev recursion for H and a lower partial sum for z.
    u=F(31,800);v=12*u*u/(1-6*u);ch=(1-12*u-2*v)/(2*(u+v))
    a,b=F(1),ch
    for i in range(5):a,b=b,2*ch*b-a
    x=12*u
    z=F(1);t=F(1)
    for i in range(1,16):
        t=t*x*x/(4*i*(i+1));z+=t
    ex=F(1);w=F(1)
    for i in range(1,26):w=w*x/i;ex+=w
    ex+=w*x/26/(1-x/27)
    val=F(4,3)*(2*12**3+1)*ex/z/(b*b)
    assert val<F(644266004,10**15)
    assert 750**4<384*10**9 and F(3,52)<F(1,16)
    assert F(1,8*4*64**2)==F(1,131072)
    return float(val)

if __name__=='__main__':
    print(json.dumps(dict(tails=tails(),transfer=circle(),pins=pin(),finite_modes=finite_group(),
        phase=phase(),weighted_gaussian=gauss(),strong_coupling=strong(),
        production_caps=[first_three(x,'0','0','0')['Cr'] for x in ('2.299188','2.510363')]),
        indent=2,sort_keys=True))
