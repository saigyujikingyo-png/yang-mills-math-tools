"""Integer geometry, interpolation bounds and signed simultaneous spectra."""
from fractions import Fraction as F
from math import comb
import numpy as np

def verify():
    rounds=0
    # Lengths in units of the genuine one-direction step. No rounded period.
    for period in range(48,352):
        for p in [2,4,8,16,32,64]:
            length=2
            g0=F(period,p)-length
            if g0<4: continue
            g=g0
            copies=p
            while copies>1:
                inner=round(2*g-g0)
                rest=2*g-inner
                assert abs(rest-g0)<=F(1,2) and abs(inner-g0)<=F(3,2) and inner>0
                length=2*length+inner
                g=rest
                copies//=2
                assert copies*(length+g)==period
                rounds+=1
            assert g.denominator==1 and g>0
    q=F(3,511)
    assert 81*q<F(1,2) and 8*q*(81*q)**2/(1-81*q)<1
    assert F(14,15)*F(2,3)/8>F(1,13)
    # exp partial sum with a geometric remainder after the last displayed term.
    def expbound(x,n=16):
        y=F(1)
        s=y
        for j in range(1,n+1):
            y=y*x/j
            s+=y
        return s,s+y*x/(n+1)/(1-x/(n+2))
    z=F(22,7)*64/118
    lo,hi=expbound(z)
    assert hi+1/lo<8 and 26*F(22,7)<96
    assert expbound(F(1))[1]<3
    assert expbound(F(2,3))[1]<2
    assert F(3,8)+F(1,2**9)<F(2,3)
    phase_count=0
    # A commuting transfer and time translation with a null direction.
    rng=np.random.default_rng(20261212)
    lam=np.array([1.,.987,.93,.85,.67,.47,.28,.14,0])
    for n in [20,24,32,40]:
        z=sum(lam**n)
        phase=rng.integers(0,n,len(lam))
        omega=(phase[:,None]-phase[None,:])*2*np.pi/n
        for width in (1,2,3):
            aa=rng.normal(size=(len(lam),len(lam)))+1j*rng.normal(size=(len(lam),len(lam)))
            bb=rng.normal(size=aa.shape)+1j*rng.normal(size=aa.shape)
            aa/=np.linalg.norm(aa)
            bb/=np.linalg.norm(bb)
            def weights(d):
                return lam[:,None]**(n-d-width)*lam[None,:]**(d-width)/z
            for shift in (1,3):
                u=np.exp(1j*omega*shift)
                for k in (1,2,3):
                    wm=weights(n//2)
                    mid=np.sum(abs(aa)**2*wm*abs(1-u)**(2*k))
                    raw=(-1)**k*sum((-1)**i*comb(2*k,i)*np.sum(wm*abs(aa)**2*u**(i-k)) for i in range(2*k+1))
                    assert abs(raw-mid)<4e-13
                    for d in range(2*width,n//2+1):
                        w=weights(d)
                        left=np.sum(w*abs(aa)**2*abs(1-u)**(2*k))
                        rgt=np.sum(w*abs(bb.T)**2*abs(1-u)**(2*k))
                        mixed=np.sum(w*aa*bb.T*abs(1-u)**(2*k))
                        assert abs(mixed)**2<=left*rgt+1e-13
                        deg=-(-k*(n//2-width)//(d-width))
                        rhs=np.sum(wm*abs(aa)**2*abs(1-u)**(2*deg))**(k/deg)
                        assert left<=rhs+2e-12
                        phase_count+=1
    # A pair of separate analytic functions, with actual simultaneous tensor interpolation.
    import mpmath as mp
    with mp.workdps(110):
        def coef(m,x):
            grid=[mp.mpf(k)/m for k in range(-m,m+1)]
            return [mp.fprod((x-s)/(t-s) for s in grid if s!=t) for t in grid],grid
        def f(x,y):
            return mp.mpf('0.25')/(1-(x+y/2)/1024)+mp.mpf('0.125')/(1-(x-y)/2048)
        checks=0
        for z0 in [mp.mpc('0.2','0.16'),mp.mpc('-0.2','0.33'),mp.mpc('1.65','1.07')]:
            prev=None
            for m in [1,2,4,8,16]:
                a,g=coef(m,-z0)
                b,h=coef(m,z0)
                cur=mp.fsum(a[i]*b[j]*f(x,y) for i,x in enumerate(g) for j,y in enumerate(h))
                if prev is not None:
                    assert abs(cur-prev)<8*(mp.mpf(3)/511)*(mp.mpf(243)/511)**m
                    checks+=1
                prev=cur
            assert abs(cur-f(-z0,z0))<mp.mpf('1e-66')
    return dict(dyadic_merges=rounds,signed_temporal_checks=phase_count,tensor_steps=checks,
                interpolation_ratio='243/511',margin_log2='2/3')
