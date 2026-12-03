"""Deterministic finite tests. No Monte Carlo claim follows from these tests."""
import json
from fractions import Fraction as Q
from math import comb, log, sqrt, exp
from pathlib import Path
import numpy as np
from scipy.integrate import quad_vec
from window import (coeffs, floor_weight, logdelta, psi, check_sandwich, positive)

here=Path(__file__).parent

def exact():
    count=0
    for n in range(1,11):
        for l in range(1,n+1):
            c=coeffs(n,l)
            assert sum(abs(h) for h in c)<=3**n
            d=n-l+1
            c0=sum(comb(n,j) for j in range(l))
            for k in range(1,30):
                x=Q(k,30)
                def poly(t):
                    return sum(t**i*h for i,h in enumerate(c))
                assert poly(x)==floor_weight(n,l,x)
                assert abs(poly(1/x)-1)*x**n<=c0*(1-x)**d
                for A in (1,2,9,17):
                    sq0=c0**2*Q(A,A+2*d)**A*Q(2*d,A+2*d)**(2*d)
                    assert x**(A+2*n)*(poly(1/x)-1)**2<=sq0
                    count+=1
    # Six-site n=2,l=1. Relative to the positive-direction unfiltered term.
    assert abs(exp(logdelta(2,1,6,1,0))-4/27)<1.e-15
    # A small removed entry can increase the Schatten fourth moment.
    # [[1,1],[-1/8,1]] before and [[1,1],[0,1]] after.
    original=4+(1+Q(1,64))**2+2*Q(7,8)**2
    assert 7>original
    return {'reverse_exact_checks':count,'norm_before':str(original),'norm_after':7}

def folded():
    # Bernstein coefficients on [i/d,(i+1)/d] of
    # 2 b x - (1-x)^2 ((1-2u)x^2+2x-1).
    out={}
    for u,b,d,expected in ((0,Q(151,2000),512,Q(193681,402653184000)),
                            (Q(1,20),Q(71,1000),16,Q(2087,8192000)),
                            (Q(1,20),Q(3519,50000),256,Q(3166459,1342177280000))):
        p=[1,2*b-4,4+2*u,-4*u,2*u-1]
        assert sum(p)==2*b
        def bern(i):
            a=[sum(p[j]*comb(j,k)*Q(i,d)**(j-k)/d**k for j in range(k,5)) for k in range(5)]
            return [sum(a[k]*Q(comb(t,k),comb(4,k)) for k in range(t+1)) for t in range(5)]
        mn=min(min(bern(i)) for i in range(d))
        assert mn==expected and mn>0
        out[str(b)]={'pieces':d,'min':str(mn)}
    x=Q(291,500)
    low=(1-x)**2*(Q(9,10)*x*x+2*x-1)/(2*x)
    assert low>Q(70377,1000000)
    out['lower_at_291_500']=str(low)
    for n in range(1,9):
        for l in range(1,n+1):
            c=coeffs(n,l)
            for i in range(1,17):
                x=Q(i,17)
                z=sum(r/x**j for j,r in enumerate(c))
                for u in (0,Q(1,20),Q(3,4),1):
                    b=Q(1,2)*(1-u)**2 if (n-l)%2 else 0
                    gap=x**(2*n+2)*((1-u)**2-(z-u)**2)
                    assert gap<=2*b*x**(n+1)
    return out

def topology():
    def odd(w):return w.bit_count()%2
    def wht(a):
        return [sum((-1)**odd(i&w)*a[i] for i in range(8)) for w in range(8)]
    data=[8,1,1,1,1,1,1,-1]
    first=wht(data)
    assert min(first)>=0 and sum(first)==64 and min(first[1:])<first[0]
    assert all(abs(data[v])<=data[v^(1<<i)] for i in range(3) for v in range(8) if v&(1<<i))
    oddonly=[odd(b) for b in range(8)]
    assert wht(oddonly)==[4,0,0,0,0,0,0,-4]
    rng=np.random.default_rng(813)
    for _ in range(60):
        for i in range(3):
            # Flip all seam bits in one boundary argument. Pair the two copies explicitly.
            u=rng.integers(-9,10,(5,8))+1j*rng.integers(-9,10,(5,8))
            v=u[:,np.arange(8)^(1<<i)]
            dot=np.vdot(u,v)
            assert dot.imag==0
            for sign in (-1,1):
                assert np.vdot(u+sign*v,u+sign*v)==2*(np.vdot(u,u)+sign*dot)
    return {'pair_squares':360,'full_twist_example_over_64':first,'odd_only_over_4':oddonly}

def hs(a):return np.vdot(a,a).real

def s4(a):return hs(a@a.conj().T)

def random_blocks():
    rng=np.random.default_rng(9123)
    for m in range(1,9):
        for _ in range(18):
            f=lambda: rng.normal(size=(m,3*m))+1j*rng.normal(size=(m,3*m))
            E=np.sort(rng.integers(0,5,m))/5
            T=17
            p=np.exp(-T*E)
            p/=p.sum()
            V=f()
            g=np.tile(p,3)
            F=V*g**.25
            dw=E[:,None]-np.tile(E,3)
            w=sum((dw<=t).astype(float) for t in (-.15,0,.26,.45))/4
            B=F*w
            assert s4(B*g**(-.25))<=4*s4(V)+1.e-10
            gram=lambda b:b.reshape(m,3,m).transpose(1,0,2).reshape(3,-1)
            a=gram(F)
            assert hs(a@a.conj().T)<=s4(V)+1.e-10
            U=np.linalg.qr(f()[:,:m])[0]
            # keep only equal energy blocks of a rotated positive contraction
            J=((U*rng.random(m))@U.conj().T)*(E[:,None]==E)
            J=np.kron(np.eye(3),J)
            q,_=np.linalg.qr(rng.normal(size=(3,2)))
            Pr=np.kron(q@q.T,np.eye(m))
            low=lambda b:np.trace(J@b.conj().T@b).real
            assert low(B@Pr)<=sqrt(2*s4(V))+1.e-9
            assert abs(low(B)-low(B@Pr)-low(B-B@Pr))<1.e-8
            # Exchange only after the J-bearing trace is removed.
            R,w0=1.,.9
            J0=J[:m,:m]
            L=U+np.eye(m)
            val=abs(np.trace((p*np.exp(w0*E))[:,None]*J0@L))**2
            cap=np.sum((p*np.exp((2*w0+R)*E))[None,:]*abs(L)**2*np.exp(-R*E)[:,None])
            assert val<=cap+1.e-11
    return 144

def block_cap(B,p,theta):
    n=len(p)
    m=B.shape[1]//n
    g=np.tile(p,m)
    def integrate(s):
        A=B*(np.sqrt(g)/(g+s))
        b=A.conj().T@A
        y=b-positive(b-theta*np.eye(n*m))
        partial=y.reshape(m,n,m,n).trace(axis1=0,axis2=2)
        return np.r_[partial.ravel(),s4(A),np.trace(b)]
    val,err=quad_vec(integrate,0.,np.inf,epsabs=2.e-10,epsrel=2.e-10)
    assert err<2.e-7
    assert abs(val[-1].real-hs(B))<1.e-8
    assert val[-2].real<=s4(B*g**(-.25))/3+1.e-8
    cap=val[:-2].reshape(n,n)
    assert -1.e-8<=hs(B)-cap.trace().real<=s4(B*g**(-.25))/(12*theta)+1.e-8
    z=cap*(p[:,None]==p)/np.sqrt(np.outer(p,p))
    unclipped=sum(x.conj().T@x for x in np.hsplit(B,m))
    full=unclipped*(p[:,None]==p)/np.sqrt(np.outer(p,p))
    assert np.linalg.eigvalsh(full-z)[0]>=-1.e-7
    assert np.linalg.eigvalsh(z)[0]>=-1.e-7
    return z,cap.trace().real

def spectral():
    rng=np.random.default_rng(13)
    for case in range(4):
        p=np.array([.5,.25,.25])
        b=(rng.normal(size=(3,6))+1j*rng.normal(size=(3,6)))/6
        t=.056+.019*case
        z,c=block_cap(b,p,t)
        # Degenerate physical block, and an exact resonance between spectator and system.
        q=np.array([2.,1.])/3
        za,ca=block_cap(np.kron(b,np.diag(np.sqrt(q))),np.kron(p,q),t)
        assert np.max(abs(za-np.kron(z,np.eye(2))))<1.e-7 and abs(c-ca)<1.e-8
        d=b+rng.normal(size=b.shape)*.05
        _,cc=block_cap(d,p,t)
        assert abs(sqrt(c)-sqrt(cc))<=sqrt(hs(b-d))+1.e-8
        a=b.reshape(3,2,3).transpose(1,0,2).reshape(2,-1)
        assert c<=sum(psi(max(0,x),t) for x in np.linalg.eigvalsh(a@a.conj().T))+1.e-8
    return {'cap_integrals':12,'spectator_resonances':4}

def eigen_checks():
    b=json.loads((here/'blocks.json').read_text())
    s=check_sandwich(**b)
    for k in ('upper','lower'):assert abs(s[k]-1/(2*sqrt(2)))<1.e-12
    a=np.diag([0.,1.])
    y=np.eye(2)-a
    def run(Y,JJ,costs,lam):
        return check_sandwich([{'p':.5,'J':JJ,'Y':Y,'Z':costs}],lam,2)
    assert run(np.eye(2),y,[a],[1])['lower']==.5
    assert run(np.eye(2),a,[y],[1])['lower']==.5
    assert run(np.eye(2),a,[a,y],[.5,.5])['upper']==0
    assert run(a,y,[a],[1])['upper']==0
    assert run(y,y,[a],[1])['lower']==.5
    # An independent q can spoil a raw rank test with the same local source.
    def retained(p):
        p=sorted(p,reverse=True)
        return sum(t for i,t in enumerate(p,1) if 2*i>len(p) or t>2*p[2*i-1])
    p=[Q(7,8),Q(1,8)]
    z=retained([x/8 for x in p for _ in range(8)])
    assert retained(p)==1 and z==Q(9,16)
    return {'saddle_exact':'sqrt(2)/4','incompatible_common':0,
            'rank_test_original':'1','rank_after_uniform_eight':str(z)}

def failures():
    # Gapless control. Every fixed n has nonzero weight in the window as P grows.
    # mu is Lebesgue on [0,1] in x, W lower bounds the signal on x >= 3/4.
    out={}
    for n in (2,4,8,16,32):
        l=n//2
        c=coeffs(n,l)
        h=sum(Q(a*b,i+j+1) for i,a in enumerate(c) for j,b in enumerate(c))
        k=floor_weight(n,l,Q(3,4))
        assert h>=k*k/4
        out[str(n)]=str(h)
    return out

if __name__=='__main__':
    print(json.dumps(dict(exact=exact(),folded=folded(),flux=topology(),complex_blocks=random_blocks(),
                          continuous=spectral(),selectors=eigen_checks(),gapless_uniform=failures()),indent=2))
