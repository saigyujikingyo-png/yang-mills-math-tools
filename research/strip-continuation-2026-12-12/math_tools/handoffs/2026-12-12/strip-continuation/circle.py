"""Real heat-semigroup tests of conditional information and the cutoff expansion."""
import numpy as np
from math import exp,log
from fractions import Fraction

def make(n,seed):
    rng=np.random.default_rng(seed)
    a=rng.random((n,n))
    a=(a+a.T)/2
    a-=np.diag(a.sum(axis=1))
    eig,vec=np.linalg.eigh(-a)
    eig[0]=0.
    def K(t):
        return (vec*np.exp(-t*eig))@vec.T
    def S(t):
        return np.log(np.sum(np.exp(-t*eig)))
    return K,S,eig

def H(p,q):
    return float(np.sum((np.sqrt(p)-np.sqrt(q))**2))

def cmi(p):
    # axes: past, adjacent, target
    px=p.sum(axis=(1,2))
    ref=p.sum(axis=2)[:,:,None]*p.sum(axis=1)[:,None,:]/px[:,None,None]
    return float(np.sum(p*np.log(p/ref)))

def verify():
    cases=0
    r=8.
    obs=[]
    for n in range(2,8):
        for seed in (36,241,832):
            K,S,e=make(n,seed)
            z=exp(S(r))
            m=np.sum(e*np.exp(-e*r))/z
            pi=K(r).diagonal()/z
            def J(t):return S(t)+S(2*r-t)-2*S(r)
            def h(t):
                return np.sum(K(t)*K(r-t)/z*np.log(K(t)/np.sqrt(pi[:,None]*pi[None,:])))
            def g(t):return h(t)-h(r-t)
            def d(t):
                return S(2*t)-S(r)-g(t)
            def three(l,b):
                return K(l)[:,:,None]*K(b)[None,:,:]*K(r-l-b)[:,None,:]/z
            for l in (.125,.25,.5,1.):
                for b in (1.,1.125,1.5,1.75,2.):
                    p=three(l,b)
                    u=cmi(p)
                    assert abs(u-h(b)+h(b+l)-S(r)+h(r-l))<2e-13
                    assert d(b)>-2e-13 and abs(d(b)+d(r-b)-J(2*b))<2e-13
                    v=cmi(three(l,r-b-l))
                    assert abs(J(2*b)+S(2*r-2*b-2*l)-S(2*r-2*b)-d(b)-d(r-b-l)-2*(h(r-l)-S(r))-v-u)<2e-13
                    assert u<=J(2*b)+4*(S(r)-S(2*r))/r+1e-12
                    # Additional far endpoint with the same true law.
                    T=4.
                    four=K(l)[:,:,None,None]*K(b)[None,:,:,None]*K(T-b)[None,None,:,:]*K(r-l-T)[:,None,None,:]/z
                    c=sum(cmi(four[:,:,:,i]) for i in range(n))
                    assert abs(c-u+cmi(three(l,T)))<2e-13
                    chi=(2/r)*g(r/4)-(h(r-l)-S(r))/l
                    assert -1e-13<=chi and u<=2*l*chi+(2+4*l/r)*J(2*b)+1e-13
                    assert abs(p.sum()-1)<1e-13
                    cases+=1
            for div in (8,16,32,64):
                a=1/div
                tot=0.
                for i in range(2*div,6*div):
                    l=i*a
                    p=K(l)[:,None,:]*K(a)[:,:,None]*K(r-l-a)[None,:,:]/z
                    tot+=H(p,p.transpose(1,0,2))
                    F=K(l)*np.exp(m*(l-r/2))/np.sqrt(z)
                    G=K(r-l-a)*np.exp(m*(r-l-a-r/2))/np.sqrt(z)
                    F1=K(l+a)*np.exp(m*(l+a-r/2))/np.sqrt(z)
                    G1=K(r-l)*np.exp(m*(r-l-r/2))/np.sqrt(z)
                    assert abs(np.sum(F*G)-np.exp(S(r-a)-S(r)-m*a))<1e-13
                    # The Taylor remainder, with its exact sign.
                    delta=(g(l)-g(l+a)-2*m*a)
                    c=np.sum((F*G1-F1*G)*np.log(F/G))
                    lin=np.sum(F*(G-G1)+G*(F-F1))
                    rem=-np.sum(G*(F1*np.log(F1/F)-F1+F)+F*(G1*np.log(G1/G)-G1+G))
                    assert abs(delta-c-lin-rem)<1e-12 and rem<1e-13
                    assert 2*H(p,p.transpose(1,0,2))<=c+1e-13
                obs.append(tot/(J(4.)+1e-60))
    # Analytic witness parameters with no need to enumerate 2^(3R) vertices.
    witness=[]
    for R in (80,128,256,512,1024):
        d=2**(3*R)
        K=R**6
        assert Fraction(2*d,2**(R**2//2))+Fraction(K*(K+1),2*d)<1
        b=8*log(R)
        assert 16*log(R)<R
        Jerr=2*(1/R+R**-2/2+2*exp(-R))
        assert 3*log(2)>2 and d>R # bound the two missing vacuum terms above and below
        D=(1-1/K)*(1-2/K)*(1-exp(-.5))*(1-exp(-b/2))*(1-exp(-(R-b-1)/2))
        D/=exp(1/(2*R))+K*exp(-R/2)/2+exp(-R)
        witness.append([R,Jerr,D])
    return dict(information_cases=cases,drift_filtrations=len(obs),
                largest_sample_H_over_J=max(obs),edge_graph=[x for x in witness])
