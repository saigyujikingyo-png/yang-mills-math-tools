#!/usr/bin/env python3
"""ETD28 exact finite algebra and continuous Haar diagnostics, not Gibbs."""
from fractions import Fraction as F
from itertools import product
import json
import math
import random
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import i0e
if not __debug__:
    raise RuntimeError('Assertions must be enabled')

def prod(xs):
    out=F(1)
    for x in xs:
        out*=x
    return out

def exact_checks():
    rng=random.Random(2808)
    cases=states=0
    for r in range(1,8):
        for _ in range(12):
            rows=[]
            numerator=denominator=F(0)
            for _q in range(3):
                weight=F(rng.randint(1,12),rng.randint(1,9))
                a=[F(rng.randint(1,12),rng.randint(1,9)) for _ in range(r)]
                t=[F(rng.randint(-9,9),10) for _ in range(r)]
                s0=rng.choice([-1,1])
                n=d=F(0)
                for signs in product([-1,1],repeat=r):
                    mass=weight*prod(a[i]*(1+t[i]*signs[i]) for i in range(r))
                    n+=mass*s0*math.prod(signs)
                    d+=mass
                    states+=1
                aq,fq=weight*prod(a),s0*prod(t)
                assert d==2**r*aq and n==d*fq
                rows.append((aq,fq))
                numerator+=n
                denominator+=d
            z=sum(aq for aq,_ in rows)
            bias=sum(aq*fq for aq,fq in rows)/z
            q2=sum(aq*fq*fq for aq,fq in rows)/z
            l1=sum(aq*abs(fq) for aq,fq in rows)/z
            assert bias==numerator/denominator
            assert bias*bias<=q2<=l1 and l1*l1<=q2
            replica=error=F(0)
            for aq,fq in rows:
                local=sum((1+s1*fq)*(1+s2*fq)*s1*s2/4
                          for s1,s2 in product([-1,1],repeat=2))
                replica+=aq*local/z
                error+=aq*(1-abs(fq))/(2*z)
            assert replica==q2 and error==(1-l1)/2
            cases+=1
    actual=F(9,10)*F(4,5)**2
    wrong=F(81,82)*F(4,5)**2
    assert actual!=wrong
    mobius=sharp=0
    for sign in [-1,1]:
        for j in range(1,20):
            a=F(j,20)
            rho=sign*2*a/(1+a*a)
            for k in range(-40,41):
                d=F(k,40)
                assert abs((d+rho)/(1+d*rho)-d)<=2*a
                mobius+=1
            d=-sign*a
            assert abs((d+rho)/(1+d*rho)-d)==2*a
            sharp+=1
    triples=triple_states=0
    for _ in range(32):
        raw=[rng.randint(1,11) for _ in range(4)]
        ps=[F(x,sum(raw)) for x in raw]
        s=[rng.choice([-1,1]) for _ in range(4)]
        a=[F(rng.randint(-12,12),5) for _ in range(4)]
        b=[F(rng.randint(-12,12),7) for _ in range(4)]
        mean=lambda xs:sum(p*x for p,x in zip(ps,xs))
        kappa=(mean([s[i]*a[i]*b[i] for i in range(4)])
               -mean([s[i]*a[i] for i in range(4)])*mean(b)
               -mean([s[i]*b[i] for i in range(4)])*mean(a)
               -mean(s)*mean([a[i]*b[i] for i in range(4)])
               +2*mean(s)*mean(a)*mean(b))
        value=F(0)
        for i,j,k in product(range(4),repeat=3):
            value+=ps[i]*ps[j]*ps[k]*(s[i]-s[j])*(a[i]-a[j])*(b[i]-b[k])
            triple_states+=1
        assert kappa==value
        triples+=1
    return dict(rational_orbit_cases=cases,enumerated_orbit_states=states,
                rational_mobius_cases=mobius,sharp_mobius_equalities=sharp,
                rational_cumulant_cases=triples,enumerated_replica_states=triple_states,
                actual_conditional_replica_q2=str(actual),wrong_sewn_replica_q2=str(wrong))

def gauss(n,left,right):
    x,w=leggauss(n)
    return (left+right)/2+(right-left)*x/2,w*(right-left)/2

def qmul(a,b):
    return np.concatenate((a[...,:1]*b[...,:1]-np.sum(a[...,1:]*b[...,1:],axis=-1,keepdims=True),
        a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])),axis=-1)

def comm(a,b):
    flip=np.array([1,-1,-1,-1])
    return qmul(qmul(qmul(a,b),a*flip),b*flip)

def continuous_checks():
    alpha,wa=gauss(160,0,math.pi)
    v,wv=gauss(200,0,1)
    c=1-2*np.sin(alpha[:,None])**2*v[None,:]
    wh=(2/math.pi)*wa[:,None]*np.sin(alpha[:,None])**2*wv[None,:]
    theta,wt=gauss(240,0,math.pi)
    ct,st=np.cos(theta),np.sin(theta)
    rows=[]
    maxerr=0.0
    for t in [0.0,0.001,0.25,1.0,4.0,16.0,64.0,256.0]:
        dp=float(np.sum(wh*np.exp(t*(c-1))))
        dm=float(np.sum(wh*np.exp(-t*(c+1))))
        kp=(1-i0e(t))/t if t else 1.0
        km=(i0e(t)-math.exp(-2*t))/t if t else 1.0
        tp=float(np.sum(wt*(1-theta/math.pi)*st*np.exp(t*(ct-1))))
        tm=float(np.sum(wt*(theta/math.pi)*st*np.exp(t*(ct-1))))
        err=max(abs(dp-kp),abs(dm-km),abs(tp-kp),abs(tm-km))
        assert err<3e-11,(t,err)
        maxerr=max(maxerr,err)
        bias=(kp-km)/(kp+km)
        post=float(np.sum(wt*st*(1-2*theta/math.pi)*np.exp(t*(ct-1))))
        post/=float(np.sum(wt*st*np.exp(t*(ct-1))))
        assert abs(post-bias)<3e-9,(t,post,bias)
        rows.append(dict(t=t,b_one_commutator=bias,Zminus_over_Zplus=km/kp,error=err))
    # Independent product: two commutator angles and their relative axis.
    th,wth=gauss(80,0,math.pi)
    u,wu=gauss(80,-1,1)
    cc,ss=np.cos(th),np.sin(th)
    one=(1-th/math.pi)*ss*wth
    zz=cc[:,None,None]*cc[None,:,None]-ss[:,None,None]*ss[None,:,None]*u[None,None,:]
    ww=one[:,None,None]*one[None,:,None]*wu[None,None,:]/2
    p2=theta*(math.pi-theta)*(2*math.pi-theta)*st/(6*math.pi)
    p2m=theta*(math.pi-theta)*(math.pi+theta)*st/(6*math.pi)
    tworows=[]
    maxtwo=0.0
    for t in [0.0,0.25,1.0,4.0,16.0,64.0]:
        dp=float(np.sum(ww*np.exp(t*(zz-1))))
        dm=float(np.sum(ww*np.exp(-t*(zz+1))))
        tp=float(np.sum(wt*p2*np.exp(t*(ct-1))))
        tm=float(np.sum(wt*p2m*np.exp(t*(ct-1))))
        err=max(abs(dp-tp),abs(dm-tm))
        assert err<3e-10,(t,err)
        maxtwo=max(maxtwo,err)
        bias=(tp-tm)/(tp+tm)
        assert abs(bias)<=1/3+1e-13
        tworows.append(dict(t=t,b_two_independent_commutators=bias,
                            b_correlated_inverse_pair=math.tanh(t),error=err))
    cmerr=0.0
    for n in range(1,25):
        chi=np.sin(n*theta)/st
        first=float(np.sum(wt*(1-theta/math.pi)*st*chi))
        second=float(np.sum(wt*p2*chi))
        cmerr=max(cmerr,abs(first-1/n),abs(second-1/n**3))
    assert cmerr<2e-11
    n=np.arange(1,4097,dtype=float)
    errors=[]
    for th0 in np.linspace(0,math.pi,257):
        if th0==0:
            vals=n
            target=math.pi**2/6
        elif th0==math.pi:
            vals=(-1)**(n-1)*n
            target=math.pi**2/12
        else:
            vals=np.sin(n*th0)/math.sin(th0)
            target=th0*(math.pi-th0)*(2*math.pi-th0)/(12*math.sin(th0))
        err=abs(float(np.sum(vals/n**3))-target)
        assert err<=1/4096+2e-12
        errors.append(err)
    rng=np.random.default_rng(2810)
    p=rng.normal(size=(512,4));p/=np.linalg.norm(p,axis=1)[:,None]
    q=rng.normal(size=(512,4));q/=np.linalg.norm(q,axis=1)[:,None]
    identity=np.zeros((512,4));identity[:,0]=1
    inverse_error=float(np.max(np.abs(qmul(comm(p,q),comm(q,p))-identity)))
    assert inverse_error<6e-15
    return dict(kind='NUMERICAL-DIAGNOSTIC; no Gibbs sampling or interval proof',
                single_commutator=rows,two_commutators=tworows,
                max_single_quadrature_error=maxerr,max_two_quadrature_error=maxtwo,
                character_moment_checks=48,max_character_moment_error=cmerr,
                p2_series_angle_checks=257,series_modes=4096,
                analytic_uniform_series_tail=1/4096,max_series_difference=max(errors),
                correlated_inverse_pair_cases=512,max_inverse_pair_error=inverse_error)

if __name__=='__main__':
    print(json.dumps(dict(status='PASS',exact=exact_checks(),continuous=continuous_checks()),
                     indent=2,sort_keys=True))
