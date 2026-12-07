#!/usr/bin/env python3
"""JD1--JD3. Exact Fraction certificates and separately labelled quadrature diagnostics.

Run: OPENBLAS_NUM_THREADS=1 python jd_checks.py
No Monte Carlo, private data, or surrogate-law inference is used.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
import json


def atan_interval(x, n=48):
    s = sum(((-1)**k * x**(2*k+1)/F(2*k+1) for k in range(n)), F(0))
    t = (-1)**n*x**(2*n+1)/F(2*n+1)
    return min(s,s+t), max(s,s+t)


def pi_interval():
    a,b=atan_interval(F(1,5)); c,d=atan_interval(F(1,239))
    return 16*a-4*d,16*b-4*c


PI_L, PI_U=pi_interval()


def haar_even(n):
    return F(comb(2*n,n), (n+1)*4**n)


def J_interval(r,n,N=48):
    """J_n(r)=E_Haar[w^(2n) exp(rw)], positive even series plus geometric tail."""
    terms=[r**(2*k)/F(factorial(2*k))*haar_even(n+k) for k in range(N+1)]
    lower=sum(terms[:N],F(0))
    q=r*r/F((2*N+1)*(2*N+2))
    assert q<1
    return lower, lower+terms[N]/(1-q)


def even_poly_interval(coeff,r):
    lo=hi=F(0)
    for n,c in coeff.items():
        a,b=J_interval(r,n)
        lo+=c*(a if c>=0 else b)
        hi+=c*(b if c>=0 else a)
    return lo,hi


def P_square(beta):
    return {1:beta**2,2:-F(2,3)*beta**4,3:F(17,45)*beta**6,
            4:-F(4,45)*beta**8,5:F(4,225)*beta**10}


def Q_square(beta):
    return {1:beta**2,2:-F(2,3)*beta**4,3:F(1,9)*beta**6}


def ceil_rat(x,d=10**12):
    return F(-((-x.numerator*d)//x.denominator),d)


def floor_rat(x,d=10**12):
    return F((x.numerator*d)//x.denominator,d)


def exp_interval(x,N=48):
    assert x>=0
    lower=sum((x**k/F(factorial(k)) for k in range(N)),F(0))
    nxt=x**N/F(factorial(N)); ratio=x/F(N+1)
    assert ratio<1
    return lower,lower+nxt/(1-ratio)


def certificate(beta,omega=F(0)):
    # Q=x-x^3/3 <= tanh x <= P=x-x^3/3+2x^5/15; Q>=0 here.
    assert 0<beta<1
    z_l,z_u=J_interval(6*beta,0)
    b_l=even_poly_interval(Q_square(beta),6*beta)[0]/z_u
    b_u=even_poly_interval(P_square(beta),6*beta)[1]/z_l
    m0_l=even_poly_interval(Q_square(beta),F(0))[0]
    m0_u=even_poly_interval(P_square(beta),F(0))[1]
    # Odd Haar moments: E|w|=4/(3pi), E|w|^3=8/(15pi), E|w|^5=32/(105pi).
    m1_u=(F(4,3)*beta-F(8,45)*beta**3+F(64,1575)*beta**5)/PI_L
    qbar_l=m0_l-m1_u*m1_u
    tanh_l=beta-beta**3/3
    qmax_u=m0_u-tanh_l*tanh_l/(2*PI_U)
    # Round only OUTWARDS to concise exact rational inputs.
    B=ceil_rat(b_u); Z=ceil_rat(z_u)
    qbar=floor_rat(qbar_l); qmax=ceil_rat(qmax_u)
    k=1/(B*Z)
    assert qbar>0 and 0<k*qmax<1
    E_l,E_u=exp_interval(omega)
    E=ceil_rat(E_u)
    s=1-k*(2-k*qmax)*qbar/(Z*E)
    assert 0<s<1
    crit=625*B*B*E*E*s # >= (5 exp(omega/2) sqrt(B) s^(1/4))^4.
    return dict(beta=str(beta), omega=str(omega), B=str(B), Z=str(Z), exp_omega_upper=str(E), qbar_lower=str(qbar),
                qmax_upper=str(qmax), s=str(s), criterion_exact_below_one=crit<1,
                criterion_decimal=float(crit), rate_upper_decimal=float(crit)**.25,
                old_25B_lower_decimal=float(25*b_l*E_l), old_gate_certified_fails=25*b_l*E_l>1,
                prefactor_upper_decimal=float(s)**-.5)


def rational_checks():
    # P' + P^2 - 1 = x^6(85 - 20x^2 + 4x^4)/225,
    # quadratic in x² positive since discriminant 400 - 1360 < 0.
    assert 20**2-4*4*85<0
    assert PI_L>F(314159265358979,10**14)
    assert PI_U<F(314159265358980,10**14)
    # Explicit fourth-order Haar angular formula by tensor contraction.
    for i in range(101):
        c=F(i,100)
        d=2*F(1,8)-2*(1+2*c*c)/24
        assert d==(1-c*c)/6
    # Compressed cycle independent-set group sizes. L >=4, L even.
    for n in range(2,101):
        selected=list(range(0,2*(n//2),2))
        pairs=[{(i-1)%n,i} for i in selected]
        assert len(set().union(*pairs))==2*(n//2)
        assert sum(len(a & b)>0 for j,a in enumerate(pairs) for b in pairs[j+1:])==0
    out=[certificate(b) for b in [F(343,1000),F(351,1000),F(44,125),F(353,1000)]]
    assert out[2]['criterion_exact_below_one']
    assert out[2]['old_gate_certified_fails']
    assert not out[3]['criterion_exact_below_one']
    mixed=certificate(F(3,10),F(37,100))
    assert mixed['criterion_exact_below_one'] and mixed['old_gate_certified_fails']
    c=out[2]; B=F(c['B']); s=F(c['s'])
    assert 625*B*B*s < F(997,1000)**4
    assert 1/s < F(107,100)**2
    n=8192
    slab=F(4*n*n,5)*F(107,100)*F(997,1000)**n/(1-F(997,1000))
    assert slab<F(1,2)
    return {'status':'EXACT-FINITE-CERTIFICATE','pi_width':float(PI_U-PI_L),
            'haar_fourth_order_identities':101,'cycle_group_sizes':99,'certificates':out,
            'beta_44_125_simple_rate_bound':'5v < 997/1000',
            'beta_44_125_prefactor_bound':'s^(-1/2) < 107/100',
            'isotropic_finite_check':{'period':n,'slab_ratio_upper':float(slab),'slab_below_half':True,
                                     'global_bound':'b < 2^(-8192), conditional on inherited MT1/AC-Haar'},
            'center_even_mixed_adapter':mixed}


def diagnostics():
    import math
    import numpy as np
    from scipy.special import roots_legendre, roots_jacobi, iv
    g,wg=roots_legendre(72); z=(g+1)/2; wz=wg/2
    gw,ww=roots_jacobi(128,.5,.5); ww=ww*2/math.pi

    def Z(r):
        return 1. if r==0 else 2*iv(1,r)/r

    def one_axis(b):
        weights=ww*np.exp(6*b*gw)/Z(6*b)
        return np.sum(weights*np.tanh(b*gw)**2)

    def disk(b,c,h):
        # Coordinates a=e1,b=(c,sqrt(1-c²),0,0); h=(p,q,r,0).
        ang=math.acos(c)
        points=[0.,2*math.pi]
        for offset in [0,ang]:
            for j in range(-2,5):
                t=offset+math.pi/2+j*math.pi
                if 0<t<2*math.pi:points.append(t)
        points=sorted(set(points));gt,wt=roots_legendre(40)
        total=0.
        for a0,a1 in zip(points,points[1:]):
            th=(a0+a1)/2+(a1-a0)/2*gt
            weights=wt*(a1-a0)/2/(2*math.pi)
            x=np.sqrt(z)[:,None]*np.cos(th)[None,:]
            y=np.sqrt(z)[:,None]*np.sin(th)[None,:]
            arg=h[0]*x+h[1]*y
            base=np.cosh(arg)*iv(0,h[2]*np.sqrt(1-z))[:,None]
            f=np.tanh(b*np.abs(x))*np.tanh(b*np.abs(c*x+math.sqrt(1-c*c)*y))
            total+=np.sum(wz[:,None]*weights[None,:]*base*f)
        return total/Z(float(np.linalg.norm(h)))

    tests=[];worst_slack=1.
    for b in [.1,.3,.352,.7]:
        B=one_axis(b)
        for c in [0.,.25,.5,.75,.99,1.]:
            for hdir in [(1.,0.,0.),(0.,0.,1.)]:
                h=np.array(hdir)*6*b
                value=disk(b,c,h)
                D=.5-(math.sqrt(1-c*c)+c*math.asin(c))/math.pi
                loss=b*b*D/(2*Z(6*b)*math.cosh(b)**4)
                upper=B-loss
                assert value<=upper+2e-10
                worst_slack=min(worst_slack,upper-value)
                tests.append((b,c,hdir,value,upper))
    # Haar angular mean identity, using independent one-axis integration.
    angular=np.sum(ww*(.5-(np.sqrt(1-gw*gw)+gw*np.arcsin(gw))/math.pi))
    target=.5-32/(9*math.pi**2)
    assert abs(angular-target)<1e-10
    return {'status':'NUMERICAL-DIAGNOSTIC','disk_cases':len(tests),
            'smallest_upper_slack':worst_slack,'angular_mean_error':abs(angular-target),
            'selected_cases':[{'beta':b,'abs_gram':c,'hdir':h,'joint':v,'angular_upper':u}
                              for b,c,h,v,u in tests if b==.352 and c in [0.,.5,1.]]}


if __name__=='__main__':
    print(json.dumps({'exact':rational_checks(),'diagnostic':diagnostics()},indent=2))
