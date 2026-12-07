#!/usr/bin/env python3
"""PS1--PS3 checks. Rational acceptance is distinct from mp diagnostics.

Run: OPENBLAS_NUM_THREADS=1 python checks.py
No simulation of interacting Wilson ensembles, cutoff extrapolation or gap proof.
"""
from fractions import Fraction as F
from math import factorial
import json
import mpmath as mp

mp.mp.dps = 65

def dec(x, n=24):
    return mp.nstr(x, n)

def haar_int(fun):
    return (2/mp.pi)*mp.quad(lambda x: mp.sqrt(1-x*x)*fun(x), [-1, 0, 1])

def inv(x, s):
    return (x-mp.tanh(s))/(1-x*mp.tanh(s))

def jac_inv(x, s):
    return (mp.cosh(s)-x*mp.sinh(s))**(-3)

def weight(x, theta):
    return (1+x/4)*mp.exp(theta*x)

def ps1():
    errors=[]
    score_rows=[]
    for theta in map(mp.mpf, ['-1','0','2']):
        z=haar_int(lambda x: weight(x,theta))
        a=haar_int(lambda x: weight(x,theta)*x)/z
        b=haar_int(lambda x: weight(x,theta)*x*x)/z
        for s in map(mp.mpf,['0.25','1']):
            zs=haar_int(lambda y: weight(inv(y,s),theta)*jac_inv(y,s))
            aa=haar_int(lambda y: weight(inv(y,s),theta)*jac_inv(y,s)*inv(y,s))/zs
            bb=haar_int(lambda y: weight(inv(y,s),theta)*jac_inv(y,s)*inv(y,s)**2)/zs
            err=max(abs(zs/z-1),abs(aa-a),abs((bb-aa*aa)-(b-a*a)))
            errors.append(err)
            assert err < mp.mpf('1e-50')
            score_rows.append({'theta':str(theta),'flow':str(s),'variance':dec(b-a*a),'error':dec(err)})
    t0,t1=mp.mpf('-0.8'),mp.mpf('1.3')
    z0,z1=[haar_int(lambda x:weight(x,t)) for t in (t0,t1)]
    cross=haar_int(lambda x:mp.sqrt(weight(x,t0)*weight(x,t1)))
    h=cross/mp.sqrt(z0*z1)
    common=2*cross/(z0+z1)
    assert abs(common-h/mp.cosh(mp.log(z0/z1)/2)) < mp.mpf('1e-60')
    s=mp.mpf('0.75')
    zz=[haar_int(lambda y:weight(inv(y,s),t)*jac_inv(y,s)) for t in (t0,t1)]
    cc=haar_int(lambda y:mp.sqrt(weight(inv(y,s),t0)*weight(inv(y,s),t1))*jac_inv(y,s))
    errors += [abs(zz[0]/z0-1),abs(zz[1]/z1-1),abs(cc/cross-1)]
    assert max(errors) < mp.mpf('1e-50')
    for s in map(mp.mpf,['-1','0.25','1']):
        for x in map(mp.mpf,['-0.9','-0.2','0.3','0.8']):
            forward=(x+mp.tanh(s))/(1+x*mp.tanh(s))
            assert abs(inv(forward,s)-x)<mp.mpf('1e-60')
            # S^3 length after the exact one-link frozen-staple flow.
            den=mp.cosh(s)+x*mp.sinh(s)
            assert abs(forward**2+(1-x*x)/den**2-1)<mp.mpf('1e-60')
    return {'status':'NUMERICAL-DIAGNOSTIC; theorem from exact common change of variables',
            'cases':score_rows,'max_error':dec(max(errors)),
            'full_normalized_affinity':dec(h),'common_mass_affinity':dec(common),
            'log_mass_ratio':dec(mp.log(z0/z1)),
            'different_label_maps_counterexample':{'mean_shift':4,'before':dec(mp.exp(-2)),'after':'1'}}

def ps2():
    h=F(1,10)
    upper=-h*h/F(5)+F(34,3)*h**4+F(64,9)*h**8
    assert upper<0
    # Exact Gaussian-polynomial/Cauchy bounds used in the proof:
    # m0 /sqrt(pi)>=1/2; m2/sqrt(pi)>= (1/2)^2/(1/2+3/4)=1/5.
    m0_lower=F(1,2)
    m2_lower=F(1,2)**2/(F(1,2)+F(3,4))
    mu4_upper=F(1,2)/m0_lower
    assert m2_lower==F(1,5) and mu4_upper==1
    c=lambda s:(mp.exp(-s)*mp.erfc(1-s/2)+mp.exp(s)*mp.erfc(1+s/2))/(2*mp.erfc(1))
    hh=mp.mpf(1)/10
    c2,c3,c4=[c(n*hh) for n in (2,3,4)]
    determinant=c2*c4-c3*c3
    assert determinant<mp.mpf(upper.numerator)/upper.denominator<0
    square_det=4*(c2*c4-c3*c3)*(c2*c4+c3*c3)
    assert square_det<0
    return {'status':'EXACT-FINITE-CERTIFICATE for rational upper; erfc values diagnostic',
            'omega':'1','tau':'1/2','positive_times':['1/10','1/5'],
            'mu2_interval':['1/5','1'],'mu4_upper':'1',
            'det_normalized_upper_exact':str(upper),
            'det_normalized_upper_decimal':dec(mp.mpf(upper.numerator)/upper.denominator),
            'det_erfc_diagnostic':dec(determinant),'even_square_det_diagnostic':dec(square_det),
            'covariance_at_2h_3h_4h':[dec(v) for v in (c2,c3,c4)]}

def ps3():
    # e=1. Independently evaluate momentum and energy variables with their prefactors.
    rows=[]
    for tau in map(mp.mpf,['0.1','0.5','2']):
        for s in map(mp.mpf,['0','0.5','2','10']):
            momentum=mp.quad(lambda k:k**4*mp.exp(-4*tau*k*k-2*s*k),[0,1,mp.inf])/(8*mp.pi**2)
            spectral=mp.quad(lambda E:E**4*mp.exp(-tau*E*E-s*E),[0,1,mp.inf])/(256*mp.pi**2)
            assert abs(momentum/spectral-1)<mp.mpf('1e-50')
            if s==0:
                closed=3/(2048*mp.pi**mp.mpf('1.5')*tau**mp.mpf('2.5'))
                assert abs(momentum/closed-1)<mp.mpf('1e-50')
            rows.append({'tau':str(tau),'time':str(s),'G':dec(momentum)})
        susceptibility=mp.quad(lambda E:E**3*mp.exp(-tau*E*E),[0,1,mp.inf])/(128*mp.pi**2)
        assert abs(susceptibility*(256*mp.pi**2*tau*tau)-1)<mp.mpf('1e-50')
    tail=[]
    for s in map(mp.mpf,['10','100','1000']):
        # u=2sk avoids unreliable direct integration of a narrowing peak.
        scaled=mp.quad(lambda u:u**4*mp.exp(-u-u*u/(s*s)),[0,1,mp.inf])/24
        tail.append({'tau':'1','time':str(s),'G_over_asymptote':dec(scaled)})
    soft=[]
    for L in [16,64,256,1024]:
        k=2*mp.pi/L
        q=mp.exp(-2*k)
        soft.append({'L':L,'ell':1,'neutral_quadratic_correlation':dec(q)})
    m=mp.mpf(1);tau=mp.mpf('0.5');s=mp.mpf(2)
    def gm(t):
        return mp.quad(lambda k:k**6/(k*k+m*m)*mp.exp(-4*tau*k*k-2*mp.sqrt(k*k+m*m)*t),[0,1,mp.inf])/(8*mp.pi**2)
    ratio=gm(s)/gm(0)
    assert ratio<=mp.exp(-2*m*s)
    return {'status':'PROVED-DRAFT exact spectral/integral formulas; evaluations NUMERICAL-DIAGNOSTIC',
            'spectral_density':'e^4 E^4 exp(-tau E^2)/(256 pi^2)',
            'equal_time_susceptibility':'3 e^4/(2048 pi^(3/2) tau^(5/2))',
            'spacetime_susceptibility':'e^4/(256 pi^2 tau^2)',
            'long_time_asymptote':'3 e^4/(32 pi^2 s^5)',
            'momentum_spectral_checks':rows,'long_time_ratios':tail,
            'neutral_soft_sources':soft,
            'massive_control_ratio':dec(ratio),'massive_control_upper':dec(mp.exp(-2*m*s))}

print(json.dumps({'base_commit':'381d76408692ff6cf1a804bfe19ef8db49d34b57',
                  'PS1':ps1(),'PS2':ps2(),'PS3':ps3(),
                  'physical_interacting_SU2_gap':'OPEN'},indent=2,sort_keys=True))
