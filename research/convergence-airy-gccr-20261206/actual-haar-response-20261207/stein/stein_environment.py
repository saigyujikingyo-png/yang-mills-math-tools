#!/usr/bin/env python3
"""Full 11-face, two-free-link original Wilson conditional.
Exact positive joint Haar series, no omitted boundary plaquettes.
"""
from fractions import Fraction as F
from math import factorial
from functools import lru_cache
import json
from stein_certificate import (add, mul, sub, scale, div, square, haar_moment,
                               exp_upper, sqrt_upper, choose_rational)


@lru_cache(None)
def base_moment(n):
    return haar_moment(n)


def positive_polynomial(a, b, degree, derivative=False):
    # F(sqrt(a+b*x)) or d/dz F(sqrt(z)) at z=a+b*x.
    assert a >= b >= 0 and degree >= 0
    poly = [F(0)]*(degree+1)
    power = [F(1)]
    for j in range(degree+1):
        den = 4**(j+1)*factorial(j)*factorial(j+2) if derivative else 4**j*factorial(j)*factorial(j+1)
        for n,v in enumerate(power):
            poly[n] += v/F(den)
        nxt = [F(0)]*(len(power)+1)
        for n,v in enumerate(power):
            nxt[n] += a*v
            nxt[n+1] += b*v
        power = nxt
    return tuple(poly)


@lru_cache(None)
def fixed_polynomials(beta, external, degree):
    assert beta >= 0 and external >= 0
    a, b = beta*beta+external*external, 2*beta*external
    p = positive_polynomial(a,b,degree)
    dp = positive_polynomial(a,b,degree,True)
    # d/dbeta F(sqrt(beta²+external²+2beta external x)).
    q = [F(0)]*(degree+2)
    for n,v in enumerate(dp):
        q[n] += 2*beta*v
        q[n+1] += 2*external*v
    zmax = (beta+external)**2
    # Tail ratios decrease after the first omitted positive term.
    first = zmax**(degree+1)/F(4**(degree+1)*factorial(degree+1)*factorial(degree+2))
    ratio = zmax/F(4*(degree+2)*(degree+3))
    assert ratio < 1
    tail_p = first/(1-ratio)
    df = zmax**(degree+1)/F(4**(degree+2)*factorial(degree+1)*factorial(degree+3))
    dr = zmax/F(4*(degree+2)*(degree+4))
    assert dr < 1
    tail_q = 2*(beta+external)*df/(1-dr)
    total_p = sum(positive_polynomial(zmax,F(0),degree))+tail_p
    total_q = 2*(beta+external)*sum(positive_polynomial(zmax,F(0),degree,True))+tail_q
    return p,tuple(q),tail_p,tail_q,total_p,total_q


def full_moments(beta, external, k, degree_f=32, degree_e=64):
    assert beta >= 0 and external >= 0 and 0 <= k < degree_e+2
    p,q,tp,tq,up,uq=fixed_polynomials(beta,external,degree_f)
    maxmoment=max(len(p)+3,len(q)+2)
    exps=[F(0)]*(maxmoment+1)
    term=F(1)
    for n in range(degree_e+1):
        if n: term*=k/F(n)
        for j in range(maxmoment+1):
            exps[j]+=term*base_moment(n+j)
    etail=term*k/F(degree_e+1)/(1-k/F(degree_e+2))
    eupper=exp_upper(k,degree_e)
    ep=eupper*tp+etail*up
    eq=eupper*tq+etail*uq
    def integrate(poly,j,tail):
        val=sum((v*exps[n+j] for n,v in enumerate(poly)),F(0))
        return val,val+tail
    nums=[integrate(p,j,ep) for j in range(4)]
    qnums=[integrate(q,j,eq) for j in (0,2)]
    z=nums[0]
    return [div(n,z) for n in nums], [div(n,z) for n in qnums], z


def point(beta, external, s):
    k=(4+s)*beta
    m,q,z=full_moments(beta,external,k)
    one=(F(1),F(1))
    c=scale(-1,sub(one,m[2]))
    # Exact weighted Bochner identity on unit S3.
    g=add(add((F(2),F(2)),m[2]),scale(k,sub(m[1],m[3])))
    g=add(g,scale(beta,sub(q[0],q[1])))
    assert g[0]>0
    a=choose_rational(scale(beta,div(c,g)))
    center=choose_rational(scale(beta,m[1]))
    residual=add(scale(beta*beta,m[2]),(center*center,center*center))
    residual=add(residual,scale(-2*beta*center,m[1]))
    residual=add(residual,scale(-2*a*beta,c))
    residual=add(residual,scale(a*a,g))
    assert residual[0]>0
    raw=scale(beta*beta,sub(m[2],square(m[1])))
    assert residual[1]<raw[0]
    return {'q':residual,'a':a,'center':center,'raw':raw,'z':z}


def certificate(beta,cells=32):
    external=5*beta
    h=F(1,cells)
    factor=exp_upper(beta*h)
    length=F(0)
    for i in range(cells):
        s=-1+F(2*i+1,cells)
        p=point(beta,external,s)
        length+=h*factor*(sqrt_upper(p['q'][1])+abs(p['a'])*beta*h)
    pm=point(beta,external,F(-1)); pp=point(beta,external,F(1))
    b=div(sub(pp['z'],pm['z']),add(pp['z'],pm['z']))
    normalized_lower=1-length*length/2
    assert length<F(1,4) and b[0]>F(1,100)
    result={'beta':str(beta),'external_source':'exp(5 beta v0)',
            'cells':cells,'half_fisher_length_upper':float(length),
            'half_fisher_length_upper_rational':str(length),
            'normalized_affinity_lower':float(normalized_lower),
            'scalar_imbalance_interval':[float(x) for x in b],
            'mixture_affinity_conservative_lower':float((1-b[1]**2)*normalized_lower),
            'points':{}}
    for s in [F(-1),F(0),F(1)]:
        p=point(beta,external,s)
        result['points'][str(s)]={'raw_variance':[float(x) for x in p['raw']],
                                 'residual':[float(x) for x in p['q']],
                                 'rational_control':str(p['a']),
                                 'rational_center':str(p['center'])}
    return result


def main():
    # Cross-check h=1 normalization and Bochner G against the independent
    # closed-form checker is done analytically in the proof and numerically
    # by interval intersection below (not counted as another ETD cycle).
    from stein_certificate import point_certificate
    for beta in [F(1,2),F(1),F(3,2),F(2)]:
        for s in [F(-1),F(0),F(1)]:
            old=point_certificate(beta,s)
            new=point(beta,F(0),s)
            # Different rational proposals may differ slightly, compare raw.
            assert max(old['raw_var'][0],new['raw'][0])<=min(old['raw_var'][1],new['raw'][1])
    print(json.dumps({'status':'EXACT-FINITE-CERTIFICATE',
                      'scope':'two parallel free links sharing one face, all 11 incident Wilson factors, Dirichlet-I exterior; local mark only',
                      'degree_bessel':32,'degree_exponential':64,
                      'results':[certificate(b) for b in [F(1,2),F(1),F(3,2),F(2)]]},
                     indent=2,sort_keys=True))


if __name__=='__main__': main()
