#!/usr/bin/env python3
"""ETD43 local actual Wilson comparison checks; no Wilson Gibbs sampling.
Exact moments/geometry plus high-precision 1D quadrature diagnostics.
The analytic proof, not these floating outputs, establishes uniform estimates.
"""
from __future__ import annotations
import argparse, itertools, json, math
from fractions import Fraction
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.integrate import quad

mp.mp.dps = 60
HERE = Path(__file__).resolve().parent

def chi_moment(k, dim=3):
    return math.prod(dim+2*j for j in range(k))

def poly_mean(coeff, dim=3):
    return sum(Fraction(c)*chi_moment(j, dim) for j,c in enumerate(coeff))

def poly_square(coeff):
    out=[Fraction(0)]*(2*len(coeff)-1)
    for i,a in enumerate(coeff):
        for j,b in enumerate(coeff): out[i+j]+=a*b
    return out

def exact_checks():
    cases={
      'geo_raw': ([Fraction(3,8),Fraction(-1,3),Fraction(1,24)],3,Fraction(1,32)),
      'geo_calibrated': ([Fraction(5,8),Fraction(-5,12),Fraction(1,24)],3,Fraction(5,192)),
      'chord_first_precision': ([Fraction(15,64),0,Fraction(-1,64)],3,Fraction(45,2048)),
      'chord_calibrated': ([Fraction(-15,64),Fraction(5,32),Fraction(-1,64)],3,Fraction(15,4096)),
      'u1_geo_calibrated': ([Fraction(1,8),Fraction(-1,4),Fraction(1,24)],1,Fraction(1,192)),
      'u1_chord_calibrated': ([Fraction(3,64),Fraction(-6,64),Fraction(1,64)],1,Fraction(3,4096))}
    out={}
    for name,(co,dim,target) in cases.items():
        assert poly_mean(co,dim)==0
        val=poly_mean(poly_square(co),dim)/8
        assert val==target
        out[name]={'mean':'0','affinity_coefficient':str(val)}
    shapes=[(4,4,4,4),(4,6,4,6),(6,4,6,4)]
    geometry=[]
    for shape in shapes:
        sites=list(itertools.product(*(range(n) for n in shape)))
        private={(x,0) for x in sites if sum(x[1:])%2==0}
        incid={e:0 for e in private}
        nfaces=0; marked=0
        def step(x,k):
            a=list(x);a[k]=(a[k]+1)%shape[k];return tuple(a)
        for x in sites:
            for i,j in itertools.combinations(range(4),2):
                face=[(x,i),(step(x,i),j),(step(x,j),i),(x,j)]
                hit=[e for e in face if e in private]
                assert len(hit)<=1
                assert len(hit)==int(i==0 or j==0)
                for e in hit:incid[e]+=1
                marked+=len(hit);nfaces+=1
        assert len(private)==len(sites)//2
        assert set(incid.values())=={6}
        geometry.append({'shape':list(shape),'sites':len(sites),'private_links':len(private),'faces_checked':nfaces,'marked_faces':marked})
    return {'polynomial_moments':out,'geometry':geometry}

def breaks(R):
    vals=[mp.mpf(0)]+[mp.mpf(k) for k in (1,2,4,8,16) if k<R]+[R]
    return vals

def scaled_weights(h, kind):
    h=mp.mpf(h);scale=mp.sqrt(max(h,mp.mpf(1)))
    R=(mp.pi if kind=='geo' else 2)*scale
    def p(x):
        z=x/scale
        if kind=='geo':
            if x==0:return mp.mpf(1)
            return mp.exp(h*(mp.cos(z)-1))*(mp.sin(z)/z)**2
        return mp.exp(-h*z*z/2)*mp.sqrt(max(mp.mpf(0),1-z*z/4))
    return h,scale,R,p

def affinity(h,kind,kappa):
    h,scale,R,p=scaled_weights(h,kind); kappa=mp.mpf(kappa)
    def q(x):return mp.exp(-kappa*(x/scale)**2/2)
    B=breaks(R)
    Zp=mp.quad(lambda x:x*x*p(x),B)
    Zq=mp.quad(lambda x:x*x*q(x),B)
    M=mp.quad(lambda x:x*x*mp.sqrt(p(x)*q(x)),B)
    return M/mp.sqrt(Zp*Zq)

def optimum(h,kind):
    h,scale,R,p=scaled_weights(h,kind);B=breaks(R)
    def deriv(k):
        def q(x):return mp.exp(-k*(x/scale)**2/2)
        Zq=mp.quad(lambda x:x*x*q(x),B)
        M=mp.quad(lambda x:x*x*mp.sqrt(p(x)*q(x)),B)
        tq=mp.quad(lambda x:x**4*q(x),B)/Zq
        tm=mp.quad(lambda x:x**4*mp.sqrt(p(x)*q(x)),B)/M
        return tq-tm
    guess=h-mp.mpf(1)/6 if kind=='geo' else h+mp.mpf(1)/4+mp.mpf(5)/(16*max(h,1))
    k=mp.findroot(deriv,(guess,guess+mp.mpf('0.05')),tol=mp.mpf('1e-45'))
    assert k>=0
    return k,affinity(h,kind,k)

def newman(x,n):
    x=np.asarray(x,dtype=float)
    a=np.exp(-np.arange(1,n,dtype=float)/math.sqrt(n))
    t=np.prod((a[:,None]-x.reshape(1,-1))/(a[:,None]+x.reshape(1,-1)),axis=0)
    out=x.reshape(-1)*(1-t)/(1+t)
    out=np.where(x.reshape(-1)==0,0,out)
    return out.reshape(x.shape)

def rational_checks():
    rows=[]
    xx=np.unique(np.r_[0,np.geomspace(1e-20,1,351),np.linspace(0,1,501)])
    for n in (5,9,16,25,64,100,256):
        delta=3*math.exp(-math.sqrt(n)); rr=newman(xx,n)
        err=float(np.max(np.abs(rr-xx)))
        assert np.all(rr>=-2e-15)
        assert err<=delta+3e-15
        jj=rr+delta
        assert np.all(jj>=xx-3e-15)
        assert np.all(jj<=xx+2*delta+3e-15)
        rows.append({'n':n,'grid_points':len(xx),'delta':delta,'maximum_observed_abs_error':err})
    integral=[]
    for h in (0,.5,4,16,64):
        # r=2sin(theta/2) resolves the exact square-root endpoint smoothly.
        def base(th):
            r=2*math.sin(th/2)
            return r*r*math.exp(-h*r*r/2)*math.cos(th/2)
        zg=quad(base,0,math.pi,epsabs=1e-12,epsrel=1e-12)[0]
        zp=quad(lambda th:base(th)*math.cos(th/2),0,math.pi,epsabs=1e-12,epsrel=1e-12)[0]
        assert zp/zg>=3*math.pi/16-2e-12
        for n in (9,25,64):
            delta=3*math.exp(-math.sqrt(n))
            def jn(th):return float(newman(np.array([math.cos(th/2)]),n)[0])+delta
            zq=quad(lambda th:base(th)*jn(th),0,math.pi,epsabs=1e-12,epsrel=1e-12)[0]
            mix=quad(lambda th:base(th)*math.sqrt(max(0,math.cos(th/2)*jn(th))),0,math.pi,epsabs=1e-12,epsrel=1e-12)[0]
            ar=mix/math.sqrt(zp*zq); ratio=zq/zp
            bound=1+32*delta/(3*math.pi)
            assert 1-2e-12<=ratio<=bound+2e-12
            assert ratio**(-.5)-2e-12<=ar<=1+2e-12
            integral.append({'h':h,'n':n,'normalizer_ratio':ratio,'normalizer_ratio_bound':bound,'affinity':ar,'affinity_lower':ratio**(-.5)})
    return {'newman_grid':rows,'actual_radial_integrals':integral}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',default=str(HERE/'checks.json'));ap.add_argument('--quick',action='store_true');args=ap.parse_args()
    result={'status':'PASS','scope':'Exact finite algebra/geometry and floating 1D diagnostics; no interval or Gibbs certificate','precision_decimal_digits':mp.mp.dps,'exact':exact_checks(),'rational':rational_checks()}
    print('exact polynomial/geometry and rational checks PASS',flush=True)
    hs=(16,64,256) if args.quick else (4,16,64,256,1024)
    asym=[]
    for h in hs:
        for kind,power,target in [('geo',2,mp.mpf(5)/192),('chord',4,mp.mpf(15)/4096)]:
            k,a=optimum(h,kind)
            value=(1-a)*h**power
            asym.append({'h':h,'chart':kind,'optimal_precision':mp.nstr(k,30),'affinity':mp.nstr(a,50),'scaled_defect':mp.nstr(value,30),'asymptotic_target':mp.nstr(target,30)})
            assert 0<a<1
            if h>=256:assert abs(value/target-1)<mp.mpf('.05')
            print(f'h={h} {kind}: scaled defect {mp.nstr(value,18)}, target {mp.nstr(target,18)}',flush=True)
    result['asymptotic_diagnostics']=asym
    Path(args.out).write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('ALL CHECKS PASS',flush=True)

if __name__=='__main__':main()
