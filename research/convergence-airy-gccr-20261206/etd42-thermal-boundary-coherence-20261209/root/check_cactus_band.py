#!/usr/bin/env python3
"""BW4: exact angular algebra and continuous rooted SU(2) band diagnostics.

The complete connected-cactus theorem is analytic. The finite quadratures
here are diagnostics, not interval spectra or 4D Wilson sampling.
"""
from __future__ import annotations
from fractions import Fraction as F
import json
import math
from pathlib import Path
import numpy as np
from scipy import linalg, special
import sympy as sy
from check_coherence_band import jackson_coefficients
from check_band_cold import kernel_grid, spline


def exact():
    x=sy.Symbol('x'); recurrence=norms=comparisons=0
    for ell in range(7):
        for k in range(11):
            a=ell+1
            poly=sy.gegenbauer(k,a,x)
            rhs=2*(k+a)*x*poly-(k+2*a-1)*(sy.gegenbauer(k-1,a,x) if k else 0)
            assert sy.expand((k+1)*sy.gegenbauer(k+1,a,x)-rhs)==0
            recurrence+=1
            numerator=(k+1)*(k+2*ell+2); denominator=(k+ell+1)*(k+ell+2)
            assert denominator-numerator==ell*(ell+1)
            assert F(numerator,4*denominator)<=F(1,4)
            comparisons+=1
            total=F(0)
            for (deg,),coef in sy.Poly(poly*poly,x).terms():
                if deg%2:continue
                r=deg//2
                moment=F(2*math.factorial(2*r)*math.factorial(2*ell+2),
                         4**(r+ell+1)*math.factorial(r)*math.factorial(ell+1)*math.factorial(r+ell+1))
                total+=F(int(coef.p),int(coef.q))*moment
            expected=F(math.factorial(k+2*ell+1),4**ell*math.factorial(k)*(k+ell+1)*math.factorial(ell)**2)
            assert total==expected
            norms+=1
    return {'polynomial_recurrences':recurrence,'independent_Haar_radial_norms':norms,
            'exact_angular_entry_comparisons':comparisons}


def cell(beta,ell,R,Q):
    x,weight=special.roots_jacobi(Q,ell+.5,ell+.5)
    ns=np.arange(R+1)
    logh=(-2*ell*math.log(2)+special.gammaln(ns+2*ell+2)-special.gammaln(ns+1)
          -np.log(ns+ell+1)-2*special.gammaln(ell+1))
    basis=np.stack([special.eval_gegenbauer(int(k),ell+1,x)*np.exp(-logh[k]/2) for k in ns],axis=1)
    gram=(basis.T*(2/math.pi*weight))@basis
    gramerr=float(np.max(np.abs(gram-np.eye(R+1))))
    assert gramerr<2e-9
    mag=(basis.T*(2/math.pi*weight*np.exp(beta*(x-1))))@basis
    c=special.ive(ns+ell+1,beta)/special.ive(1,beta)
    return c[:,None]**2*mag*c[None,:]**2,gramerr


def continuous():
    rows=[]
    for beta in (1.,4.,16.,64.):
        R=int(math.ceil(8*math.sqrt(beta)+8)); Q=max(180,3*R+80)
        base,e0=cell(beta,0,R,Q)
        lam=float(linalg.eigvalsh(base,subset_by_index=[R,R])[0])
        diff=np.arange(R+1)[:,None]-np.arange(R+1)[None,:]
        for ell in range(7):
            g,err=cell(beta,ell,R,Q)
            violation=float(np.max(g-base))
            assert violation<3e-12
            for w in (1,max(2,int(math.ceil(math.sqrt(beta)))),max(3,int(math.ceil(4*math.sqrt(beta))))):
                co=jackson_coefficients(w)
                kernel=np.array([[float(co.get(int(d),0)) for d in row] for row in diff])
                ga=g*kernel;ba=base*kernel
                l=float(linalg.eigvalsh(ga,subset_by_index=[R,R])[0])
                lb=float(linalg.eigvalsh(ba,subset_by_index=[R,R])[0])
                assert l<=lb+3e-12
                rows.append({'beta':beta,'ell':ell,'radial_cutoff':R,'quadrature_order':Q,'w':w,
                             'rooted_angular_norm_over_class_norm':l/lb,
                             'filtered_class_perron_fraction':lb/lam,
                             'entry_dominance_max_violation':violation,'radial_gram_max_error':err})
    return rows


def collective():
    x,weights,g=kernel_grid(400)
    lam=(3-math.sqrt(8))**1.5
    c0=0.23388025968462546317
    rows=[]
    for M in (1,4,16,64,256,1024):
        for d in (.5,1.,2.):
            c=d*math.sqrt(M)
            gc=g*spline((x[:,None]-x[None,:])/c)
            local=float(linalg.eigvalsh(gc,subset_by_index=[len(x)-1,len(x)-1])[0]/lam)
            ratio=math.exp(M*math.log(local))
            rows.append({'M':M,'d':d,'scaled_width_c':c,'collective_perron_fraction':ratio,
                         'successive_limit':math.exp(-c0/(d*d))})
    for d in (.5,1.,2.):
        last=[r for r in rows if r['d']==d][-1]
        assert abs(last['collective_perron_fraction']-last['successive_limit'])<.02
    return rows


def main():
    d={'status':'PASS','exact':exact(),'continuous_angular_blocks':continuous(),
       'collective_limit_diagnostics':collective(),
       'scope':'Exact finite coefficient checks and floating continuous-Haar/analytic-kernel diagnostics. Infinite-sector, connected-bridge and successive-limit theorems are in BW4. No interval acceptance or target4D claim.'}
    Path('cactus_band_results.json').write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
    print('PASS',json.dumps(d['exact'],sort_keys=True),'continuous rows',len(d['continuous_angular_blocks']),
          'collective cases',len(d['collective_limit_diagnostics']))


if __name__=='__main__':main()
