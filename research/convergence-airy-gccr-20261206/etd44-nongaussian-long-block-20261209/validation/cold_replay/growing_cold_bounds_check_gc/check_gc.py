#!/usr/bin/env python3
"""Actual SU(2) one-face non-Gaussian vacuum correction.

Exact symbolic coefficient checks and floating continuous-Haar diagnostics.
No interval spectral acceptance or four-dimensional sampling is claimed.
"""
from __future__ import annotations
import argparse,json,math
from pathlib import Path
import numpy as np
import sympy as s
import scipy
from scipy import linalg,optimize,special
from numpy.polynomial.legendre import leggauss


def exact_checks():
    x,a=s.symbols('x a',real=True)
    om=s.sqrt(2)/2;r=3-2*s.sqrt(2)
    aa=(1+s.sqrt(2))/4;t=1+8*a
    H=t**s.Rational(-3,2)*x*s.exp(-a*x*x/t)
    P=s.simplify((s.diff(H,a,2)/48+2*H+s.diff(H,x,2)+s.diff(H,x,4)/6)/H+x**4/48)
    P=s.simplify(P.subs(a,aa))
    p3=x*x-3/(2*om)
    p5=x**4-5*x*x/om+15/(4*om**2)
    a3=s.sqrt(2)/32+s.Rational(55,384)
    a5=23*s.sqrt(2)/1536
    ell=s.Rational(153,64)-3*s.sqrt(2)/8
    checks=[]
    def ck(name,z):
        assert s.simplify(z)==0,(name,z)
        checks.append(name)
    ck('first-order Hermite decomposition',P-ell-a3*(1-r**2)*p3-a5*(1-r**4)*p5)
    def E(poly):
        ans=0
        for (k,),v in s.Poly(s.expand(poly),x).terms():
            assert k%2==0
            ans+=v*s.factorial2(k+1)/(2*om)**(k//2)
        return s.simplify(ans)
    ck('mean p3',E(p3));ck('mean p5',E(p5))
    ck('p3 norm',E(p3*p3)-3)
    ck('p5 norm',E(p5*p5)-30)
    ck('p3 p5 orthogonal',E(p3*p5))
    h=a3*p3+a5*p5
    ck('normalized vacuum correction',E(h))
    width=s.symbols('width',positive=True)
    gw=(4*width**s.Rational(3,2)/s.sqrt(s.pi))**s.Rational(1,2)*x*s.exp(-width*x*x/2)
    ck('Gaussian width tangent',s.diff(gw,width).subs(width,om)+p3*gw.subs(width,om)/2)
    c=s.simplify(30*a5*a5)
    ck('irreducible fidelity coefficient',c-s.Rational(2645,196608))
    kap=s.simplify(2*E(x**4*h)/5-6*(E(x*x)/3)*(2*E(x*x*h)/3))
    ck('one-component cumulant',kap-23*s.sqrt(2)/128)
    ck('variance correction',2*E(x*x*h)/3-(s.sqrt(2)/16+s.Rational(55,192)))
    ck('radial cumulant',2*E(x**4*h)-s.Rational(10,3)*E(x*x)*2*E(x*x*h)-5*kap)
    # Independent Gaussian integrations of the polynomials, not just moments.
    weight=4*om**s.Rational(3,2)/s.sqrt(s.pi)*x*x*s.exp(-om*x*x)
    for name,poly,target in [('p3_integral',p3,0),('p5_integral',p5,0),('p3_squared_integral',p3*p3,3),('p5_squared_integral',p5*p5,30)]:
        ck(name,s.integrate(weight*poly,(x,0,s.oo))-target)
    # Four convolutions: characteristic Edgeworth coefficient and I0/I1 correction.
    p=s.symbols('p',real=True)
    ck('four-link characteristic polynomial',4*(p**4-6*p*p)/24+2-(2-p*p+p**4/6))
    # Gaussian width tangent has no fifth-Hermite projection.
    ck('Gaussian tangent fifth component',E((-p3/2)*p5))
    hmin=s.simplify(h.subs(x,0))
    ck('positive polynomial repair minimum',hmin+s.Rational(3,32)+105*s.sqrt(2)/1024)
    H_u1=t**s.Rational(-1,2)*s.exp(-a*x*x/t)
    P_u1=s.simplify(((s.diff(H_u1,a,2)/48+s.diff(H_u1,x,2)+s.diff(H_u1,x,4)/6)/H_u1+x**4/48).subs(a,aa))
    p2=x*x-1/(2*om);p4=x**4-3*x*x/om+3/(4*om*om)
    b2=s.sqrt(2)/32+s.Rational(11,128);b4=a5;ell_u1=s.Rational(5,64)-s.sqrt(2)/8
    ck('U1 first-order even Hermite decomposition',P_u1-ell_u1-b2*(1-r**2)*p2-b4*(1-r**4)*p4)
    def E_u1(poly):
        ans=0
        for (k,),v in s.Poly(s.expand(poly),x).terms():
            assert k%2==0
            ans+=v*s.factorial2(k-1)/(2*om)**(k//2)
        return s.simplify(ans)
    ck('U1 p2 norm',E_u1(p2*p2)-1)
    ck('U1 p4 norm',E_u1(p4*p4)-6)
    ck('U1 p2 p4 orthogonality',E_u1(p2*p4))
    h_u1=b2*p2+b4*p4
    ck('U1 first-order normalization',E_u1(h_u1))
    kap_u1=s.simplify(2*E_u1(x**4*h_u1)-12*E_u1(x*x)*E_u1(x*x*h_u1))
    ck('U1 positive fourth cumulant',kap_u1-23*s.sqrt(2)/128)
    ck('U1 irreducible Gaussian fidelity coefficient',6*b4*b4-s.Rational(529,196608))
    cr=s.simplify((1-r**4)*c)
    return {'exact_identities':len(checks),'identities':checks,
            'omega':str(om),'r':str(r),'a3':str(a3),'a5':str(a5),
            'eigenvalue_relative_first':str(ell),'fidelity_coefficient':str(c),
            'rayleigh_coefficient':str(cr),'kappa1':str(kap),
            'radial_cumulant1':str(5*kap),'variance_first':str(s.sqrt(2)/16+s.Rational(55,192)),
            'fidelity_coefficient_float':float(c),'rayleigh_coefficient_float':float(cr),
            'kappa1_float':float(kap),'polynomial_repair_minimum':str(hmin),
            'u1_b2':str(b2),'u1_b4':str(b4),'u1_relative_eigenvalue_first':str(ell_u1),
            'u1_kappa1':str(kap_u1),'u1_fidelity_coefficient':str(s.Rational(529,196608))}


def actual_cell(beta,quad_order=512):
    om=1/math.sqrt(2);a3=math.sqrt(2)/32+55/384;a5=23*math.sqrt(2)/1536
    R=math.ceil(8*math.sqrt(beta));k=np.arange(1,R+1)
    iv=special.ive(np.arange(2*R+1),beta)
    c=iv[k]/iv[1];dk=c*c
    magnetic=iv[np.abs(k[:,None]-k[None,:])]-iv[k[:,None]+k[None,:]]
    G=(dk[:,None]*magnetic)*dk[None,:]
    vals,vecs=linalg.eigh(G,subset_by_index=[R-3,R-1],driver='evr')
    lam=float(vals[-1]);v=vecs[:,-1]
    z,w=leggauss(quad_order);xmax=min(14.,math.pi*math.sqrt(beta))
    x=(z+1)*xmax/2;weights=w*xmax/2;theta=x/math.sqrt(beta)
    sine=math.sqrt(2/math.pi)*np.sin(k[:,None]*theta[None,:])
    M=np.exp(-beta*(1-np.cos(theta))/2)
    u=beta**(-.25)*M*((dk*v)@sine)/math.sqrt(lam)
    if np.dot(weights,u*x)<0:u=-u
    norm=float(np.dot(weights,u*u));u=u/math.sqrt(norm)
    def gauss(width):
        f=x*np.exp(-width*x*x/2)
        return f/math.sqrt(float(np.dot(weights,f*f)))
    def deficit(width):
        f=gauss(width);overlap=float(np.dot(weights,u*f))
        return float(np.dot(weights,(u-overlap*f)**2))
    fit=optimize.minimize_scalar(deficit,bounds=(.4,1.0),method='bounded',options={'xatol':2e-13})
    width=float(fit.x);f=gauss(width);F_loss=deficit(width)
    coeff=beta**(-.25)*(sine@(weights*M*f))
    Rratio=float(np.dot(c**4,coeff*coeff)/lam)
    m2=float(np.dot(weights,x*x*u*u))/3
    m4=float(np.dot(weights,x**4*u*u))/5
    kappa=m4-3*m2*m2
    f0=gauss(om);p3=x*x-3/(2*om);p5=x**4-5*x*x/om+15/(4*om*om)
    h=a3*p3+a5*p5
    approximate=f0*(1+h/beta);approximate/=math.sqrt(float(np.dot(weights,approximate*approximate)))
    first_order_error=math.sqrt(float(np.dot(weights,(u-approximate)**2)))
    exact_h5=beta*float(np.dot(weights,u*f0*p5))/30
    # Independent continuous-Haar magnetic matrix checks at low indices.
    zz,ww=leggauss(512);th=(zz+1)*math.pi/2;ww=ww*math.pi/2
    mag_errors=[]
    for j,l in [(1,1),(1,2),(2,3),(3,3),(2,5),(4,5)]:
        q=(2/math.pi)*float(np.dot(ww,np.sin(j*th)*np.sin(l*th)*np.exp(-beta*(1-np.cos(th)))))
        mag_errors.append(abs(q-(iv[abs(j-l)]-iv[j+l])))
    return {'beta':beta,'representation_dimension':R,'quad_order':quad_order,
            'perron':lam,'second_ratio':float(vals[-2]/lam),'radial_norm_before_normalization':norm,
            'gaussian_opt_width':width,'scaled_width_shift':beta*(om-width),
            'gaussian_infidelity':F_loss,'scaled_gaussian_infidelity':beta*beta*F_loss,
            'gaussian_rayleigh_ratio':Rratio,'scaled_gaussian_rayleigh_loss':beta*beta*(1-Rratio),
            'variance':m2,'scaled_variance_shift':beta*(m2-1/math.sqrt(2)),
            'kappa':kappa,'scaled_kappa':beta*kappa,
            'scaled_fifth_Hermite_coefficient':exact_h5,
            'first_order_vector_error':first_order_error,'beta2_vector_error':beta*beta*first_order_error,
            'floating_high_high_tail_bound':float((special.ive(R+1,beta)/iv[1])**4),
            'floating_complete_compression_tail_bound':float(2*(special.ive(R+1,beta)/iv[1])**2+(special.ive(R+1,beta)/iv[1])**4),
            'independent_haar_entries':len(mag_errors),'independent_haar_max_abs_error':max(mag_errors)}


def kernel_expansion(beta,order=96):
    """Actual complete sine kernel on a bounded window; floating HS diagnostic."""
    z,w=leggauss(order);xmax=min(10.,math.pi*math.sqrt(beta))
    x=(z+1)*xmax/2;w=w*xmax/2
    k=np.arange(1,math.ceil(8*math.sqrt(beta))+1)
    c=special.ive(k,beta)/special.ive(1,beta)
    S=math.sqrt(2/math.pi)*np.sin(x[:,None]*k[None,:]/math.sqrt(beta))
    m=np.exp(-beta*(1-np.cos(x/math.sqrt(beta)))/2)
    actual=(S*c[None,:]**4)@S.T/math.sqrt(beta)*m[:,None]*m[None,:]
    xx=x[:,None];yy=x[None,:];d=xx-yy;plus=xx+yy
    def heat(t):return np.exp(-t*t/8)/math.sqrt(8*math.pi)
    def kinetic1(t):return (57/32+3*t*t/64+t**4/1536)*heat(t)
    m0=np.exp(-x*x/4)
    cold=(heat(d)-heat(plus))*m0[:,None]*m0[None,:]
    first=(kinetic1(d)-kinetic1(plus)+(xx**4+yy**4)*(heat(d)-heat(plus))/48)*m0[:,None]*m0[None,:]
    rem=actual-cold-first/beta
    ww=w[:,None]*w[None,:]
    return {'beta':beta,'order':order,'window':xmax,
        'beta2_hs_remainder':beta*beta*math.sqrt(float(np.sum(ww*rem*rem))),
        'beta2_x4_weighted_hs_remainder':beta*beta*math.sqrt(float(np.sum(ww*xx**8*rem*rem)))}


def actual_u1_cell(beta,quad_order=512):
    """The original compact U(1) four-link one-face transfer, even Perron sector."""
    R=math.ceil(8*math.sqrt(beta));n=np.arange(R+1)
    iv=special.ive(np.arange(2*R+1),beta)
    c=iv[n]/iv[0];d=c*c
    magnetic=iv[np.abs(n[:,None]-n[None,:])]+iv[n[:,None]+n[None,:]]
    magnetic[0,:]/=math.sqrt(2);magnetic[:,0]/=math.sqrt(2)
    G=(d[:,None]*magnetic)*d[None,:]
    vals,vecs=linalg.eigh(G,subset_by_index=[R-1,R],driver='evr')
    lam=float(vals[-1]);v=vecs[:,-1]
    z,w=leggauss(quad_order);xmax=min(14.,math.pi*math.sqrt(beta))
    x=(z+1)*xmax/2;w=w*xmax/2;theta=x/math.sqrt(beta)
    basis=np.cos(n[:,None]*theta[None,:])/math.sqrt(math.pi);basis[0,:]/=math.sqrt(2)
    m=np.exp(-beta*(1-np.cos(theta))/2)
    u=beta**(-.25)*m*((d*v)@basis)/math.sqrt(lam)
    if np.dot(w,u)<0:u=-u
    norm=2*float(np.dot(w,u*u));u/=math.sqrt(norm)
    def gauss(width):
        f=np.exp(-width*x*x/2)
        return f/math.sqrt(2*float(np.dot(w,f*f)))
    def deficit(width):
        f=gauss(width);overlap=2*float(np.dot(w,u*f))
        return 2*float(np.dot(w,(u-overlap*f)**2))
    fit=optimize.minimize_scalar(deficit,bounds=(.4,1.),method='bounded',options={'xatol':2e-13})
    f=gauss(fit.x);loss=deficit(fit.x)
    variance=2*float(np.dot(w,x*x*u*u));fourth=2*float(np.dot(w,x**4*u*u))
    kappa=fourth-3*variance*variance
    om=1/math.sqrt(2);b2=math.sqrt(2)/32+11/128;b4=23*math.sqrt(2)/1536
    p2=x*x-1/(2*om);p4=x**4-3*x*x/om+3/(4*om*om)
    ap=gauss(om)*(1+(b2*p2+b4*p4)/beta);ap/=math.sqrt(2*float(np.dot(w,ap*ap)))
    err=math.sqrt(2*float(np.dot(w,(u-ap)**2)))
    zz,ww=leggauss(512);th=(zz+1)*math.pi/2;ww=ww*math.pi/2
    errors=[]
    for j,k in [(0,0),(0,1),(1,1),(1,2),(2,3),(3,5)]:
        bj=np.cos(j*th)/math.sqrt(math.pi*(2 if j==0 else 1))
        bk=np.cos(k*th)/math.sqrt(math.pi*(2 if k==0 else 1))
        quad=2*float(np.dot(ww,bj*bk*np.exp(-beta*(1-np.cos(th)))))
        errors.append(abs(quad-magnetic[j,k]))
    return {'beta':beta,'representation_dimension':R+1,'perron':lam,
        'even_second_ratio':float(vals[-2]/lam),'radial_norm_before_normalization':norm,
        'gaussian_opt_width':float(fit.x),'scaled_gaussian_infidelity':beta*beta*loss,
        'kappa':kappa,'scaled_kappa':beta*kappa,'beta2_vector_error':beta*beta*err,
        'independent_haar_entries':len(errors),'independent_haar_max_abs_error':max(errors)}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',default='gc_checks.json');args=parser.parse_args()
    exact=exact_checks()
    cells=[actual_cell(b) for b in [16,32,64,128,256,512,1024]]
    refinements=[actual_cell(b,768) for b in [64,256,1024]]
    kernels=[kernel_expansion(b) for b in [16,32,64,128,256,512]]
    u1_cells=[actual_u1_cell(b) for b in [16,64,256,1024]]
    for row in cells+refinements:
        assert abs(row['radial_norm_before_normalization']-1)<2e-11
        assert row['independent_haar_max_abs_error']<2e-11
    last=cells[-1]
    assert abs(last['scaled_kappa']/exact['kappa1_float']-1)<.02
    assert abs(last['scaled_gaussian_infidelity']/exact['fidelity_coefficient_float']-1)<.02
    assert abs(last['scaled_gaussian_rayleigh_loss']/exact['rayleigh_coefficient_float']-1)<.02
    for ref in refinements:
        base=next(x for x in cells if x['beta']==ref['beta'])
        assert abs(ref['scaled_kappa']-base['scaled_kappa'])<2e-7
        assert abs(ref['scaled_gaussian_infidelity']-base['scaled_gaussian_infidelity'])<2e-7
    for row in u1_cells:
        assert abs(row['radial_norm_before_normalization']-1)<2e-11
        assert row['independent_haar_max_abs_error']<2e-11
    assert abs(u1_cells[-1]['scaled_kappa']/exact['kappa1_float']-1)<.02
    assert abs(u1_cells[-1]['scaled_gaussian_infidelity']/(529/196608)-1)<.02
    records=[]
    for row in cells:
        for power in [1,2,3]:
            M=round(row['beta']**power)
            records.append({'beta':row['beta'],'cells':M,'scaling_power':power,
                'actual_product_log_fidelity':M*math.log1p(-row['gaussian_infidelity']),
                'actual_product_log_rayleigh':M*math.log(row['gaussian_rayleigh_ratio'])})
    result={'status':'PASS','public_work_label':'ETD43-GC','evidence':'exact algebra and floating continuous-Haar spectral diagnostics; no interval acceptance',
            'exact':exact,'cells':cells,'refinements':refinements,'kernel_expansions':kernels,'u1_cells':u1_cells,'growing_actual_cactus':records,
            'full4d_uniform_cold_comparison':'OPEN','libraries':{'numpy':np.__version__,'sympy':s.__version__,'scipy':scipy.__version__}}
    Path(args.output).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'status':'PASS','exact_identities':exact['exact_identities'],'actual_cells':len(cells),'refinements':len(refinements),'growth_cases':len(records),'last_scaled_cumulant':last['scaled_kappa'],'last_scaled_fidelity_loss':last['scaled_gaussian_infidelity']},indent=2))

if __name__=='__main__':main()
