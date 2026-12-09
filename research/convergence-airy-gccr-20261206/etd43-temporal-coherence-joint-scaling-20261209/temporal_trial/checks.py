#!/usr/bin/env python3
"""ETD43 temporal trial checks. Exact finite algebra and labelled diagnostics.

No interval target spectrum, no 4D Gibbs sample, and no joint beta/L limit.
Run from this directory. Produces results.json deterministically.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy.linalg as la
import scipy.special as sp
import sympy as sy


def exact_mixed_bridges():
    """Independent original-q/increment covariance vs the center derivation."""
    rng=np.random.default_rng(430021)
    nchecks=0
    for dim in range(1,6):
        for trial in range(12):
            S=sy.diag(*[sy.Rational(int(rng.integers(1,8)),int(rng.integers(1,6)))
                        for _ in range(dim)])
            a=sy.Matrix([sy.Rational(int(rng.integers(-4,5)),3) for _ in range(dim)])
            b=sy.Matrix([sy.Rational(int(rng.integers(-4,5)),2) for _ in range(dim)])
            u=sy.Rational(int(rng.integers(0,6)),3)
            st=sy.Rational(int(rng.integers(1,6)),2)
            d=(b.T*a)[0]
            va=(a.T*S*a)[0]/2
            vb=(b.T*S.inv()*b)[0]/2
            Q=sy.zeros(dim+1)
            Q[:dim,:dim]=2*S+u*b*b.T
            off=S*a+u*d*b/2
            Q[:dim,dim]=off
            Q[dim,:dim]=off.T
            Q[dim,dim]=(a.T*S*a)[0]+u*d*d/2+1/st
            Qinv=Q.inv()
            x=sy.zeros(dim+1,1);x[0]=1
            y=x.copy();y[dim]=a[0]
            zeta=(u*b[0]**2/(2*S[0,0]))/(1+u*vb)
            eta=(st*S[0,0]*a[0]**2/2)/(1+st*va+st*u*d*d/4)
            av=2*S[0,0]*(x.T*Qinv*x)[0]
            bv=2*S[0,0]*(y.T*Qinv*y)[0]
            cv=2*S[0,0]*(x.T*Qinv*y)[0]
            assert sy.factor(av-(1-zeta+eta))==0
            assert sy.factor(bv-(1-zeta+eta))==0
            assert sy.factor(cv-(1-zeta-eta))==0
            assert sy.factor(st*Q.det()/(2*S).det()
                             -(1+u*vb)*(1+st*va+st*u*d*d/4))==0
            ratio=cv**2+sy.Rational(3,2)*(av-1)*(bv-1)
            assert sy.factor(ratio-((1-zeta-eta)**2
                                   +sy.Rational(3,2)*(eta-zeta)**2))==0
            z=zeta+eta
            assert abs(ratio-1)<=2*z+sy.Rational(5,2)*z*z
            nchecks+=1
    # The scalar excitation norm and first coordinate/momentum shifts.
    chi=lambda n: sy.prod(sy.Rational(3,2)+k for k in range(n))
    assert sy.Rational(2,3)*(chi(2)-3*chi(1)+sy.Rational(9,4))==1
    ex=sy.Rational(2,3)*(chi(3)-3*chi(2)+sy.Rational(9,4)*chi(1))
    assert ex-chi(1)==2
    return {"independent_rational_covariance_cases":nchecks,
            "radial_normalization_and_second_moment":"exact",
            "status":"PASS"}


def modes(L):
    ell=L+1
    j=np.arange(1,L+1,dtype=float)
    mu=4*np.sin(np.pi*j[:,None]/(2*ell))**2+4*np.sin(np.pi*j[None,:]/(2*ell))**2
    S=np.sqrt(mu*(mu+4))/2
    return mu,S


def phivals(L,p):
    if p is None:return np.zeros((L,L))
    i,j=p;ell=L+1;k=np.arange(1,L+1,dtype=float)
    return (2/ell)*np.sin(np.pi*k[:,None]*i/ell)*np.sin(np.pi*k[None,:]*j/ell)


def mixed_values(L,p,plus,minus,u,st):
    mu,S=modes(L)
    pp=phivals(L,p)
    edge=phivals(L,plus)-phivals(L,minus)
    b=np.sqrt(mu)*pp
    a=edge/np.sqrt(mu)
    d=int(p==plus)-int(p==minus)
    assert abs(float(np.sum(a*b))-d)<2e-13
    va=float(np.sum(S*a*a)/2)
    vb=float(np.sum(b*b/S)/2)
    zeta=u*b[0,0]**2/(2*S[0,0])/(1+u*vb)
    eta=st*S[0,0]*a[0,0]**2/2/(1+st*va+st*u*d*d/4)
    f0=((1+u*vb)*(1+st*va+st*u*d*d/4))**(-1.5)
    ratio=(1-zeta-eta)**2+1.5*(eta-zeta)**2
    z=2*math.pi*(math.sqrt(2)*u+st)/(L+1)**3
    bound=2*z+2.5*z*z
    assert abs(ratio-1)<=bound+2e-14
    assert va<=math.sqrt(6)+1e-14 and vb<=1+1e-14
    assert f0>=((1+u)*(1+st*math.sqrt(6)+st*u/4))**(-1.5)-2e-14
    return {"L":L,"p":p,"edge":[plus,minus],"u":u,"s":st,
            "complete_spatial_modes":L*L,"vacuum":f0,
            "excited":f0*ratio,"relative_difference":ratio-1,
            "proved_abs_relative_bound_float":bound}


def geometry_and_modes():
    geometry=[]
    for L in [1,2,3,4,8,16,32,64,128]:
        ell=L+1;mu=8*math.sin(math.pi/(2*ell))**2
        S=math.sqrt(mu*(mu+4))/2
        phi=phivals(L,(1,1)) # mode shape is symmetric in spatial/mode indices
        # phi above at fixed p=(1,1) enumerates the lowest spatial sine vector.
        padded=np.pad(phi,1)
        edges=np.concatenate([(padded[1:-1,1:]-padded[1:-1,:-1]).ravel(),
                              (padded[1:,1:-1]-padded[:-1,1:-1]).ravel()])
        a=edges/math.sqrt(mu)
        assert abs(float(np.sum(phi*phi))-1)<3e-14
        assert abs(float(np.sum(a*a))-1)<3e-14
        assert np.max(np.abs(a))<=math.sqrt(2)/ell+2e-14
        mag=mu*phi*phi/S;elec=2*S*a*a
        assert np.max(mag)<=4*math.pi*math.sqrt(2)/ell**3+2e-14
        assert np.max(elec)<=8*math.pi/ell**3+2e-14
        assert abs(float(np.sum(mag))-mu/S)<3e-14
        assert abs(float(np.sum(elec))-2*S)<3e-14
        N=math.ceil(ell/2);eps=2*math.asinh(math.sqrt(mu)/2)
        geometry.append({"L":L,"original_faces":L*L,"original_edges":2*L*(L+1),
                         "max_magnetic_shift":float(np.max(mag)),
                         "max_quadratic_electric_shift":float(np.max(elec)),
                         "N":N,"actual_cold_physical_ratio":math.exp(-2*N*eps),
                         "wrong_direction_deflation":math.exp(2*N*eps)})
    cases=[];seen=set()
    for L in [1,2,4,8,16,32,64]:
        cen=((L+1)//2,(L+1)//2)
        edges=[((1,1),None)]
        if L>=2:edges.append((cen,(cen[0]+1,cen[1])))
        for p in [(1,1),cen]:
            for plus,minus in edges:
                for u,st in [(0,1),(1,0),(1,1),(4,3)]:
                    key=(L,p,plus,minus,u,st)
                    if key in seen:continue
                    seen.add(key);cases.append(mixed_values(*key))
    return {"geometry":geometry,"mixed_complete_mode_cases":cases,
            "distinct_mixed_cases":len(cases),"status":"PASS"}


def magnetic_matrix(z,nout,nin):
    if z==0:return np.eye(nout,nin)
    a=np.arange(nout)[:,None];b=np.arange(nin)[None,:]
    return sp.ive(np.abs(a-b),z)-sp.ive(a+b+2,z)


def finite_square(beta,scale=1):
    n=int(math.ceil(scale*(9*math.sqrt(beta)+12)))
    m=int(math.ceil(scale*(19*math.sqrt(beta)+24)))
    out=int(math.ceil(scale*(31*math.sqrt(beta)+36)))
    idx=np.arange(out)
    c=sp.ive(idx+1,beta)/sp.ive(1,beta)
    B=magnetic_matrix(beta,n,n)
    G=(c[:n]**2)[:,None]*B*(c[:n]**2)[None,:]
    eig,vec=la.eigh(G,subset_by_index=[n-2,n-1])
    M=magnetic_matrix(beta/2,m,n)
    Avec=M@((c[:n]**2)[:,None]*vec)/np.sqrt(eig)[None,:]
    norms=np.sum(Avec*Avec,axis=0)
    assert np.max(np.abs(norms-1))<2e-10
    rows=[]
    for u,st in [(0,1),(1,0),(1,1),(4,3)]:
        X=magnetic_matrix(u*beta/2,out,m)@Avec
        values=np.sum((c[:,None]**st)*X*X,axis=0)
        cold=mixed_values(1,(1,1),(1,1),None,u,st)
        rows.append({"u":u,"s":st,"vacuum":float(values[1]),
                     "excited":float(values[0]),
                     "cold_vacuum":cold["vacuum"],
                     "cold_excited":cold["excited"]})
    return {"beta":beta,"input_charge_cutoff":n-1,"A_output_cutoff":m-1,
            "observable_output_cutoff":out-1,"physical_ratio":float(eig[0]/eig[1]),
            "transported_vector_norms":norms.tolist(),"mixed_probes":rows}


def cdf_phase():
    mp.mp.dps=45
    r=3-mp.sqrt(8);q=r*r
    shape=mp.mpf(3)/2;gam=mp.gamma(shape)
    def cdf(t):return mp.gammainc(shape,0,t)/gam
    def laguerre(j,t):
        # The finite polynomial recurrence avoids hypergeometric evaluation
        # failures at very remote quadrature nodes; no asymptotic substitute.
        if j==0:return mp.mpf(1)
        old=mp.mpf(1);cur=mp.mpf('1.5')-t
        for k in range(1,j):
            old,cur=cur,((2*k+mp.mpf('1.5')-t)*cur-(k+mp.mpf('.5'))*old)/(k+1)
        return cur
    coeff=[]
    for j in range(7):
        norm=mp.sqrt(mp.gamma(j+shape)/(mp.factorial(j)*gam))
        fn=lambda t:mp.exp(2j*mp.pi*cdf(t))*laguerre(j,t)/norm*mp.sqrt(t)*mp.exp(-t)/gam
        a=mp.quad(fn,[0,1,2,4,8,16,mp.inf])
        coeff.append(a)
    assert abs(coeff[0])<mp.mpf('1e-40')
    series=sum(q**j*abs(coeff[j])**2 for j in range(1,7))
    tail=q**7
    # Independent positive continuous half-line kernel quadrature.
    quads=[]
    for n in [120,180]:
        xs,ws=sp.roots_legendre(n);xs=(xs+1)*3;ws=ws*3
        sg=math.sqrt(8);rr=3-sg
        psi=2*sg**.75/math.pi**.25*xs*np.exp(-sg*xs*xs/2)
        f=sp.gammainc(1.5,sg*xs*xs)
        v=np.sqrt(ws)*psi*np.exp(2j*math.pi*f)
        x=xs[:,None];y=xs[None,:]
        kernel=(np.exp(-1.5*(x*x+y*y)+x*y)-np.exp(-1.5*(x*x+y*y)-x*y))/math.sqrt(2*math.pi)
        mat=np.sqrt(ws)[:,None]*kernel*np.sqrt(ws)[None,:]
        val=float(np.vdot(v,mat@v).real/(rr**1.5))
        assert abs(val-float(series))<=float(tail)+2e-12
        quads.append({"nodes":n,"upper_limit":6,"rayleigh":val})
    return {"scope":"non-counted analytic completion of CBDV-R2 and ETD42-BW3; quadratures are floating, not interval",
            "coefficients":[{"j":j,"real":mp.nstr(mp.re(a),30),"imag":mp.nstr(mp.im(a),30),
                             "modulus_squared":mp.nstr(abs(a)**2,30)} for j,a in enumerate(coeff)],
            "laguerre_partial_sum":mp.nstr(series,30),
            "analytic_tail_bound_float":mp.nstr(tail,30),
            "independent_kernel_quadratures":quads,"status":"PASS"}


def main():
    result={"status":"PASS","baseline":"09b434494a4fb1aa8c26fca410f9e54113dd3ead",
            "scope":"Exact finite Gaussian/rational algebra; all-mode fixed-graph cold diagnostics; truncated continuous SU2 checks are floating, not interval. No four-dimensional Wilson Gibbs or joint-refinement claim.",
            "exact":exact_mixed_bridges(),"connected_modes":geometry_and_modes(),
            "actual_square_diagnostics":[finite_square(b) for b in [8,32,128,512]],
            "cdf_phase":cdf_phase()}
    # A concrete truncation regression, not an all-tail acceptance certificate.
    larger=finite_square(32,scale=1.25)
    smaller=result['actual_square_diagnostics'][1]
    err=max(abs(x[k]-y[k]) for x,y in zip(larger['mixed_probes'],smaller['mixed_probes'])
            for k in ['vacuum','excited'])
    assert err<2e-12
    result['cutoff_regression']={"beta":32,"larger_case":larger,"max_probe_difference":err}
    Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({"status":"PASS","rational_mixed_bridges":result['exact']['independent_rational_covariance_cases'],
                      "connected_geometries":len(result['connected_modes']['geometry']),
                      "distinct_all_mode_mixed_probes":result['connected_modes']['distinct_mixed_cases'],
                      "actual_square_beta_values":[8,32,128,512],"cutoff_probe_error":err,
                      "cdf_phase_rayleigh":result['cdf_phase']['laguerre_partial_sum'],
                      "cdf_phase_tail":result['cdf_phase']['analytic_tail_bound_float']},indent=2))


if __name__=='__main__':main()
