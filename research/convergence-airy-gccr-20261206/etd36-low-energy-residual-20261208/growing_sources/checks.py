#!/usr/bin/env python3
"""GS1–GS5 diagnostics. Actual continuous conditional quadratures, not Gibbs sampling.

Only the Fraction/SymPy identities are exact. Floating quadrature convergence
is ordinary numerical evidence, not an interval proof or a full L2 truncation.
Third-party PDF caches are neither read nor included in generated manifests.
"""
from __future__ import annotations
import hashlib
import json
import math
import platform
from fractions import Fraction as R
from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import scipy
from scipy.special import roots_genlaguerre, roots_laguerre, roots_jacobi, gammaln, logsumexp
from numpy.polynomial.legendre import leggauss
import sympy as sp

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261209)


def qm(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return np.concatenate(((a[..., :1]*b[..., :1]-np.sum(a[..., 1:]*b[..., 1:], axis=-1, keepdims=True)),
                           a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]+np.cross(a[..., 1:], b[..., 1:])), axis=-1)


def qi(a):
    return np.asarray(a)*np.array([1., -1., -1., -1.])


def unit(size):
    a=RNG.normal(size=(*size, 4))
    return a/np.linalg.norm(a, axis=-1, keepdims=True)


def geometry_check():
    shape=(4,4,4,4)
    base=np.zeros((*shape,4,4));base[...,0]=1
    # Every wrapping direction-0 link carries the same noncentral flat toron.
    base[3,:,:,:,0,:]=[0,1,0,0]
    a=(1,0,0,0);b=(1,1,0,0)
    sites=list(np.ndindex(shape))
    faces=[]
    def nxt(x,d):
        y=list(x);y[d]=(y[d]+1)%shape[d];return tuple(y)
    for x in sites:
        for m in range(4):
            for n in range(m+1,4):
                faces.append(((x,m),(nxt(x,m),n),(nxt(x,n),m),(x,n)))
    idx=lambda e:(*e[0],e[1])
    def action(U):
        vals=[]
        for e1,e2,e3,e4 in faces:
            vals.append(qm(qm(qm(U[idx(e1)],U[idx(e2)]),qi(U[idx(e3)])),qi(U[idx(e4)]))[0])
        return np.array(vals)
    flat=action(base)
    assert np.max(abs(flat-1))==0
    private={(a,0),(b,0)}
    affected=sum(any(e in private for e in f) for f in faces)
    shared=sum(sum(e in private for e in f)==2 for f in faces)
    assert affected==11 and shared==1
    err=0.;werr=0.;gerr=0.
    def loop(U,at):
        z=np.array([1.,0,0,0]);x=at
        for _ in range(4):z=qm(z,U[(*x,0)]);x=nxt(x,0)
        return z[0]
    for j in range(12):
        u,v=unit((2,));U=base.copy();U[(*a,0)]=u;U[(*b,0)]=v
        vals=action(U)
        err=max(err,abs(np.sum(vals-flat)-(u@v+5*u[0]+5*v[0]-11)))
        werr=max(werr,abs(loop(U,a)+u[1]),abs(loop(U,b)+v[1]))
        if j<3:
            gauge=unit(shape);Ug=np.empty_like(U)
            for x in sites:
                for d in range(4):Ug[(*x,d)]=qm(qm(gauge[x],U[(*x,d)]),qi(gauge[nxt(x,d)]))
            gerr=max(gerr,np.max(abs(action(Ug)-vals)),abs(loop(Ug,a)-loop(U,a)),abs(loop(Ug,b)-loop(U,b)))
    assert max(err,werr,gerr)<2e-11
    return dict(faces=len(faces),conditional_faces=affected,shared_faces=shared,
                continuous_quaternion_trials=12,local_gauge_trials=3,
                action_max_abs_error=err,winding_max_abs_error=werr,gauge_max_abs_error=gerr)


def sphere_orientation_scaled(beta, a, b, n=40, thermal=True):
    """Exact S2xS2 angular reduction, divided by exp(5βa+5βb+βab)."""
    h=5*beta*a;g=5*beta*b;k=beta*a*b;r0=g+k
    if thermal:
        tau,w=roots_laguerre(n)
        rho=h/beta+g*k/(beta*r0)
        r=tau[None,None,:]/rho[...,None]
        rad=np.sqrt(np.maximum(0,r0[...,None]**2-2*g[...,None]*k[...,None]*r/beta))
        delta=-2*g[...,None]*k[...,None]*r/(beta*(rad+r0[...,None]))
        exponent=(rho-h/beta)[...,None]*r+delta
        terms=np.exp(exponent)*(-np.expm1(-2*rad))/rad
        terms=np.where(r<=2*beta,terms,0)
        return np.sum(terms*w,axis=-1)/(4*beta*rho)
    t,w=leggauss(n)
    rad=np.sqrt(g[...,None]**2+k[...,None]**2+2*g[...,None]*k[...,None]*t)
    delta=(rad*rad-r0[...,None]**2)/(rad+r0[...,None])
    return np.sum(w*np.exp(h[...,None]*(t-1)+delta)*(-np.expm1(-2*rad))/(2*rad),axis=-1)/2


def monomial_integral(beta, lx, ly=None, n=96, inner=40):
    """Normalized generalized-Laguerre integration of the full 6D Haar law."""
    if ly is None:ly=lx
    t,wt=roots_genlaguerre(n,lx-.5);s,ws=roots_genlaguerre(n,ly-.5)
    T=t[:,None];S=s[None,:]
    valid=(T<3*beta)&(S<3*beta)
    aa=np.sqrt(np.maximum(1-T/(3*beta),1e-30));bb=np.sqrt(np.maximum(1-S/(3*beta),1e-30))
    aa=np.broadcast_to(aa,(n,n));bb=np.broadcast_to(bb,(n,n))
    da=-T/(3*beta)/(1+aa);db=-S/(3*beta)/(1+bb)
    radial=T*da/(1+aa)+S*db/(1+bb)+beta*da*db
    J=sphere_orientation_scaled(beta,aa,bb,inner)
    with np.errstate(divide='ignore'):
        lw=(np.log(wt)-gammaln(lx+.5))[:,None]+(np.log(ws)-gammaln(ly+.5))[None,:]
        base=lw+np.log(aa*bb*J)+radial
    base=np.where(valid,base,-np.inf)
    cross=np.sqrt(T*S)/3
    lp=logsumexp(base+cross);lm=logsumexp(base-cross)
    total=np.logaddexp(lp,lm)
    weights=np.exp(np.logaddexp(base+cross,base-cross)-total)
    return dict(log_plus=float(lp),log_minus=float(lm),log_total=float(total),
                log_xy_scale=float(np.sum(weights*(np.log(T)+np.log(S)))))


def gaussian_odds(L,n=192):
    z,w=leggauss(n);theta=(z+1)*math.pi/4;cs=np.cos(theta)*np.sin(theta)
    base=np.log(w*math.pi/4)+2*L*np.log(cs)
    plus=logsumexp(base-(2*L+1)*np.log(3-cs))
    minus=logsumexp(base-(2*L+1)*np.log(3+cs))
    return float(minus-plus)


def monomial_checks():
    rows=[]
    for beta,L in [(10000,2),(10000,4),(100000,8),(100000,16),(1000000,32),(1000000,64)]:
        # Low degree leaves a square-root endpoint term in the sign quadrant.
        # The retained first failure showed 72/112 did not reach 2e-7 for L=2.
        nlow,ncur=(180,320) if L==2 else (72,112)
        low=monomial_integral(beta,L,n=nlow,inner=28)
        cur=monomial_integral(beta,L,n=ncur,inner=44)
        zero=monomial_integral(beta,0,n=112,inner=44)
        inv=monomial_integral(beta,L-1,L,n=112,inner=44)
        lo=cur['log_minus']-cur['log_plus'];lod=low['log_minus']-low['log_plus']
        energy=L*L*(6/(L-.5)*math.exp(inv['log_total']-cur['log_total'])-2/beta)
        entropy=L*cur['log_xy_scale']-2*gammaln(L+.5)+2*gammaln(.5)-cur['log_total']+zero['log_total']
        pred=(2*L+.5)*math.log(5/7)
        gauss=gaussian_odds(L)
        assert abs(lo-lod)<2e-7
        assert lo<0 and abs(lo-gauss)<.1
        # Asymptotic 5 is not an all-L bound: L=2 has value about7.05875.
        assert 4.9<energy/L<8
        rows.append(dict(beta=beta,L=L,log_opposite_odds=lo,opposite_probability=1/(1+math.exp(-lo)),
                         outer_quadrature_orders=[nlow,ncur],
                         asymptotic_log_odds=pred,exact_Gaussian_log_odds=gauss,
                         quadrature_log_odds_difference=abs(lo-lod),thermal_gradient_cost=energy,
                         thermal_gradient_per_L=energy/L,conditional_KL=entropy,KL_per_L=entropy/L))
    assert abs(rows[-1]['thermal_gradient_per_L']-5)<.05
    return rows


def exact_stereographic_checks():
    z=sp.symbols('z0:3');r2=sum(t*t for t in z);count=0
    for L in range(1,5):
        beta=sp.Integer((16*(L+1))**2);den=1+r2/beta
        nums=[1-r2/beta]+[2*t/sp.sqrt(beta) for t in z]
        # Complex coefficients, radial cancellation, and arbitrary monomial zeros.
        terms=[]
        for _ in range(8):
            deg=int(RNG.integers(L+1));alpha=[0]*4
            for j in RNG.integers(4,size=deg):alpha[j]+=1
            c=sp.Integer(int(RNG.integers(-3,4)))+sp.I*int(RNG.integers(-3,4))
            terms.append((c,alpha))
        Q=sp.expand(sum(c*sp.prod(nums[j]**a[j] for j in range(4))*den**(L-sum(a)) for c,a in terms))
        assert sp.Poly(Q,*z).total_degree()<=2*L
        for _ in range(4):
            at={t:sp.Rational(int(RNG.integers(-5,6)),3) for t in z}
            us=[n.subs(at)/den.subs(at) for n in nums]
            assert sp.simplify(sum(x*x for x in us)-1)==0
            P=sum(c*sp.prod(us[j]**a[j] for j in range(4)) for c,a in terms)
            assert sp.simplify(P*den.subs(at)**L-Q.subs(at))==0
            count+=1
    return dict(exact_complex_clearing_identities=count,degree_bounds_checked=4)


def sphere_rule(h,nr=72,nt=18,np_=36):
    r,wr=roots_genlaguerre(nr,.5);z,wz=leggauss(nt);phi=np.arange(np_)*2*np.pi/np_
    directions=np.stack(np.broadcast_arrays(np.sqrt(1-z*z)[:,None]*np.cos(phi),
                                            np.sqrt(1-z*z)[:,None]*np.sin(phi),z[:,None]+0*phi),axis=-1).reshape(-1,3)
    angular=np.repeat(wz/2,np_)/np_
    t=1-r/h;rad=np.sqrt(np.maximum(0,1-t*t))
    points=np.concatenate((np.broadcast_to(t[:,None,None],(nr,len(directions),1)),rad[:,None,None]*directions),axis=-1)
    w=wr[:,None]*np.sqrt(np.maximum(0,1-r[:,None]/(2*h)))*angular
    w=np.where(r[:,None]<2*h,w,0);w/=np.sum(w)
    return points.reshape(-1,4),w.ravel(),np.repeat(r,len(directions))


def complex_conditional_checks():
    rows=[];moment=0;max_ratio=0
    for L in range(1,5):
        beta=256*(L+1);h=6*beta;v,w,r=sphere_rule(h)
        x=np.sqrt(beta)*v[:,1];y=np.sqrt(beta)*v[:,2]
        for choice in range(3):
            if choice==0:P=(x+1j*y)**L
            elif choice==1:P=(beta*(1-v[:,0]))**L
            else:P=(x-1.3)**L+1j*1e-7*y**L
            ww=w*abs(P)**2;er=float(ww@r/np.sum(ww))
            assert er<=4*L+3+1e-8
            max_ratio=max(max_ratio,er/(4*L+3));moment+=1
        u1=np.array([math.sqrt(1-1/beta),1/math.sqrt(beta),0,0])
        u2=np.array([math.sqrt(1-1/beta),-1/math.sqrt(beta),0,0])
        p1=(x-1.3)**L+1j*1e-7*y**L
        p2=(x+1.3)**L+1j*1e-7*y**L
        # These two arbitrary sections can be interpolated by a polynomial linear in u1.
        log1=beta*(v@(u1-np.array([1.,0,0,0])))
        log2=beta*(v@(u2-np.array([1.,0,0,0])))
        p=w*np.exp(log1)*abs(p1)**2;q=w*np.exp(log2)*abs(p2)**2
        p/=sum(p);q/=sum(q)
        overlap=float(sum(np.minimum(p,q)))
        assert 0<overlap<1
        rows.append(dict(L=L,beta=beta,complex_near_zero_sections_overlap=overlap,
                         analytic_log_overlap_lower_bound=math.log(3/64)-1200*(L+1)-4*L*math.log(48)))
    # No attempt to evaluate exp(-1200 D): it underflows and is not a numerical certificate.
    return dict(actual_continuous_moment_checks=moment,max_moment_to_proved_budget_ratio=max_ratio,overlap_diagnostics=rows)


def exact_harris_coefficients():
    gamma=R(4,81);K=R(7);Rc=R(32);count=0
    assert R(16,3)*(1+R(2,9))==R(176,27)<K
    assert Rc*(1-gamma)-2*K>15
    for kappa in [R(1,j) for j in range(1,101)]+[R(7,10),R(99,100)]:
        for D in [1,2,5,100]:
            eps=kappa/(2*K*D)
            for S in [R(0),R(16*D),R(32*D),R(100*D),R(10000*D)]:
                denominator=2+eps*S
                if S<=Rc*D:
                    inside=2*(1-kappa)+eps*(gamma*S+2*K*D)
                    assert inside<=(1-kappa/2)*denominator
                if S>=Rc*D:
                    outside=2+eps*(gamma*S+2*K*D)
                    assert outside<=(1-kappa/4)*denominator
                count+=1
    return dict(exact_rational_weighted_coupling_cases=count,explicit_inherited_drift_constant='176/27 < 7')


def hermite_values(z,N):
    H=np.empty((len(z),N+1));H[:,0]=1
    if N:H[:,1]=z
    for n in range(1,N):H[:,n+1]=(z*H[:,n]-math.sqrt(n)*H[:,n-1])/math.sqrt(n+1)
    return H


def hermite_completion_checks():
    # Probabilists' normalized Hermites; independent standard z+ and z-.
    from scipy.special import roots_hermitenorm
    z,w=roots_hermitenorm(220);w=w/math.sqrt(2*math.pi)
    H=hermite_values(z,48)
    x=z[:,None]/math.sqrt(10)+z[None,:]/math.sqrt(14)
    y=z[:,None]/math.sqrt(10)-z[None,:]/math.sqrt(14)
    G=np.maximum(x*y,0);W=w[:,None]*w[None,:]
    coefficients=H.T@(W*G)@H
    # Exact target symmetries remove quadrature roundoff odd coefficients.
    coefficients[1::2,:]=0;coefficients[:,1::2]=0
    a=np.arange(49)[:,None];b=np.arange(49)[None,:]
    rows=[]
    for N in [4,8,12,20,32,48]:
        c=coefficients*((a+b)<=N);P=H@c@H.T
        norm=float(np.sum(c*c));grad=float(np.sum((5*a+7*b)*c*c))/norm
        sq=P*P;rho=sq/norm
        entropy=float(np.sum(W*np.where(rho>0,rho*np.log(np.maximum(rho,1e-300)),0)))
        corr=float(np.sum(W*rho*np.sign(x*y)))
        gram_norm=float(np.sum(W*sq))
        assert abs(gram_norm-norm)<1e-11
        assert grad<25 and entropy<11 and corr<=1+1e-10
        rows.append(dict(degree=N,Gaussian_sign_correlation=corr,Gaussian_thermal_gradient=grad,
                         Gaussian_KL=entropy,Hermite_norm_residual=abs(gram_norm-norm)))
    assert rows[-1]['Gaussian_sign_correlation']>rows[0]['Gaussian_sign_correlation']
    return dict(scope='Gaussian polynomial completion diagnostic; actual Wilson diagonal transfer is analytic',rows=rows)


def rational_haar(beta,epsilon,n):
    # Split the two sign quadrants analytically: a global sign indicator
    # otherwise leaves an artificial discontinuity across the axes.
    z,w=roots_jacobi(n,.5,0);x=(z+1)/2;w=w*np.sqrt(1+x)/(2*math.sqrt(2))
    X=x[:,None];Y=x[None,:];aa=np.broadcast_to(np.sqrt(1-X*X),(n,n));bb=aa.T
    J=sphere_orientation_scaled(beta,aa,bb,48,thermal=False)
    base=w[:,None]*w[None,:]*J*np.exp(beta*(5*aa+5*bb+aa*bb-11))
    positive=base*np.exp(beta*X*Y)/(epsilon+(X-Y)**2+(X*X-.25)**2)**2
    negative=base*np.exp(-beta*X*Y)/(epsilon+(X+Y)**2+(X*X-.25)**2)**2
    return float(np.sum(negative)/(np.sum(positive)+np.sum(negative)))


def rational_and_comparison_checks():
    rows=[]
    for eps in [.1,.03,.01,.003]:
        a=rational_haar(2,eps,180);b=rational_haar(2,eps,300)
        assert abs(a-b)<2e-5
        rows.append(dict(beta=2,epsilon=eps,opposite_probability=b,sign_correlation=1-2*b,
                         resolution_difference=abs(a-b),mismatch_over_epsilon=b/eps))
    assert rows[-1]['opposite_probability']<rows[0]['opposite_probability']/5
    worst=0
    def q(P):
        P=P/sum(P.ravel());return np.linalg.svd(P/np.sqrt(P.sum(1)[:,None]*P.sum(0)[None,:]),compute_uv=False)[1]
    for _ in range(160):
        P=RNG.lognormal(0,2,size=(4,5));cap=RNG.lognormal(0,1,size=P.shape)
        q0=q(P);q1=q(P/(cap*cap));ratio=(cap.min()/cap.max())**2
        residual=(1-q1)-ratio*(1-q0)
        assert residual>=-1e-12;worst=min(worst,residual)
    return dict(actual_continuous_rational_rows=rows,finite_nonlocal_comparison_regressions=160,
                worst_negative_comparison_residual=worst)


def main():
    result=dict(status='PASS',scope='Exact identities and ordinary quadrature diagnostics; no interval, external-model, Lean or full Gibbs certificate',
                utc=datetime.now(timezone.utc).isoformat(),seed=20261209,
                versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,sympy=sp.__version__),
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    for name,fun in [('original_toron_geometry',geometry_check),('full_Haar_monomial_locking',monomial_checks),
                     ('exact_stereographic',exact_stereographic_checks),('complex_conditional_rows',complex_conditional_checks),
                     ('exact_Harris',exact_harris_coefficients),('Hermite_completion',hermite_completion_checks),
                     ('rational_cap',rational_and_comparison_checks)]:
        print('RUN',name,flush=True);result[name]=fun();print('PASS',name,flush=True)
    (HERE/'checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
