#!/usr/bin/env python3
"""Floating continuous conditional-law diagnostics; no interval/Gibbs/Lean proof."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import ive, roots_jacobi, logsumexp
HERE=Path(__file__).resolve().parent
rng=np.random.default_rng(340815)
out={"scope":__doc__}
def unit(x): return x/np.linalg.norm(x,axis=-1,keepdims=True)
def lf(h): return h+np.log(2*ive(1,h)/h)
def ar(h): return ive(2,h)/ive(1,h)

def coercivity():
    n=6000
    A=unit(rng.normal(size=(n,4)))*rng.uniform(4,5,(n,1))
    B=unit(rng.normal(size=(n,4)))*rng.uniform(4,5,(n,1))
    vs=unit(B)
    for _ in range(35): us=unit(A+vs); vs=unit(B+us)
    us=unit(A+vs)
    u,v=unit(rng.normal(size=(n,4))),unit(rng.normal(size=(n,4)))
    du,dv=np.sum((u-us)**2,axis=1),np.sum((v-vs)**2,axis=1)
    psi=2*np.sum(u*v,axis=1)+np.sum(A*u+B*v,axis=1)-np.linalg.norm(B+u,axis=1)-np.linalg.norm(A+v,axis=1)
    slack=-psi-(2/3)*(du+dv)
    a,g=np.linalg.norm(A+vs,axis=1),np.linalg.norm(B+us,axis=1)
    loss=(a*du+g*dv)/2-np.sum((u-us)*(v-vs),axis=1)
    assert slack.min()>-1e-10 and np.min(loss-du-dv)>-1e-10
    assert np.max(1/np.sqrt(a*g))<=1/3+1e-12
    return {"cases":n,"minimum_Psi_slack":float(slack.min()),"largest_Gaussian_q":float(np.max(1/np.sqrt(a*g)))}

def axial_q(beta,a,b,N):
    t,w=roots_jacobi(N,.5,.5); w*=2/np.pi
    T,S=t[:,None],t[None,:]
    k=beta*np.sqrt((1-T*T)*(1-S*S))
    base=beta*(T*S+(a*T+b*S)/2)-(lf(beta*np.sqrt(b*b+1+2*b*T))+lf(beta*np.sqrt(a*a+1+2*a*S)))/2
    vals=[]
    for ell in range(4):
        li=.5*np.log(np.pi/(2*k))+np.log(ive(ell+.5,k))+k
        sv=np.linalg.svd(np.exp(base+li)*np.sqrt(w[:,None]*w[None,:]),compute_uv=False)
        if ell==0:
            assert abs(sv[0]-1)<2e-7
            vals.append(sv[1])
        else: vals.append(sv[0])
    assert max(vals)<.5
    return float(max(vals))

def spectrum():
    rows=[]
    for a,b in [(5,5),(5,-5),(4,-4)]:
        for beta in [2,10,40,120]:
            q,q2=axial_q(beta,a,b,128),axial_q(beta,a,b,176)
            assert abs(q-q2)<3e-7
            rows.append({"a":a,"b":b,"beta":beta,"q_modes_0_to_3":q,"refinement_error":abs(q-q2),"limit":float(1/np.sqrt((abs(a)+np.sign(a*b))*(abs(b)+np.sign(a*b))))})
    return {"rows":rows,"scope":"Numerical angular modes 0..3; analytic HS proof covers all modes."}

def message():
    rows=[]
    t,w=roots_jacobi(256,.5,.5); w*=2/np.pi
    for beta in [2,10,40,120]:
        h=beta*np.sqrt(26+10*t)
        logs=np.log(w)+5*beta*t+lf(h); z=logsumexp(logs); p=np.exp(logs-z)
        kq=25*beta**2*np.sum(p*ar(h)/np.sqrt(26+10*t)*(1-t*t)/3)
        n=np.arange(max(100,int(20*np.sqrt(beta)))+1)
        b=(ive(n+1,5*beta)/ive(1,5*beta))**2*ive(n+1,beta)/ive(1,beta)
        ks=np.sum((n+1)**2*n*(n+2)*b)/(3*np.sum((n+1)**2*b))
        zm=logsumexp(np.log(w)-5*beta*t+lf(h))
        assert abs(kq-ks)<1e-8*max(1,kq)
        rows.append({"beta":beta,"stiffness_over_beta":float(kq/beta),"spectral_quad_error":float(abs(kq-ks)),"beta_message_gap":float(beta*(1-ar(5*beta)**2*ar(beta))),"flip_prefactor":float(np.exp(zm-z+2*beta))})
    return {"rows":rows,"limits":[5/7,2.1,(7/3)**1.5]}

def christoffel():
    rows=[]
    for L in range(4):
        for h in [1,10,100,1000]:
            cap=min(2*h,120)
            wt=lambda r:np.sqrt(max(0,r*(1-r/(2*h))))*np.exp(-r)
            z=quad(wt,0,cap,epsabs=1e-12,epsrel=1e-12)[0]
            r=np.linspace(0,2*h,1001); K=np.zeros_like(r); mins=[]
            for ell in range(L+1):
                d=L-ell
                mom=[quad(lambda r:wt(r)*(2*r-r*r/h)**ell*r**j,0,cap,epsabs=1e-11,epsrel=1e-11)[0]/z for j in range(2*d+1)]
                G=np.array([[mom[j+k] for k in range(d+1)] for j in range(d+1)])
                mins.append(float(np.linalg.eigvalsh(G).min()))
                V=np.array([r**j for j in range(d+1)])
                K+=(2*ell+1)*np.maximum(0,2*r-r*r/h)**ell*np.sum(V*np.linalg.solve(G,V),axis=0)
            assert min(mins)>0
            rows.append({"L":L,"h":h,"minimum_Gram_eigenvalue":min(mins),"max_sampled_thermal_quotient":float(np.max(K/(1+r)**(2*L)))})
    return {"rows":rows,"scope":"Sampled scaling only, no universal numerical constant."}

def growing_degree():
    rows=[]
    for beta in [1,5,20]:
        aa=float(ar(10*beta)/(10*beta))
        for L in [20,200,2000,20000]:
            cap=min(2*L,100)
            def quantities(x):
                r=1-x/L; h=5*beta*np.sqrt(max(0,2+2*r))
                a=.25 if h<1e-7 else float(ar(h)/h)
                return h,(1+r)*a/2+(1-r)*(1-a)/6,(1-r)*(1-a)/3
            def wt(x):
                if x<=0 or x>=2*L:return 0.
                h,_,_=quantities(x)
                return np.sqrt(x*(2-x/L))*np.exp(-beta*x/L+2*L*np.log1p(-x/(2*L))+float(lf(h)-lf(10*beta)))
            z=quad(wt,0,cap,epsabs=1e-12)[0]
            def mean(f):return quad(lambda x:wt(x)*f(x),0,cap,epsabs=1e-12)[0]/z
            defect=mean(lambda x:x/L)
            gap=mean(lambda x:quantities(x)[2])/mean(lambda x:quantities(x)[1])
            energy=2*L*L*mean(lambda x:(x/L)/(2-x/L))
            assert 0<gap<1
            if L==20000:
                assert abs(L*defect-1.5)<.02 and abs(energy/L-1.5)<.02
                assert abs(L*gap/((1-aa)/(2*aa))-1)<.02
            rows.append({"beta":beta,"L":L,"test_correlation":1-gap,"L_mean_defect":L*defect,"L_correlation_defect":L*gap,"expected_limit":(1-aa)/(2*aa),"energy_over_L":energy/L})
    return rows

def bump(x,c,w):
    z=(x-c)/w; v=np.zeros_like(x); d=np.zeros_like(x); ok=np.abs(z)<1
    v[ok]=np.exp(1-1/(1-z[ok]**2))
    d[ok]=v[ok]*(-2*z[ok]/(w*(1-z[ok]**2)**2))
    return v,d

def smooth_sources():
    rows=[]
    for beta in [5,20,80]:
        g,w=np.polynomial.legendre.leggauss(320); cap=min(2*beta,10)
        x=(g+1)*cap/2; w*=cap/2
        X,Y=x[:,None],x[None,:]
        k=np.sqrt(np.maximum(0,(2*X-X*X/beta)*(2*Y-Y*Y/beta)))
        base=np.sqrt(X*(2-X/beta)*Y*(2-Y/beta))*np.exp(-6*(X+Y)+X*Y/beta)*(np.sinh(k)/k)*w[:,None]*w[None,:]
        base/=base.sum()
        fp,dp=bump(x,.3,.1); fm,dm=bump(x,.7,.1)
        F=fp[:,None]*fp[None,:]+fm[:,None]*fm[None,:]
        Fx=dp[:,None]*fp[None,:]+dm[:,None]*fm[None,:]; Fy=Fx.T
        lab=np.where((x>.2)&(x<.4),1.,np.where((x>.6)&(x<.8),-1.,0.))
        for eps in [0,.01,.001,.0001]:
            amp=F+eps; z=float(np.sum(base*amp**2)); p=base*amp**2/z
            px=p.sum(axis=1); m=float(px@lab); var=float(px@(lab-m)**2)
            corr=float(np.sum(p*(lab[:,None]-m)*(lab[None,:]-m))/var)
            nz=amp>0
            ent=float(np.sum(p[nz]*np.log(amp[nz]**2/z)))
            energy=float(np.sum(base*((2*X-X*X/beta)*Fx**2+(2*Y-Y*Y/beta)*Fy**2))/z)
            if eps==0:assert abs(corr-1)<1e-12
            rows.append({"beta":beta,"epsilon":eps,"normalizer":z,"test_correlation":corr,"relative_entropy":ent,"energy_over_beta":energy})
        assert rows[-1]["test_correlation"]>.999
    return {"rows":rows,"scope":"Exact conditional integral quadrature; no full lattice Gibbs sampling."}

if __name__=="__main__":
    out["JR1_coercivity"]=coercivity()
    out["JR1_axial_spectra"]=spectrum()
    out["JR2_messages"]=message()
    out["JR3_Christoffel"]=christoffel()
    out["JR4_degree_growth"]=growing_degree()
    out["JR5_smooth_sources"]=smooth_sources()
    out["status"]="PASS"
    (HERE/"checks.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({"status":"PASS","coercivity_cases":6000,"axial_cases":12,"message_cases":4,"Christoffel_cases":16,"degree_growth_cases":12,"smooth_source_cases":12},indent=2))
