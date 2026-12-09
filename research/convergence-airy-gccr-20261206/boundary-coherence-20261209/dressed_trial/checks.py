#!/usr/bin/env python3
"""Correlated continuous-SU(2) trials: exact geometry and numerical diagnostics.

The finite spin calculation exponentiates compressed multiplication matrices.
It is NOT an interval certificate or the exact compression of the infinite
exponential. Two cutoffs diagnose that error; analytic full-tail conclusions
belong to the compact-operator proofs in RESULTS.md. No Gibbs sampling occurs.

The squared-6j magnetic construction is adapted from the attributed PST20
physical_time/checks.py at base e1a424c19cc205fcf4473c560eec08178b52f046.
"""
from __future__ import annotations
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import argparse
import functools
import json
import math
import time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.integrate import quad
from scipy.sparse.linalg import LinearOperator, eigsh, expm_multiply
from scipy.special import ive

OUT = Path(__file__).resolve().parent
REPORT = {"status": "RUNNING", "scope": "exact integer/rational checks and floating diagnostics; no interval certificate, no full4D Gibbs or spectrum", "checks": {}}

def record(name, value):
    REPORT["checks"][name] = value
    print(json.dumps({name: value}, ensure_ascii=False), flush=True)

def f(t):
    return .5 * np.sqrt(1 + 4 / np.asarray(t))

def rho(t):
    t = np.asarray(t)
    return 2 / (t + 2 + np.sqrt(t * (t + 4)))

@functools.lru_cache(None)
def coeff(k):
    # s=4 sin^2 u removes the integrable endpoint singularity exactly.
    return quad(lambda u: 4 / math.pi * math.cos(u)**2 /
                (4 + 4 * math.sin(u)**2)**(k+1),
                0, math.pi/2, epsabs=1e-14, epsrel=1e-13)[0]

def approx_precision(a, L):
    return .5 + sum(coeff(k) * np.asarray(a)**k for k in range(L+1))

def geometry():
    # Original rectangular graph: bottom/top edges point right; verticals up.
    checks = 0
    for b in range(1, 65):
        edges = ([((i,0),(i+1,0)) for i in range(b)] +
                 [((i,1),(i+1,1)) for i in range(b)] +
                 [((i,0),(i,1)) for i in range(b+1)])
        C = np.zeros((b, len(edges)), dtype=np.int64)
        for i in range(b):
            C[i,i] = 1
            C[i,b+i] = -1
            C[i,2*b+i] = -1
            C[i,2*b+i+1] = 1
        vertices = [(i,j) for i in range(b+1) for j in (0,1)]
        vi = {v:i for i,v in enumerate(vertices)}
        D = np.zeros((len(edges),len(vertices)), dtype=np.int64)
        for e,(u,v) in enumerate(edges):
            D[e,vi[u]] = -1; D[e,vi[v]] = 1
        target = 4*np.eye(b,dtype=np.int64)
        target += -np.eye(b,k=1,dtype=np.int64)-np.eye(b,k=-1,dtype=np.int64)
        assert np.array_equal(C @ C.T, target)
        assert not np.any(C @ D)
        assert len(edges) == 3*b+1
        # The chosen tree is all bottom edges and all verticals.
        tree = list(range(b)) + list(range(2*b,3*b+1))
        assert len(tree)==len(vertices)-1
        neighbors={v:[] for v in vertices}
        for e in tree:
            u,v=edges[e];neighbors[u].append(v);neighbors[v].append(u)
        seen={vertices[0]};pending=[vertices[0]]
        while pending:
            for v in neighbors[pending.pop()]:
                if v not in seen:seen.add(v);pending.append(v)
        assert len(seen)==len(vertices)
        checks += 5
    record("original_strip_integer_geometry", {"graphs":64,"assertions":checks})

def gaussian_checks():
    C0 = (math.sqrt(3)-1)/2
    rows = []
    for b in [1,2,4,16,64,256,1024,4096,65536]:
        a = 2*np.cos(np.arange(1,b+1)*math.pi/(b+1))
        s = f(4-a); r = rho(4-a)
        adaptive = max(0,math.ceil(math.log(6*b*C0*C0,4)))
        for L in sorted(set([0,1,2,3,adaptive])):
            p = approx_precision(a,L)
            delta = C0*2**(-L-1)
            assert np.max(np.abs(s-p)) <= delta*(1+1e-12)
            assert np.min(p) >= .5
            t = (p-s)/(p+s)
            logF = 1.5*float(np.log1p(-t*t).sum())
            logRA = 1.5*float((np.log1p(-t*t)-np.log1p(-r*r*t*t)).sum())
            logRG = 1.5*float((np.log1p(-r*r*t*t)-np.log1p(-r**4*t*t)).sum())
            infid = -math.expm1(logF)
            bound = 3*b*delta*delta
            assert infid <= bound+1e-13
            q = float(max(r)**2)
            entry = dict(b=b,L=L,adaptive=(L==adaptive),width_error=float(max(abs(s-p))),
                         width_bound=delta,infidelity=infid,infidelity_bound=bound,
                         log_rayleigh_A=logRA,log_rayleigh_G=logRG,true_ratio=q,
                         log_fidelity=logF)
            if L == adaptive:
                assert bound <= .125*(1+1e-12)
                entry["full_deflation_upper"] = q+bound/(1-bound)
                assert entry["full_deflation_upper"] <= (2-math.sqrt(3))**2+1/7+1e-12
            rows.append(entry)
    rates=[]
    for L in range(4):
        def integrand(th):
            a=2*math.cos(th); s=float(f(4-a)); p=float(approx_precision(a,L))
            t=(p-s)/(p+s); r=float(rho(4-a))
            return 1.5/math.pi*(math.log1p(-r**4*t*t)-math.log1p(-r*r*t*t))
        c,err=quad(integrand,0,math.pi,epsabs=2e-15)
        assert c>0
        b=65536
        a=2*np.cos(np.arange(1,b+1)*math.pi/(b+1)); s=f(4-a); p=approx_precision(a,L)
        t=(p-s)/(p+s); r=rho(4-a)
        actual=1.5*float((np.log1p(-r**4*t*t)-np.log1p(-r*r*t*t)).sum())/b
        assert abs(actual-c)<c*1e-3
        rates.append(dict(L=L,asymptotic_positive_rate=c,quadrature_error=err,
                          b=b,finite_rate=actual))
    soft=[]
    for width in [2,4,16,64,256,1024]:
        sigma=8*math.sin(math.pi/(2*(width+1)))**2
        soft.append(dict(square_width=width,gaussian_soft_variance=sigma,
                         SU2_singlet_ratio=float(rho(sigma)**2),
                         U1_ratio=float(rho(sigma))))
    assert soft[-1]['SU2_singlet_ratio']>.99
    record("gaussian_strip_covariance_and_full_deflation",dict(rows=rows,orthogonality_rates=rates,
           widening_massless_Gaussian_control=soft,
           universal_SU2_bound=(2-math.sqrt(3))**2+1/7,
           universal_U1_bound=2-math.sqrt(3)+1/7))

def quaternion_checks():
    rng=np.random.default_rng(27092026)
    s3=.5*math.sqrt(7/3); s5=3/(2*math.sqrt(5))
    sd=(s3+s5)/2; so=(s5-s3)/2
    worst=1e10; maxerr=0.
    for _ in range(1000):
        A=rng.normal(size=4); A/=np.linalg.norm(A)
        B=rng.normal(size=4); B/=np.linalg.norm(B)
        X=rng.normal(size=(3,3)); Q,_=np.linalg.qr(X)
        d=2-A[0]-B[0]
        V=sd*d+so*np.dot(A[1:],B[1:])
        worst=min(worst,V-s5*d)
        maxerr=max(maxerr,abs(V-(sd*d+so*np.dot(Q@A[1:],Q@B[1:]))))
        assert V>=s5*d-1e-14
    assert maxerr<1e-13
    record("compact_SU2_trial_coercivity_and_gauge_invariance",
           dict(samples=1000,min_margin=worst,max_invariance_error=maxerr,sigma3_precision=s3,sigma5_precision=s5))

def triangle(a,b,c):
    return (a+b+c)%2==0 and abs(a-b)<=c<=a+b

@functools.lru_cache(None)
def delta_sq(a,b,c):
    if not triangle(a,b,c):return F(0)
    x,y,z=(a+b-c)//2,(a-b+c)//2,(-a+b+c)//2
    return F(math.factorial(x)*math.factorial(y)*math.factorial(z),
             math.factorial((a+b+c)//2+1))

@functools.lru_cache(None)
def sixj_squared(a,b,c,d,e,f_):
    ds=delta_sq(a,b,c)*delta_sq(a,e,f_)*delta_sq(d,b,f_)*delta_sq(d,e,c)
    if not ds:return F(0)
    alpha=[(a+b+c)//2,(a+e+f_)//2,(d+b+f_)//2,(d+e+c)//2]
    omega=[(a+b+d+e)//2,(a+c+d+f_)//2,(b+c+e+f_)//2]
    total=F(0)
    for z in range(max(alpha),min(omega)+1):
        den=math.prod(math.factorial(z-q) for q in alpha)*math.prod(math.factorial(q-z) for q in omega)
        total+=F((-1)**z*math.factorial(z+1),den)
    return ds*total*total

def magnetic_matrices(R):
    states=[(n,m,l) for n in range(R+1) for m in range(R+1)
            for l in range(abs(n-m),n+m+1,2)]
    index={s:i for i,s in enumerate(states)}
    matrices=[]
    for aidx,cidx,bidx in [(0,2,1),(1,2,0),(0,1,2)]:
        rows=[];cols=[];vals=[]
        for i,state in enumerate(states):
            a,b,c=state[aidx],state[bidx],state[cidx]
            ap=a+1
            for cp in [c-1,c+1]:
                ss=list(state);ss[aidx]=ap;ss[cidx]=cp
                j=index.get(tuple(ss))
                if j is None:continue
                val=.5*math.sqrt((a+1)*(ap+1)*(c+1)*(cp+1))*float(sixj_squared(a,b,c,cp,1,ap))
                rows.extend([i,j]);cols.extend([j,i]);vals.extend([val,val])
        matrices.append(sp.csr_matrix((vals,(rows,cols)),shape=(len(states),len(states))))
    return np.asarray(states,dtype=int),matrices

def matrix_structure():
    states,(CA,CB,CC)=magnetic_matrices(5)
    N=len(states);e0=np.zeros(N);e0[0]=1
    # Independent Haar A,B: E Re(A) Re(B) Re(AB^-1)=1/16.
    triple=float(e0@CA@CB@CC@e0)
    assert abs(triple-1/16)<1e-15
    assert abs(float(e0@CA@CA@e0)-.25)<1e-15
    # Away from cutoff, all three true scalar multipliers commute.
    interior=np.flatnonzero((states[:,0]<=3)&(states[:,1]<=3))
    errors=[]
    for X,Y in [(CA,CB),(CA,CC),(CB,CC)]:
        E=(X@Y-Y@X)[:,interior]
        err=0 if E.nnz==0 else float(max(abs(E.data)))
        errors.append(err)
        assert err<1e-14
    record("continuous_character_multiplication_structure",
           dict(R=5,dimension=N,Haar_triple=triple,interior_commutator_errors=errors))

def exp_apply(Q,x):
    return expm_multiply(Q,np.asarray(x),traceA=float(Q.diagonal().sum()))

def finite_case(beta,R):
    started=time.monotonic()
    states,(CA,CB,CC)=magnetic_matrices(R)
    N=len(states);n,m,l=states.T
    c=ive(np.arange(2*R+1)+1,beta)/ive(1,beta)
    sk=np.sqrt(c[n]**3*c[m]**3*c[l])
    Q=(beta*(CA+CB-2*sp.eye(N,format='csr'))).tocsr()
    def mv(x):
        return sk*exp_apply(Q,sk*np.asarray(x).reshape(-1))
    op=LinearOperator((N,N),matvec=mv,rmatvec=mv,dtype=float)
    ev,vec=eigsh(op,k=2,which='LA',tol=3e-10,maxiter=1500,
                v0=np.exp(-.03*np.sum(states*states,axis=1)))
    order=np.argsort(ev)[::-1];ev=ev[order];omega=vec[:,order[0]]
    e0=np.zeros(N);e0[0]=1
    s3=.5*math.sqrt(7/3);s5=3/(2*math.sqrt(5));sd=(s3+s5)/2;so=(s5-s3)/2
    D=(CC-(CA@CB+CB@CA)*.5).tocsr()
    rows=[]
    for name,alpha,gamma in [("independent_face_dressed",1/math.sqrt(2),0.),
                             ("correlated_face_dressed",sd,so)]:
        P=(alpha*Q-beta*gamma*D).tocsr()
        phi=exp_apply(P,e0);phi/=np.linalg.norm(phi)
        v=sk*exp_apply(.5*Q,phi);v/=np.linalg.norm(v)
        gv=mv(v);mu=float(v@gv)
        def deflated(x):
            x=np.asarray(x).reshape(-1);x=x-v*float(v@x)
            y=mv(x);return y-v*float(v@y)
        dop=LinearOperator((N,N),matvec=deflated,rmatvec=deflated,dtype=float)
        seed=np.sin(np.arange(N)+1.);seed-=v*float(v@seed)
        residual=float(eigsh(dop,k=1,which='LA',tol=3e-9,maxiter=1500,
                              v0=seed,return_eigenvectors=False)[0])
        rows.append(dict(trial=name,rayleigh_fraction=mu/ev[0],
                         fidelity_to_finite_Perron=float((v@omega)**2),
                         full_finite_deflation_ratio=residual/mu))
    neutral=float(e0@mv(e0))/ev[0]
    result=dict(beta=beta,R=R,dimension=N,lambda0=float(ev[0]),true_finite_ratio=float(ev[1]/ev[0]),
                neutral_rayleigh_fraction=neutral,trials=rows)
    print(json.dumps({"finite_SU2_progress":result,"elapsed_seconds":time.monotonic()-started}),flush=True)
    return result

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--skip-spectral',action='store_true')
    ap.add_argument('--full',action='store_true');args=ap.parse_args()
    started=time.monotonic()
    geometry();gaussian_checks();quaternion_checks();matrix_structure()
    if not args.skip_spectral:
        cases=[(4,8),(4,10),(16,14),(16,17)]
        if args.full:cases.extend([(64,25),(64,29)])
        record("finite_continuous_SU2_correlated_trials",[finite_case(*case) for case in cases])
    REPORT["status"]="PASS";elapsed=time.monotonic()-started
    path=OUT/('results_full.json' if args.full else 'results.json')
    path.write_text(json.dumps(REPORT,indent=2,ensure_ascii=False)+'\n')
    print(f"PASS result={path.name} elapsed={elapsed:.3f}s",flush=True)

if __name__=='__main__':main()
