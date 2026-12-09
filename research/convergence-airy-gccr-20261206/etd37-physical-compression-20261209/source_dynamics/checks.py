#!/usr/bin/env python3
"""ETD37 supplementary exact algebra and continuous SU2 diagnostics; no 4D sampler."""
from datetime import datetime, timezone
from itertools import product, combinations
import json, math
from pathlib import Path
import numpy as np
from scipy.special import ive, roots_chebyu, eval_chebyu
import sympy as sp

def casimir():
    ns=np.arange(5001,dtype=float); maximum=0.; count=0; argmax=None
    for beta in np.geomspace(1,100000,75):
        x=ns*(ns+2); phi=x/(4*beta+ns+2)
        r=x/beta*np.exp(-math.log(2)*phi)
        j=int(np.argmax(r)); count+=len(ns)
        if r[j]>maximum: maximum=float(r[j]); argmax=[float(beta),int(ns[j])]
        assert np.all(r<=8+1e-13)
    analytic=12/(math.e*math.log(2))+4/(math.e**2*math.log(2)**2)
    assert analytic<8
    return dict(cases=count,max_ratio=maximum,argmax=argmax,analytic_upper=analytic)

def ims_entropy():
    x,w=roots_chebyu(640); w*=2/math.pi
    rows=[]; maximum=0.
    for beta,n,phase in product([1.,2.,8.,32.,64.],[0,1,2,5,12],[1.,1j]):
        coeff=[np.array([1.]),np.array([0.,2.])]
        for k in range(2,n+1):
            coeff.append(np.polynomial.polynomial.polysub(np.r_[0.,2*coeff[-1]],coeff[-2]))
        c=coeff[n]
        h=1+phase*np.polynomial.polynomial.polyval(x,c)/5
        hp=phase*np.polynomial.polynomial.polyval(x,np.polynomial.polynomial.polyder(c))/5
        M=np.exp(2*beta*(x-1)); Mp=2*beta*M
        lapM=(4*beta**2*(1-x*x)-6*beta*x)*M
        norm=float(w@abs(M*h)**2)
        lhs=float(w@((1-x*x)*abs(Mp*h+M*hp)**2))/norm
        rhs=float(w@(M*M*(1-x*x)*abs(hp)**2-M*lapM*abs(h)**2))/norm
        err=abs(lhs-rhs)/(1+abs(lhs)+abs(rhs)); maximum=max(maximum,err)
        assert err<2e-10
        rho=abs(M*h)**2/norm
        entropy=float(w@(rho*np.log(np.maximum(rho,1e-300))))
        bound=1.5*math.log1p(4*lhs/3)
        assert entropy<=bound+1e-9
        assert np.max(6*beta*x-4*beta**2*(1-x*x))<=6*beta+1e-10
        rows.append(dict(beta=beta,n=n,phase=str(phase),ims_error=err,entropy=entropy,bound=bound))
    return dict(cases=len(rows),max_ims_relative_error=maximum,rows=rows,
                scope="Continuous S3 weighted IMS and entropy, not sampled Wilson stars.")

def factorization():
    H=sp.Matrix([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]])/2
    A=H*sp.diag(1,sp.Rational(2,5),sp.Rational(1,5),sp.Rational(1,10))*H.T
    assert min(A)>0
    rows=[]; count=0
    for j in range(1,13):
        C=sp.diag(*[sp.Rational(((j+2*k)%7)+2,10) for k in range(4)])
        B=C.inv()*A*C.inv()
        bound=max(sum(B[r,k] for k in range(4)) for r in range(4))
        theta=sp.Rational(3,20); Q=H[:,:3]*H[:,:3].T
        S=bound/theta*Q-Q*(C.inv()**2)*Q
        vals=[]
        for size in range(1,5):
            for ix in combinations(range(4),size):
                det=sp.factor(S.extract(ix,ix).det()); count+=1
                assert det>=0
                vals.append(str(det))
        rows.append(dict(case=j,perron_upper=str(bound),minors=vals))
    return dict(cases=len(rows),exact_rational_principal_minors=count,rows=rows,
                scope="Exact positive-matrix check of SD3, not a Wilson replacement.")

def one_square(beta,nq):
    # Actual isolated-square physical basis chi_n; kinetic eigenvalue c_n^4.
    x,w=roots_chebyu(nq); w*=2/math.pi
    chars=np.array([eval_chebyu(n,x) for n in range(nq)]).T
    U=np.sqrt(w)[:,None]*chars
    cn=ive(np.arange(1,nq+1),beta)/ive(1,beta)
    K=(U*(cn**4)[None,:])@U.T; D=1-x
    M=np.exp(-beta*D/2); Mw=np.exp(-beta*D/4)
    A=M[:,None]*K*M[None,:]; Aw=Mw[:,None]*K*Mw[None,:]
    vals,vecs=np.linalg.eigh((A+A.T)/2)
    weak=np.linalg.eigvalsh((Aw+Aw.T)/2)
    lam=float(vals[-1]); lamw=float(weak[-1])
    cas=np.arange(nq)*(np.arange(nq)+2); rows=[]
    for theta in [.95,.5,.1,.01]:
        Q=vecs[:,vals>=theta*lam]
        moment=Q.T@(np.exp(beta*D/2)[:,None]*Q)
        mn=float(np.linalg.eigvalsh(moment)[-1]); mb=lamw/(theta*lam)
        assert mn<=mb*(1+2e-9)
        coeff=U.T@Q
        energy=coeff.T@(cas[:,None]*coeff)
        en=float(np.linalg.eigvalsh(energy)[-1])
        eb=beta*(6+16*math.sqrt(2)/theta**2)
        assert en<=eb*(1+1e-8)
        rows.append(dict(theta=theta,dimension=Q.shape[1],mgf_norm=mn,mgf_bound=mb,energy_norm=en,energy_bound=eb))
    vacuum_mgf=float((vecs[:,-1]**2)@np.exp(beta*D/2))
    assert vacuum_mgf>1
    trace=[]
    va=np.maximum(vals,0)/lam; vb=np.maximum(weak,0)/lamw
    for N in [4,8,16,32,64]:
        nth=lamw/lam*float((np.sum(vb**N)/np.sum(va**N))**(1/N))
        trace.append(dict(N=N,nth_trace_ratio=nth))
    cnext=float(ive(nq+1,beta)/ive(1,beta))
    return dict(beta=beta,nodes=nq,lambda0=lam,weak_lambda0=lamw,
                perron_ratio=lamw/lam,vacuum_mgf=vacuum_mgf,
                orthogonality_error=float(np.linalg.norm(U.T@U-np.eye(nq),2)),
                kinetic_operator_tail_log_upper=4*math.log(cnext) if cnext>0 else None,
                windows=rows,trace=trace)

def wilson_square():
    rows=[]; convergence=[]
    for beta in [1.,2.,4.,8.,16.,32.]:
        lo=one_square(beta,48); hi=one_square(beta,96)
        err=max(abs(lo[k]-hi[k]) for k in ['lambda0','weak_lambda0','perron_ratio','vacuum_mgf'])
        assert err<2e-9,(beta,err)
        convergence.append(dict(beta=beta,maximum_48_vs_96_discrepancy=err))
        rows.append(hi)
    return dict(cases=len(rows),all_window_matrix_checks=24,rows=rows,convergence=convergence,
                scope="Continuous SU2 one-square magnetic Wilson physical transfer with character/Haar quadrature diagnostics. Not a 4D Gibbs sample or certified infinite-dimensional spectrum.")

def partition_matching():
    c=8/(3*math.pi**3); C=math.sqrt(2/math.pi)
    K0=48+1.5*math.log(16/math.pi)-3*math.log(c)
    maximum=0.; rows=[]
    for beta,N,Vs in product([1.,2.,10.,100.,10000.],[4,8,64,1024],[64,512,4096]):
        V=N*Vs; n=3*V+1; m=3*V-3; P=6*V
        full=m*math.log(C)-1.5*m*math.log(beta/2)-n*math.log(c)+1.5*n*math.log(beta)+8*P
        rest=6*math.log(beta)-1.5*math.log(16/math.pi)-math.log(c)
        compact=K0*N*Vs+rest
        err=abs(full-compact)/(1+abs(compact)); maximum=max(maximum,err)
        assert err<5e-15
        rows.append(dict(beta=beta,N=N,Vs=Vs,per_time_bound=full/N,limit=K0*Vs))
    return dict(cases=len(rows),K0=K0,c=c,max_relative_error=maximum,rows=rows,
                scope="Exact count n-m=4 and time-subextensive remainder; original partition inequalities are analytic inherited PROVED-DRAFT inputs.")

def add(v,j,delta,L):
    z=list(v); z[j]=(z[j]+delta)%L[j]; return tuple(z)

def all_faces(L):
    fs=set()
    for v in product(*[range(n) for n in L]):
        for j,k in combinations(range(3),2):
            fs.add(frozenset([v,add(v,j,1,L),add(v,k,1,L),add(add(v,j,1,L),k,1,L)]))
    return fs

def block_faces(L,ell,shift=(0,0,0)):
    out={}
    for b in product(*[range(n//ell) for n in L]):
        vs=set(product(*[[(shift[j]+ell*b[j]+d)%L[j] for d in range(1,ell)] for j in range(3)]))
        fs=set()
        for v in vs:
            for j,k in combinations(range(3),2):
                f=frozenset([v,add(v,j,1,L),add(v,k,1,L),add(add(v,j,1,L),k,1,L)])
                if f<=vs: fs.add(f)
        out[b]=fs
    return out

def block_geometry():
    rows=[]; reflected=0
    for L,ell in [((8,8,8),4),((8,16,16),4),((16,16,16),4),((16,16,16),8)]:
        original=all_faces(L); blocks=block_faces(L,ell); union=set()
        expected=3*(ell-2)**2*(ell-1)
        for fs in blocks.values():
            assert len(fs)==expected and not(union&fs)
            union|=fs
        assert union<=original
        for j in range(3):
            for k in range(L[j]//ell):
                plane=ell*k
                for b,fs in blocks.items():
                    rb=list(b); rb[j]=(2*k-b[j]-1)%(L[j]//ell)
                    def reflect(v):
                        q=list(v); q[j]=(2*plane-v[j])%L[j]; return tuple(q)
                    image={frozenset(reflect(v) for v in f) for f in fs}
                    assert image==blocks[tuple(rb)]
                    reflected+=len(fs)
        covered=set()
        for shift in product([0,ell//2],repeat=3):
            for fs in block_faces(L,ell,shift).values(): covered|=fs
        assert covered==original
        rows.append(dict(periods=L,ell=ell,blocks=len(blocks),faces_per_block=expected,
                         disseminated_faces=len(union),all_spatial_faces=len(original),
                         maximum_multiplicity=1,eight_mesh_full_coverage=True))
    return dict(cases=len(rows),reflected_face_images_checked=reflected,rows=rows,
                scope="Exact original-plaquette incidence and spatial reflection; no block independence.")

def spatial_gram():
    rng=np.random.default_rng(3705); maximum=0.
    for _ in range(1024):
        u=rng.normal(size=4); u/=np.linalg.norm(u)
        v=rng.normal(size=(4,4)); v/=np.linalg.norm(v,axis=1)[:,None]
        D=sum(1-float(v[i]@v[j]) for i,j in combinations(range(4),2))
        faces=float(np.sum(1-v@u))
        square=float(np.linalg.norm(np.sum(v,axis=0)-4*u)**2)/2
        err=abs(4*faces-D-square); maximum=max(maximum,err)
        assert err<2e-14 and D<=4*faces+2e-14
    return dict(cases=1024,max_identity_error=maximum,
                scope="Pointwise spatial four-staple algebra; randomized frozen quaternions, not Wilson samples.")

def main():
    results=dict(round="ETD37-PHYSICAL-COMPRESSION20",track="source_dynamics",
                 baseline="fec2cdf76673dd65e90b7c738928c70026acb23c",
                 generated_utc=datetime.now(timezone.utc).isoformat(),status="PASS",
                 not_claimed=["4D Wilson Gibbs sampling","Lean proof","external-model independent review","continuum or mass gap"])
    for name,fn in [('casimir',casimir),('ims_entropy',ims_entropy),
                    ('factorization',factorization),('wilson_square',wilson_square),
                    ('partition_matching',partition_matching),('block_geometry',block_geometry),
                    ('spatial_gram',spatial_gram)]:
        value=fn(); results[name]=value
        print("PASS",name,value["cases"],"cases",flush=True)
    p=Path(__file__).with_name('checks.json')
    p.write_text(json.dumps(results,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
    print("Wrote",p,flush=True)

if __name__=='__main__': main()
