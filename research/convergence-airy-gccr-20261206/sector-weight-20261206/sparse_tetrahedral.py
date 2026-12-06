"""Sparse full K4 recoupling diagnostic with independent low-cutoff checks.

Finite W compression only. exp(P W P) is not P exp(W) P. Reported spectra
are floating diagnostics, not infinite-spin or interval certificates.
Spin labels are doubled integers; W=sum_faces Tr(U_face)/2.
"""
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse, importlib.util, json, math, time
import numpy as np
import sympy as s
from sympy.physics.wigner import wigner_6j
from scipy.sparse import coo_matrix, identity, save_npz, load_npz
from scipy.sparse.linalg import LinearOperator, eigsh, expm_multiply
from scipy.special import ive

INCIDENT=((0,2,3),(0,1,4),(1,2,5),(3,4,5))
FACES=((0,1,2),(0,3,4),(2,3,5),(1,4,5))
# From contraction of the normalized 3j loop network at identity in the
# fixed edge/vertex ordering; checked against direct source when requested.
PHASES=(1,-1,1,1)

def admissible(t):
    a,b,c=t
    return min(t)>=0 and (a+b+c)%2==0 and abs(a-b)<=c<=a+b

def labels(N):
    channel={(a,b):tuple(range(abs(a-b),min(N,a+b)+1,2))
             for a in range(N+1) for b in range(N+1)}
    out=[]
    for a,b,c in product(range(N+1),repeat=3):
        for x in channel[a,c]:
            for y in channel[a,b]:
                zz=set(channel[x,y])
                out.extend((a,b,c,x,y,z) for z in channel[b,c] if z in zz)
    return out

@lru_cache(None)
def canonical_overlap(a,b,c,A,B):
    """Exact normalized 3j/CG overlap for loop labels (1,1,0)."""
    if not admissible((a,b,c)) or not admissible((A,B,c)):
        return s.S.Zero
    if abs(a-A)!=1 or abs(b-B)!=1:return s.S.Zero
    phase=(-1)**((A+b+c+1)//2)
    return phase*s.sqrt(s.Rational((A+1)*(B+1),2))*wigner_6j(
        s.Rational(a,2),s.Rational(b,2),s.Rational(c,2),
        s.Rational(B,2),s.Rational(A,2),s.Rational(1,2))

@lru_cache(None)
def vertex_overlap(old,loop,new):
    active=[i for i,l in enumerate(loop) if l]
    if not active:return 1.0
    spectator=next(i for i,l in enumerate(loop) if not l)
    perm=active+[spectator]
    inversions=sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
    phase=1
    if inversions%2:phase=(-1)**((sum(old)+sum(new)+sum(loop))//2)
    a,b,c=(old[i] for i in perm);A,B,C=(new[i] for i in perm)
    assert c==C
    return phase*float(canonical_overlap(a,b,c,A,B))

def entry(old,new,face,phase):
    loop=tuple(int(e in face) for e in range(6))
    value=phase*math.sqrt(math.prod(2*(old[e]+1)/(new[e]+1) for e in face))/2
    for inc in INCIDENT:
        l=tuple(loop[e] for e in inc)
        if any(l):
            value*=vertex_overlap(tuple(old[e] for e in inc),l,
                                  tuple(new[e] for e in inc))
    return value

def build(N,cache_dir=None):
    start=time.perf_counter();lab=labels(N);ix={v:i for i,v in enumerate(lab)}
    cache=Path(cache_dir)/f'k4_N{N}.npz' if cache_dir else None
    if cache and cache.exists():
        W=load_npz(cache)
        return lab,W,{'build_seconds':time.perf_counter()-start,'cache_used':True}
    rows=[];cols=[];vals=[];reverse_error=0.;checks=0
    for i,a in enumerate(lab):
        for face,phase in zip(FACES,PHASES):
            for shifts in product((-1,1),repeat=3):
                b=list(a)
                for e,d in zip(face,shifts):b[e]+=d
                b=tuple(b);j=ix.get(b,-1)
                if j<=i:continue
                v=entry(a,b,face,phase)
                if not v:continue
                if checks<200 or (i*31+j)%997==0:
                    reverse_error=max(reverse_error,abs(v-entry(b,a,face,phase)))
                    checks+=1
                rows.extend((i,j));cols.extend((j,i));vals.extend((v,v))
    W=coo_matrix((vals,(rows,cols)),shape=(len(lab),len(lab))).tocsr()
    if cache:
        cache.parent.mkdir(parents=True,exist_ok=True);save_npz(cache,W)
    assert reverse_error<2e-15,reverse_error
    return lab,W,{'build_seconds':time.perf_counter()-start,'cache_used':False,
                  'reverse_entry_checks':checks,'max_reverse_entry_error':reverse_error,
                  'canonical_overlap_cache_size':canonical_overlap.cache_info().currsize}

def audit(source_dir):
    source=Path(source_dir)/'tetrahedral_full_spectrum_diagnostic.py'
    spec=importlib.util.spec_from_file_location('direct_full_k4',source)
    direct=importlib.util.module_from_spec(spec);spec.loader.exec_module(direct)
    exact=0
    for a,b,c in product(range(4),repeat=3):
        if not admissible((a,b,c)):continue
        for da,db in product((-1,1),repeat=2):
            A,B=a+da,b+db
            if not admissible((A,B,c)):continue
            v=canonical_overlap(a,b,c,A,B)
            w=direct.overlap((a,b,c),(1,1,0),(A,B,c))
            assert s.simplify(v-w)==0,(a,b,c,A,B,v,w)
            exact+=1
    lab,W,_=build(2);old,mat,meta=direct.build(2)
    assert lab==old
    err=float(np.max(np.abs(W.toarray()-mat)))
    assert err<2e-15
    assert tuple(int(direct.loop_sign(f)) for f in FACES)==PHASES
    return {'exact_canonical_vertex_identities':exact,'full_dense_cutoff_N':2,
            'dimension':len(lab),'maximum_matrix_difference':err,
            'phase_checks':list(PHASES)}

def leading(W,root,beta,seed=1234):
    n=W.shape[0];rng=np.random.default_rng(seed)
    vm=np.ones(n)/math.sqrt(n)
    wm,um=eigsh(W,k=1,which='LA',tol=1e-12,v0=vm)
    shift=float(wm[0]);mag_res=float(np.linalg.norm(W@um[:,0]-shift*um[:,0]))
    A=beta*(W-shift*identity(n,format='csr'))
    calls=[0]
    def mv(x):
        calls[0]+=1
        return root*expm_multiply(A,root*x,traceA=-beta*shift*n)
    def mm(x):
        calls[0]+=x.shape[1]
        return root[:,None]*expm_multiply(A,root[:,None]*x,traceA=-beta*shift*n)
    op=LinearOperator((n,n),matvec=mv,matmat=mm,rmatvec=mv,dtype=np.float64)
    start=time.perf_counter()
    ev,u=eigsh(op,k=3,which='LA',tol=3e-12,ncv=32,maxiter=2000,v0=rng.normal(size=n))
    order=np.argsort(ev)[::-1];ev=ev[order];u=u[:,order]
    res=[float(np.linalg.norm(mv(u[:,i])-ev[i]*u[:,i])) for i in range(3)]
    return {'magnetic_top':shift,'magnetic_eigen_residual':mag_res,
            'transfer_top_scaled':[float(v) for v in ev],
            'rho':float(ev[1]/ev[0]),'rho_third':float(ev[2]/ev[0]),
            'log_top_unscaled':float(beta*shift+math.log(ev[0])),
            'residual_norms':res,
            'residuals_over_lambda0':[r/float(ev[0]) for r in res],
            'residuals_over_own_lambda':[r/float(e) for r,e in zip(res,ev)],
            'matvec_equivalents':calls[0],
            'spectral_seconds':time.perf_counter()-start}

def run(N,betas,cache_dir=None):
    lab,W,meta=build(N,cache_dir);B=abs(W);a=np.array(lab)
    out={'doubled_spin_cutoff':N,'spin_cutoff':N/2,'dimension':len(lab),
         'nonzero_entries':int(W.nnz),'csr_bytes':W.data.nbytes+W.indices.nbytes+W.indptr.nbytes,
         'max_abs_row_sum':float(np.max(np.asarray(B.sum(axis=1)))),
         'build':meta,'cases':[]}
    for beta in betas:
        root=np.sqrt(np.prod(ive(a+1,beta)/ive(1,beta),axis=1))
        true=leading(W,root,beta);shadow=leading(B,root,beta)
        out['cases'].append({'beta':beta,'true':true,'absolute_shadow':shadow,
            'absolute_top_ratio':math.exp(true['log_top_unscaled']-shadow['log_top_unscaled'])})
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs='+',default=[5,6])
    p.add_argument('--beta',type=float,nargs='+',default=[4,8])
    p.add_argument('--audit-source-dir');p.add_argument('--cache-dir');p.add_argument('--output')
    args=p.parse_args();start=time.perf_counter()
    output={'scope':'All four K4 faces and all six labels, finite generator compression; floating expm_multiply/eigsh, no infinite-spin certificate',
            'normalization':'W=sum Tr(U_face)/2; T=Khalf exp(beta W) Khalf',
            'audit':audit(args.audit_source_dir) if args.audit_source_dir else None,
            'cases':[]}
    for N in args.N:
        result=run(N,args.beta,args.cache_dir);output['cases'].append(result)
        output['elapsed_seconds']=time.perf_counter()-start
        if args.output:Path(args.output).write_text(json.dumps(output,indent=2)+'\n')
        print(json.dumps({'N':N,'dimension':result['dimension'],'build':result['build'],
               'cases':[{'beta':c['beta'],'rho_true':c['true']['rho'],
                         'rho_abs':c['absolute_shadow']['rho'],
                         'max_residual_over_lambda0':max(c['true']['residuals_over_lambda0']+c['absolute_shadow']['residuals_over_lambda0'])} for c in result['cases']],
               'elapsed_seconds':output['elapsed_seconds']}),flush=True)
    if not args.output:print(json.dumps(output,indent=2))

if __name__=='__main__':main()
