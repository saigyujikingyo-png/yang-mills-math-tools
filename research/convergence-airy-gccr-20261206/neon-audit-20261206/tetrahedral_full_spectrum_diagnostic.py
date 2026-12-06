"""Diagnostic full four-face tetrahedron versus its entrywise absolute shadow.

All boundary/spoke labels are mixed. Finite magnetic-exponential truncation;
no infinite-spin error bound and no physical mass-gap certificate are claimed.
"""
from functools import lru_cache
from itertools import product
from pathlib import Path
import importlib.util,json,time
import numpy as np
import sympy as s
from scipy.linalg import eigh
from scipy.special import ive

spec=importlib.util.spec_from_file_location('direct_tetra_fusion',Path(__file__).resolve().with_name('tetrahedral_fusion_audit.py'))
base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)
E=((0,1),(1,2),(0,2),(0,3),(1,3),(2,3))
I=((0,2,3),(0,1,4),(1,2,5),(3,4,5))
FACES=((0,1,2),(0,3,4),(2,3,5),(1,4,5))


@lru_cache(None)
def overlap(old,loop,new):
    target=dict(base.invariant(new));result=0
    for ms,vs in base.invariant(old):
        for ns,ws in base.invariant(loop):
            ts=tuple(m+n for m,n in zip(ms,ns))
            if ts not in target:continue
            value=vs*ws*target[ts]
            for a,b,c,m,n in zip(old,loop,new,ms,ns):value*=base.cg(a,b,c,m,n)
            result+=value
    return s.simplify(result)


def loop_sign(face):
    loop=tuple(int(e in face) for e in range(6));value=0
    for ms in product(*[range(-q,q+1,2) for q in loop]):
        term=s.prod((-1)**((q+m)//2) for q,m in zip(loop,ms))
        for v,incident in enumerate(I):
            inds=tuple(ms[e] if E[e][0]==v else -ms[e] for e in incident)
            term*=dict(base.invariant(tuple(loop[e] for e in incident))).get(inds,0)
        value+=term
    value=s.simplify(value*s.sqrt(s.prod(q+1 for q in loop)))
    base.require(value in (s.Integer(2),s.Integer(-2)),'loop normalization at identity')
    return value/2


def entry(old,new,face,phase):
    loop=tuple(int(e in face) for e in range(6))
    factor=phase*s.sqrt(s.prod(s.Rational((old[e]+1)*2,new[e]+1) for e in face))/2
    for incident in I:
        a=tuple(old[e] for e in incident);l=tuple(loop[e] for e in incident);b=tuple(new[e] for e in incident)
        if any(l):factor*=overlap(a,l,b)
    return s.simplify(factor)


def build(N):
    lab=[v for v in product(range(N+1),repeat=6) if all(base.admissible(tuple(v[e] for e in inc)) for inc in I)]
    idx={v:i for i,v in enumerate(lab)};W=np.zeros((len(lab),len(lab)));entries=0
    phases=[loop_sign(f) for f in FACES]
    for i,a in enumerate(lab):
        for face,phase in zip(FACES,phases):
            for steps in product((-1,1),repeat=3):
                b=list(a)
                for e,d in zip(face,steps):b[e]+=d
                b=tuple(b)
                if b not in idx or idx[b]<=i:continue
                j=idx[b];v=entry(a,b,face,phase)
                base.require(s.simplify(v-entry(b,a,face,phase))==0,'full face Hermiticity')
                if v:W[i,j]=W[j,i]=float(v);entries+=1
    return lab,W,{'doubled_spin_cutoff':N,'spin_cutoff':N/2,'dimension':len(lab),'undirected_nonzero_entries':entries,'loop_basis_identity_phases':[str(v) for v in phases],'exact_hermitian_checks':True}


def run(N):
    lab,W,meta=build(N);B=np.abs(W)
    w,u=eigh(W);b,v=eigh(B)
    out=meta|{'magnetic_max_true':float(w[-1]),'magnetic_max_abs':float(b[-1]),'cases':[]}
    a=np.array(lab)
    for beta in (1.,4.,8.,16.):
        k=np.prod(ive(a+1,beta)/ive(1,beta),axis=1);root=np.sqrt(k)
        # Scale each exponential by its own top magnetic value for stability.
        T=(root[:,None]*u)@np.diag(np.exp(beta*(w-w[-1])))@(u.T*root[None,:])
        S=(root[:,None]*v)@np.diag(np.exp(beta*(b-b[-1])))@(v.T*root[None,:])
        et=eigh(T,eigvals_only=True);es=eigh(S,eigvals_only=True)
        rho_t=et[-2]/et[-1];rho_s=es[-2]/es[-1]
        absolute_ratio=np.exp(beta*(w[-1]-b[-1]))*et[-1]/es[-1]
        out['cases'].append({'beta':beta,'rho_true':float(rho_t),'rho_abs':float(rho_s),'gap_true':float(1-rho_t),'gap_abs':float(1-rho_s),'absolute_top_eigenvalue_ratio':float(absolute_ratio)})
    return out


def main():
    started=time.perf_counter()
    out={'scope':'finite entire K4 spin-network basis; all four triangular Wilson faces; all six spins cut off; exp of compressed magnetic generator, not compression of full exponential',
         'strict_certificate':False,'cases':[run(2),run(4)],'elapsed_seconds':time.perf_counter()-started}
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
