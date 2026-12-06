"""Read-only exact move and spectral-sector audit of upstream f4574d4."""
from functools import lru_cache
from pathlib import Path
import hashlib
import json
import math
import time

import numpy as np
import sympy as sp
from sympy.physics.wigner import wigner_6j
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import LinearOperator,eigsh,expm_multiply
from scipy.special import ive

import importlib.util

UPSTREAM_PATH=Path(__file__).resolve().with_name("airy_theta_network.py")
spec=importlib.util.spec_from_file_location("theta_upstream_fusion_audit",UPSTREAM_PATH)
upstream=importlib.util.module_from_spec(spec)
spec.loader.exec_module(upstream)

COMMIT="f4574d4ff197a237cf419e829a4b35969ed0edb8"


@lru_cache(None)
def racah(na,nb,nc,ell):
    a,b,c=sp.Rational(na,2),sp.Rational(nb,2),sp.Rational(nc,2)
    return sp.simplify((-1)**int(a+b+c+ell)
        *sp.sqrt((2*ell+1)*(nc+1))*wigner_6j(a,b,c,b,a,ell))


def doubled(alpha):
    n,m,p=alpha
    return n+p,m+p,n+m


def alpha_from_doubled(na,nb,nc):
    return ((nc+na-nb)//2,(nc+nb-na)//2,(na+nb-nc)//2)


def radial_x(na,na1,ell):
    low=min(na,na1)
    return sp.sqrt(sp.Rational((low-ell+1)*(low+ell+2),(low+1)*(low+2)))/2


def exact_moves(cutoff=6):
    count=0; nonzero=0; zeros=0
    started=time.perf_counter()
    lab=upstream.labels(cutoff)
    for alpha in lab:
        na,nb,nc=doubled(alpha)
        for face in (0,1):
            given=dict(upstream.moves(alpha,face))
            observed=set()
            for step in (-1,1):
                na1=na+step if face==0 else na
                nb1=nb+step if face==1 else nb
                if min(na1,nb1)<0:
                    continue
                for nc1 in range(abs(na1-nb1),na1+nb1+1,2):
                    target=alpha_from_doubled(na1,nb1,nc1)
                    expected=0
                    for ell in range(min(na,nb,na1,nb1)+1):
                        low,high=(na,na1) if face==0 else (nb,nb1)
                        expected+=racah(na,nb,nc,ell)*racah(na1,nb1,nc1,ell)*radial_x(low,high,ell)
                    expected=sp.simplify(expected)
                    probability=given.get(target,0)
                    actual=sp.Rational(probability)*sp.sqrt(sp.Rational(upstream.dim(alpha),upstream.dim(target)))
                    if sp.simplify(actual-expected)!=0:
                        raise RuntimeError(("normalized face entry",alpha,target,face,actual,expected))
                    observed.add(target)
                    count+=1
                    if probability:
                        nonzero+=1
                    else:
                        zeros+=1
            if not set(given).issubset(observed):
                raise RuntimeError(("unexamined move",alpha,face,set(given)-observed))
    return {"all_three_doubled_spin_cutoff":cutoff,"starting_labels":len(lab),
            "exact_normalized_entry_equalities":count,"nonzero_move_equalities":nonzero,
            "exact_zero_selection_rules":zeros,"seconds":time.perf_counter()-started,
            "comparison":"Gegenbauer x/y multiplication transformed with exact 6j, versus upstream probabilities times sqrt(D_old/D_new)"}


def sector_basis(lab,sign):
    idx={a:i for i,a in enumerate(lab)}
    rows=[];cols=[];values=[];column=0
    for i,(n,m,p) in enumerate(lab):
        j=idx[(m,n,p)]
        if i>j:
            continue
        if i==j:
            if sign==1:
                rows.append(i);cols.append(column);values.append(1.0);column+=1
        else:
            rows.extend((i,j));cols.extend((column,column));values.extend((1/math.sqrt(2),sign/math.sqrt(2)));column+=1
    return coo_matrix((values,(rows,cols)),shape=(len(lab),column)).tocsr()


def spectral_sector_check(beta=4.0,cutoff=12):
    lab,W=upstream.build(cutoff)
    labels=np.array(lab)
    ks=ive(np.arange(cutoff+1)+1,beta)/ive(1,beta)
    k=ks[labels[:,0]+labels[:,1]]*ks[labels[:,0]+labels[:,2]]**3*ks[labels[:,1]+labels[:,2]]**3
    root=np.sqrt(k)
    G=beta*(W-2*eye(len(lab)))
    def apply(v): return root*expm_multiply(G,root*v)
    operator=LinearOperator(G.shape,matvec=apply,dtype=float)
    index={a:i for i,a in enumerate(lab)}
    swap=np.array([index[(m,n,p)] for n,m,p in lab])
    results={"beta":beta,"all_three_spin_cutoff":cutoff,"basis_dimension":len(lab),
             "operator_scope":"upstream killed magnetic walk exp(beta Pi_N W Pi_N), not full magnetic compression"}
    for name,v0 in (("upstream_ones",np.ones(len(lab))),
                    ("generic_random",np.random.default_rng(20261206).normal(size=len(lab)))):
        values,vectors=eigsh(operator,k=3,which="LA",tol=1e-11,v0=v0)
        order=np.argsort(values)[::-1];values=values[order];vectors=vectors[:,order]
        results[name]={"eigenvalues":values.tolist(),"rho_from_returned_top_two":float(values[1]/values[0]),
                       "exchange_parities":[float(vectors[:,j]@vectors[swap,j]) for j in range(3)]}
    for sign,name in ((1,"explicit_even_sector"),(-1,"explicit_odd_sector")):
        q=sector_basis(lab,sign)
        reduced=LinearOperator((q.shape[1],q.shape[1]),matvec=lambda v:q.T@apply(q@v),dtype=float)
        values=eigsh(reduced,k=3,which="LA",tol=1e-11,
                     v0=np.random.default_rng(701+sign).normal(size=q.shape[1]),return_eigenvectors=False)
        results[name]={"dimension":q.shape[1],"eigenvalues_descending":np.sort(values)[::-1].tolist()}
    return results


def main():
    snapshot=UPSTREAM_PATH
    output={"upstream_commit":COMMIT,"snapshot_sha256":hashlib.sha256(snapshot.read_bytes()).hexdigest(),
            "exact_moves":exact_moves(),"spectral_sectors":spectral_sector_check()}
    print(json.dumps(output,indent=2))


if __name__=="__main__":main()
