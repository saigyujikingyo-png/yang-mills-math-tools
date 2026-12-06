"""Full theta-graph electric basis and matrix-free magnetic spectrum.

Coordinates: U=A C^{-1}, V=B C^{-1}, x=tr(U)/2, y=tr(V)/2,
z=axis(U).axis(V). Thus hout=xy+sqrt(1-x^2)sqrt(1-y^2)z.

This computes a complete rectangular electric cutoff nA,nB<=N, including
ALL shared spins c=|a-b|,...,a+b. No independent-plaquette approximation.
Floating-point eigenvalues and quadrature are diagnostics, not certificates.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.special import eval_gegenbauer, eval_legendre, gammaln, ive, roots_jacobi


def layout(cutoff):
    offsets=[]
    triples=[]
    total=0
    for ell in range(cutoff+1):
        offsets.append(total)
        k=cutoff-ell+1
        triples.extend((na,nb,ell) for na in range(ell,cutoff+1)
                       for nb in range(ell,cutoff+1))
        total += k*k
    return offsets,np.array(triples,dtype=int),total


def shared_casimir(na,nb):
    a,b=na/2,nb/2
    ell=np.arange(min(na,nb)+1,dtype=float)
    diagonal=a*(a+1)+b*(b+1)-ell*(ell+1)/2
    k=ell[:-1]+1
    off=-k*np.sqrt(((na+1)**2-k*k)*((nb+1)**2-k*k)) / (2*np.sqrt((2*k-1)*(2*k+1)))
    if len(ell)==1:
        return diagonal,np.ones((1,1)),0.0
    eigenvalues,vectors=eigh_tridiagonal(diagonal,off)
    cs=np.arange(abs(na-nb),na+nb+1,2)/2
    discrepancy=float(np.max(np.abs(eigenvalues-cs*(cs+1))))
    # Column phases do not affect K; make the l=0 component positive.
    vectors *= np.where(vectors[0]<0,-1,1)[None,:]
    return eigenvalues,vectors,discrepancy


def electric_half(cutoff,beta,offsets,total):
    orders=np.arange(2*cutoff+3)
    ratios=ive(orders+1,beta)/ive(1,beta)
    rows=[]; cols=[]; vals=[]
    discrepancy=0.0
    for na in range(cutoff+1):
        for nb in range(cutoff+1):
            _,vectors,error=shared_casimir(na,nb)
            discrepancy=max(discrepancy,error)
            nc=np.arange(abs(na-nb),na+nb+1,2)
            kh=(ratios[na]**3*ratios[nb]**3*ratios[nc])**0.5
            block=(vectors*kh[None,:])@vectors.T
            ids=np.array([offsets[ell]+(na-ell)*(cutoff-ell+1)+nb-ell
                          for ell in range(min(na,nb)+1)])
            rr,cc=np.meshgrid(ids,ids,indexing="ij")
            rows.extend(rr.ravel()); cols.extend(cc.ravel()); vals.extend(block.ravel())
    half=coo_matrix((vals,(rows,cols)),shape=(total,total)).tocsr()
    return half,float(ratios[cutoff+1]**3),discrepancy


def magnetic_radial_blocks(cutoff,lam,quadrature):
    blocks=[]
    worst_gram=0.0
    for ell in range(cutoff+1):
        nodes,weights=roots_jacobi(quadrature,ell+0.5,ell+0.5)
        degrees=np.arange(ell,cutoff+1)
        logs=ell*math.log(2)+gammaln(ell+1)+0.5*(gammaln(degrees-ell+1)
              +np.log(degrees+1)-gammaln(degrees+ell+2))
        # sqrt((2/pi) w) N_nl C_(n-l)^(l+1), already orthonormal.
        weighted=np.column_stack([
            np.sqrt(2/math.pi*weights)*math.exp(logs[i])
            *eval_gegenbauer(int(n-ell),ell+1,nodes)
            for i,n in enumerate(degrees)])
        worst_gram=max(worst_gram,float(np.max(np.abs(weighted.T@weighted-np.eye(len(degrees))))))
        block=weighted.T@(np.exp(lam*(nodes-1))[:,None]*weighted)
        blocks.append((block+block.T)/2)
    return blocks,worst_gram


class ThetaOperator:
    def __init__(self,beta,lam,cutoff,quadrature=80):
        self.beta=beta; self.lam=lam; self.cutoff=cutoff
        self.offsets,self.triples,self.dimension=layout(cutoff)
        self.electric_half,self.tail_norm,self.casimir_label_error=electric_half(
            cutoff,beta,self.offsets,self.dimension)
        self.magnetic_blocks,self.radial_gram_error=magnetic_radial_blocks(cutoff,lam,quadrature)
        self.operator=LinearOperator((self.dimension,self.dimension),matvec=self.apply,dtype=float)

    def magnetic_apply(self,v):
        result=np.empty_like(v)
        for ell,block in enumerate(self.magnetic_blocks):
            k=self.cutoff-ell+1
            start=self.offsets[ell]
            stop=start+k*k
            matrix=v[start:stop].reshape(k,k)
            result[start:stop]=(block@matrix@block.T).ravel()
        return result

    def apply(self,v):
        q=self.electric_half@v
        return self.electric_half@self.magnetic_apply(q)

    def exchange(self,v):
        result=np.empty_like(v)
        for ell in range(self.cutoff+1):
            k=self.cutoff-ell+1
            start=self.offsets[ell]
            result[start:start+k*k]=v[start:start+k*k].reshape(k,k).T.ravel()
        return result

    def low_block_regression(self):
        if self.cutoff<1:
            return None
        ids=[self.offsets[ell]+(1-ell)*(self.cutoff-ell+1)+(1-ell) for ell in (0,1)]
        change=np.array([[0.5,math.sqrt(3)/2],[math.sqrt(3)/2,-0.5]])
        qblock=np.diag([self.magnetic_blocks[ell][1-ell,1-ell]**2 for ell in (0,1)])
        actual=change.T@qblock@change
        if self.lam==0:
            z,m=1.0,0.25
        else:
            z=2*ive(1,self.lam)/self.lam
            m=1-3*ive(2,self.lam)/(self.lam*ive(1,self.lam))
        target=z*z*np.array([[4/3*(4*m*m-2*m+1),4/(3*math.sqrt(3))*(4*m-1)*(2*m+1)],
                            [4/(3*math.sqrt(3))*(4*m-1)*(2*m+1),4/9*(28*m*m-2*m+1)]])
        electric=self.electric_half[ids,:][:,ids].toarray()
        p=ive(2,self.beta)/ive(1,self.beta)
        q=ive(3,self.beta)/ive(1,self.beta)
        electricity=change.T@(electric@electric)@change
        return {"magnetic_block_error":float(np.max(np.abs(actual-target))),
                "electric_block_error":float(np.max(np.abs(electricity-np.diag([p**6,p**6*q]))))}


def solve(beta,lam,cutoff,quadrature=80,eigenvalues=5,tolerance=2e-12,save=None):
    started=time.perf_counter()
    model=ThetaOperator(beta,lam,cutoff,quadrature)
    # A symmetric starting vector could miss an antisymmetric first excitation.
    start=np.random.default_rng(20261206).normal(size=model.dimension)
    values,vectors=eigsh(model.operator,k=min(eigenvalues,model.dimension-1),which="LA",
                         tol=tolerance,v0=start,ncv=min(model.dimension,max(24,4*eigenvalues+1)))
    order=np.argsort(values)[::-1]
    values=values[order]; vectors=vectors[:,order]
    if vectors[0,0]<0:
        vectors[:,0]*=-1
    residuals=[float(np.linalg.norm(model.apply(vectors[:,j])-values[j]*vectors[:,j]))
               for j in range(len(values))]
    ratios=values/values[0]
    result={
        "beta":beta,"lambda":lam,"cutoff_N":cutoff,"dimension":model.dimension,
        "quadrature_nodes":quadrature,"scale":"T multiplied by exp(-2 lambda)",
        "leading_scaled_eigenvalues":values.tolist(),"ratios_to_perron":ratios.tolist(),
        "lattice_gamma_estimate":float(-math.log(ratios[1])),
        "exchange_parities":[float(vectors[:,j]@model.exchange(vectors[:,j])) for j in range(len(values))],
        "eigen_residual_norms":residuals,"operator_tail_formula_evaluated_float":model.tail_norm,
        "truncation_enclosure_formula_using_floating_inputs":[float(values[1]/(values[0]+model.tail_norm)),
                                           float((values[1]+model.tail_norm)/values[0])],
        "casimir_label_error":model.casimir_label_error,
        "radial_orthonormality_error":model.radial_gram_error,
        "shared_channel_regression":model.low_block_regression(),
        "seconds":time.perf_counter()-started,
        "status":"floating-point diagnostic; analytic tail bound alone is not numerical certification",
    }
    # Trace is computed without an eigensolver, using K's diagonal in the
    # angular basis and the l-diagonal magnetic multiplication.
    electric=model.electric_half@model.electric_half
    magnetic_diagonal=np.concatenate([
        np.outer(np.diag(block),np.diag(block)).ravel()
        for block in model.magnetic_blocks])
    trace=float(electric.diagonal()@magnetic_diagonal)
    vacuum=np.zeros(model.dimension); vacuum[0]=1
    magnetic_vacuum=model.magnetic_apply(vacuum)
    trial_rayleigh=float(np.linalg.norm(model.electric_half@magnetic_vacuum)**2/magnetic_vacuum[0])
    result["scaled_trace_cutoff"]=trace
    result["trial_M_rayleigh_scaled"]=trial_rayleigh
    result["trace_over_trial_M_minus_one"]=trace/trial_rayleigh-1
    result["trace_over_actual_perron_minus_one"]=trace/values[0]-1
    if save is not None:
        target=Path(save)
        target.parent.mkdir(parents=True,exist_ok=True)
        qcoeff=model.electric_half@vectors[:,0]
        # This coefficient vector defines the polynomial q. The actual finite-rank
        # approximant is psi_N=M q/sqrt(l0); F_N=M^2 q/sqrt(l0). Do not replace
        # F_N with M or assume projected coefficients give a positive function.
        np.savez_compressed(target,triples=model.triples,eigenvalues=values,
                            eigenvectors=vectors,q_perron_coefficients=qcoeff,
                            beta=beta,lam=lam,cutoff=cutoff)
        result["perron_data"]=str(target)
    return result


def validate_exact_racah(max_degree=5):
    from sympy import Rational,sqrt
    from sympy.physics.wigner import wigner_6j
    worst=0.0
    for na in range(max_degree+1):
        for nb in range(max_degree+1):
            a,b=Rational(na,2),Rational(nb,2)
            cs=[Rational(nc,2) for nc in range(abs(na-nb),na+nb+1,2)]
            s=np.array([[float((-1)**int(a+b+c+ell)*sqrt((2*ell+1)*(2*c+1))
                         *wigner_6j(a,b,c,b,a,ell)) for c in cs]
                        for ell in range(min(na,nb)+1)])
            expected=s@np.diag([float(c*(c+1)) for c in cs])@s.T
            ell=np.arange(min(na,nb)+1,dtype=float)
            diag=float(a*(a+1)+b*(b+1))-ell*(ell+1)/2
            k=ell[:-1]+1
            off=-k*np.sqrt(((na+1)**2-k*k)*((nb+1)**2-k*k))/(2*np.sqrt((2*k-1)*(2*k+1)))
            actual=np.diag(diag)+np.diag(off,1)+np.diag(off,-1)
            worst=max(worst,float(np.max(abs(actual-expected))))
    if worst>1e-11:
        raise RuntimeError(("Racah validation failed",worst))
    return {"max_nA_nB":max_degree,"exact_6j_float_comparison_error":worst}


def evaluate_perron_data(path,x,y,z):
    """Evaluate the saved finite-rank Perron approximant, retaining relative axis.

    Returns normalized psi_N, F_N=Mbar psi_N, and q_N. It does not clip
    negative values or certify positivity/relative errors. The exact physical
    Perron function is the infinite-cutoff limit, not an asserted finite file.
    """
    data=np.load(path)
    cutoff=int(data["cutoff"]); lam=float(data["lam"])
    x,y,z=np.broadcast_arrays(np.asarray(x,dtype=float),np.asarray(y,dtype=float),np.asarray(z,dtype=float))
    shape=x.shape; x=x.ravel(); y=y.ravel(); z=z.ravel()
    if np.any(abs(x)>1) or np.any(abs(y)>1) or np.any(abs(z)>1):
        raise ValueError("x,y,z must belong to [-1,1]")
    offsets,_,_=layout(cutoff)
    coefficients=data["q_perron_coefficients"]
    q=np.zeros_like(x)
    for ell,start in enumerate(offsets):
        k=cutoff-ell+1
        matrix=coefficients[start:start+k*k].reshape(k,k)
        degrees=np.arange(ell,cutoff+1)
        logs=ell*math.log(2)+gammaln(ell+1)+0.5*(gammaln(degrees-ell+1)
              +np.log(degrees+1)-gammaln(degrees+ell+2))
        rx=np.array([math.exp(logs[i])*np.maximum(0,1-x*x)**(ell/2)
                     *eval_gegenbauer(int(n-ell),ell+1,x) for i,n in enumerate(degrees)])
        ry=np.array([math.exp(logs[i])*np.maximum(0,1-y*y)**(ell/2)
                     *eval_gegenbauer(int(n-ell),ell+1,y) for i,n in enumerate(degrees)])
        q+=math.sqrt(2*ell+1)*eval_legendre(ell,z)*np.einsum("ip,ij,jp->p",rx,matrix,ry,optimize=True)
    mbar=np.exp(lam*(x+y-2)/2)
    psi=mbar*q/math.sqrt(float(data["eigenvalues"][0]))
    f=mbar*psi
    return tuple(value.reshape(shape) for value in (psi,f,q))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--beta",type=float,nargs="+",default=[1,2,4,8,16])
    parser.add_argument("--cutoff",type=int,default=20)
    parser.add_argument("--quadrature",type=int,default=120)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--save-perron",action="store_true")
    parser.add_argument("--validate-racah",action="store_true")
    args=parser.parse_args()
    output=args.output
    if args.cutoff<1:
        parser.error("cutoff must be at least 1")
    if args.save_perron and output is None:
        parser.error("--save-perron requires --output")
    if output is not None:
        output.parent.mkdir(parents=True,exist_ok=True)
    data={"scope":"full relative-holonomy theta basis; finite-rank diagnostics", "results":[]}
    if args.validate_racah:
        data["racah_check"]=validate_exact_racah()
    for beta in args.beta:
        name=f"perron_beta_{beta:g}_N{args.cutoff}.npz"
        result=solve(beta,beta,args.cutoff,args.quadrature,save=(output.parent/name if args.save_perron else None))
        data["results"].append(result)
        if output is not None:
            output.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(data,indent=2))


if __name__=="__main__":
    main()
