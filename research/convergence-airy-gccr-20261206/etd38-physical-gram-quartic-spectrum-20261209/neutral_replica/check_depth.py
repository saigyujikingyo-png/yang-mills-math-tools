#!/usr/bin/env python3
"""Exact data processing and continuous rooted-Wilson depth diagnostics.

Finite Markov/Gauss tests certify only their stated algebra; the SU2 radial
quadrature is continuous and ordinary floating-point, not interval-certified.
"""
from fractions import Fraction as F
from itertools import product
import json
import math
import platform

import numpy as np
import scipy
from scipy import special


def divergence(a, b):
    return sum((x-y)**2/(2*(x+y)) for x,y in zip(a,b))


def rational_data_processing():
    cases=0
    for i,j,k in product(range(1,4),repeat=3):
        a=[F(i,i+j+k),F(j,i+j+k),F(k,i+j+k)]
        b=[F(k+1,i+j+k+3),F(i+1,i+j+k+3),F(j+1,i+j+k+3)]
        w=[[F(1,4),F(3,4)],[F(2,3),F(1,3)],[F(4,5),F(1,5)]]
        aw=[sum(a[r]*w[r][c] for r in range(3)) for c in range(2)]
        bw=[sum(b[r]*w[r][c] for r in range(3)) for c in range(2)]
        assert divergence(aw,bw)<=divergence(a,b)
        cases+=1
    return {"label":"EXACT-FINITE-CERTIFICATE","cases":cases}


def two_state(q):
    return np.array([[1+q,1-q],[1-q,1+q]])/2


def pair_kernels(t):
    size=len(t); p=size*t
    pairs=list((i,j) for i in range(size) for j in range(i,size))
    ii=np.array([i for i,j in pairs]); jj=np.array([j for i,j in pairs])
    eta=np.array([1 if i==j else 2 for i,j in pairs],float)/size**2
    a=p[ii[:,None],ii[None,:]]*p[jj[:,None],jj[None,:]]
    b=p[ii[:,None],jj[None,:]]*p[jj[:,None],ii[None,:]]
    q=(a+b)/2; s=(a-b)/2
    loss=(s*s/q)@eta
    transported=(q*eta[None,:])@loss
    return loss,transported


def correlated_postprocessing():
    # Four states per cell: one radial bit and one orientation bit.
    # R averages the second orientation by a tree-edge law; G flips both.
    # This is an algebraic finite analogue, not a replacement for SU2.
    records=[]; max_commute=0.; max_dp=0.
    states=list(product(range(4),repeat=2)); size=len(states)
    index={x:i for i,x in enumerate(states)}
    for radial,angular,gamma in product([.2,.45],[.3,.55],[.25,.8]):
        local=np.kron(two_state(radial),two_state(angular))
        prodp=np.kron(local,local)
        w=np.zeros((size,size))
        for row,(a,b) in enumerate(states):
            for edge,global_flip in product([0,1],repeat=2):
                probability=(1+gamma*(1-2*edge))/4
                dest=(a^global_flip,b^(edge^global_flip))
                w[row,index[dest]]+=probability
        assert np.max(np.abs(w.sum(axis=1)-1))<1e-14
        assert np.max(np.abs(w.sum(axis=0)-1))<1e-14
        commute=float(np.max(np.abs(prodp@w-w@prodp)))
        max_commute=max(max_commute,commute)
        assert commute<1e-14
        actual=prodp@w
        q=max(radial,angular); kappa=float((4*local).max())
        for n in [2,4,8,12]:
            raw_n=np.linalg.matrix_power(prodp,n)
            actual_n=np.linalg.matrix_power(actual,n)
            assert np.max(np.abs(actual_n-raw_n@np.linalg.matrix_power(w,n)))<2e-14
            jraw,_=pair_kernels(raw_n)
            jactual,transported=pair_kernels(actual_n)
            max_dp=max(max_dp,float(np.max(jactual-jraw)))
            assert np.max(jactual-jraw)<5e-13
            delta=(kappa-1)*q**(n-2)
            if delta<=.5:
                bound=min(1.,8*delta**2)
                assert np.max(jactual)<=bound+2e-12
                assert np.max(transported)<=bound+2e-12
            records.append({"radial":radial,"angular":angular,"bridge":gamma,
                            "n":n,"delta":delta,"max_actual_J":float(jactual.max()),
                            "complete_transported_max":float(transported.max())})
    return {"label":"NUMERICAL-DIAGNOSTIC, finite correlated Markov analogue",
            "cases":len(records),"max_commutator":max_commute,
            "max_data_processing_excess":max_dp,"cases_detail":records}


def continuous_class(beta,order):
    # True SU2 class Haar density is (2/pi)*sqrt(1-x²) dx.
    x,w=special.roots_chebyu(order); w=(2/math.pi)*w
    labels=np.arange(64)
    chars=np.array([special.eval_chebyu(int(n),x) for n in labels]).T
    ratios=special.ive(labels+1,beta)/special.ive(1,beta)
    kinetic=(chars*(ratios**4)[None,:])@chars.T
    magnetic=np.exp(-beta*(1-x)/2)
    a=kinetic*(np.sqrt(w)*magnetic)[:,None]*(np.sqrt(w)*magnetic)[None,:]
    values,vectors=np.linalg.eigh(a)
    vac=vectors[:,-1]
    if vac.sum()<0:vac=-vac
    assert vac.min()>0
    lam=values[-1]; q0=values[-2]/lam
    pi=vac**2
    p=a/(lam*vac[:,None]*vac[None,:])
    assert p.min()>0
    transition=p*pi[None,:]
    eigen=vectors[:,-2]/vac
    eigen-=pi@eigen; eigen/=math.sqrt(pi@(eigen*eigen))
    b=float(np.max(np.abs(eigen)))
    out=[]
    for n in [1,2,3]:
        pn=np.linalg.matrix_power(transition,n)/pi[None,:]
        hp=(np.sqrt(pn)*pi[None,:])@np.sqrt(pn).T
        tn=float(pi@(hp*hp)@pi)
        lower=q0**(2*n)/(4*b*b)
        assert 1-tn>=lower-3e-11
        if n>=2:
            measured_kappa=float(p.max())
            delta=(measured_kappa-1)*q0**(n-2)
            assert np.max(np.abs(pn-1))<=delta+3e-10
        out.append({"n":n,"one_minus_t":1-tn,"proved_lower":lower})
    assert p.max()<=math.exp(4*beta)
    return {"lambda":float(lam),"class_q0":float(q0),"eigen_sup":b,
            "density_max":float(p.max()),"moment_checks":out}


def main():
    radial=[]; max_level_change=0.
    for beta in [.5,1.,2.,4.,8.]:
        coarse=continuous_class(beta,64); fine=continuous_class(beta,96)
        max_level_change=max(max_level_change,abs(coarse['class_q0']-fine['class_q0']))
        radial.append({"beta":beta,**fine})
    depth_cases=[]
    for beta,m in product([1.,4.,16.,64.],[1,10,1000,1000000]):
        n=math.ceil(5+(math.log(m)+8*beta)/math.log(4))
        log_bound=math.log(4*m)+8*beta+(-2*n+4)*math.log(4)
        assert log_bound<=-n*math.log(4)+1e-10
        log_delta=4*beta+(-n+2)*math.log(4)
        assert log_delta<=-math.log(2)
        depth_cases.append({"beta":beta,"M":m,"n":n})
    result={"python":platform.python_version(),"numpy":np.__version__,
            "scipy":scipy.__version__,"exact_data_processing":rational_data_processing(),
            "correlated_postprocessing":correlated_postprocessing(),
            "continuous_SU2_class":{"label":"ordinary continuous Haar Nyström diagnostic; 64 character terms, no certified tail or full angular spectrum",
                 "cases":radial,"max_64_96_q0_change":max_level_change},
            "depth_arithmetic":depth_cases,"status":"PASS"}
    with open('depth_checks.json','w',encoding='utf8') as f:
        json.dump(result,f,indent=2,sort_keys=True);f.write('\n')
    print('PASS: 27 exact divergence cases; 32 correlated complete-source controls;')
    print('5 continuous SU2 class kernels at 64/96 nodes; 16 depth arithmetic cases.')
    print('Finite analogues and floating quadrature do not certify the full SU2 operator.')


if __name__=='__main__':main()
