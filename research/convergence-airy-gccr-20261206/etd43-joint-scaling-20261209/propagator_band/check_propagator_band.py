#!/usr/bin/env python3
"""Exact coefficient/algebra checks and actual continuous SU(2) diagnostics.

No floating eigensolver is used as a proof of an infinite physical spectrum.
The actual one-face matrix is integrated analytically via Bessel functions;
the finite charge cutoff and its non-interval tail diagnostic are explicit.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as F
import itertools
import json
import math
from pathlib import Path
import numpy as np
from scipy import linalg, special


def jhat(w: int, k: int) -> F:
    k = abs(k)
    z = F(2*w**3+w, 3)
    return sum((F((w-abs(l))*(w-abs(k-l)))
                for l in range(-w+1, w)
                if abs(k-l) < w), F(0))/z


def det3(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
            - a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
            + a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))


def exact_checks():
    count = 0
    for w in range(1, 17):
        assert jhat(w, 0) == 1
        count += 1
        for k in range(-2*w-2, 2*w+3):
            z = jhat(w, k)
            assert 0 <= z <= 1 and z == jhat(w, -k)
            if abs(k) > 2*w-2:
                assert z == 0
            count += 1
            for r in (1, 2, 3, 4):
                boolean = sum(((-1)**(j+1)*math.comb(r,j)*z**j
                               for j in range(1,r+1)), F(0))
                assert boolean == 1-(1-z)**r
                assert boolean == 0 if z == 0 else boolean > 0
                count += 1
    c = [[F(1),F(8,9),F(11,36)],
         [F(8,9),F(1),F(8,9)],
         [F(11,36),F(8,9),F(1)]]
    determinant = det3(c)
    assert determinant == -F(2225,11664)
    count += 1

    # Exact mixed-commutator and global Boolean identities, with integer
    # commuting generators and arbitrary rational matrix entries. These
    # are algebra checks, explicitly not Wilson probability sampling.
    labels = [(i,j) for i in range(4) for j in range(3)]
    cases = 0
    for left, right in itertools.product(labels, repeat=2):
        dx,dy = left[0]-right[0],left[1]-right[1]
        entry = F((1+left[0]+2*left[1])*(2+right[0]+right[1]),17)
        expansion = F(0)
        for j in range(3):
            for k in range(3):
                expansion += ((-1)**(j+k)*math.comb(2,j)*math.comb(2,k)
                              *left[0]**(2-j)*left[1]**(2-k)
                              *right[0]**j*right[1]**k*entry)
        assert expansion == dx*dx*dy*dy*entry
        zx,zy = jhat(2,dx),jhat(3,dy)
        e_x,e_y = 1-zx,1-zy
        assert (1-zx*zy)**2 == e_x**2+2*zx*e_x*e_y+zx*zx*e_y**2
        assert 2*zx*zy-(zx*zy)**2 == 1-(1-zx*zy)**2
        cases += 1
        count += 3
    return {"assertion_groups":count,"mixed_entry_cases":cases,
            "negative_principal_determinant":str(determinant),
            "scope":"Fraction coefficient and algebra checks; not a target-lattice spectrum."}


def fejer_checks():
    rng = np.random.default_rng(4302026)
    checks = 0
    max_violation = -1.0
    # Factor vectors generate every positive trigonometric polynomial by
    # Fejer-Riesz; these draws test only finitely many such factors.
    for W in range(1,33):
        for case in range(4):
            if case == 0:
                a=np.sqrt(2/(W+2))*np.sin(np.arange(1,W+2)*math.pi/(W+2))
            else:
                a=rng.normal(size=W+1)+1j*rng.normal(size=W+1)
                a=a/np.linalg.norm(a)
            for k in range(1,W+2):
                coefficient=abs(np.vdot(a[k:],a[:-k])) if k<=W else 0.0
                bound=math.cos(math.pi/(W//k+2))
                max_violation=max(max_violation,float(coefficient-bound))
                assert coefficient<=bound+4e-14
                checks+=1
        for k in range(1,W+1):
            # Exact chain length is checked against the actual finite
            # Hermitian part of the k-step shift (floating eigensolver).
            s=np.zeros((W+1,W+1))
            for j in range(W+1-k):s[j+k,j]=1
            radius=linalg.eigvalsh((s+s.T)/2,check_finite=False)[-1]
            assert abs(radius-math.cos(math.pi/(W//k+2)))<4e-14
            checks+=1
    return {"checks":checks,"maximum_roundoff_excess":max_violation,
            "scope":"Floating extremal shift and coefficient diagnostics; analytic proof in REPORT."}


def actual_matrix(beta:float, R:int):
    n=np.arange(R+1)
    c=special.ive(n+1,beta)/special.ive(1,beta)
    bm=(special.ive(np.abs(n[:,None]-n[None,:]),beta)
        -special.ive(n[:,None]+n[None,:]+2,beta))
    return (c*c)[:,None]*bm*(c*c)[None,:]


def coefficient_matrix(w:int, dim:int):
    vals=np.array([float(jhat(w,k)) for k in range(dim)])
    return vals[np.abs(np.arange(dim)[:,None]-np.arange(dim)[None,:])]


def actual_checks():
    records=[]
    worst_tail=0.0
    negative_cases=[]
    for beta in (16.,64.,256.,1024.):
        R=math.ceil(9*math.sqrt(beta))+12
        g=actual_matrix(beta,R)
        ev,vec=linalg.eigh(g,check_finite=False)
        lam=float(ev[-1])
        ground=vec[:,-1]
        if ground.sum()<0:ground=-ground
        assert ground[:3].min()>0
        ratios=np.clip(ev/lam,0,1)
        ratios[-1]=1.
        # ||G-P_R G P_R|| <= 2 c_(R+1)^2. The bound is evaluated with
        # floating Bessel functions; this is not an interval acceptance.
        cn=float(special.ive(R+2,beta)/special.ive(1,beta))
        rayleigh_lower=2*float(special.ive(1,beta))/beta
        tail_bound=2*cn*cn/rayleigh_lower
        worst_tail=max(worst_tail,tail_bound)
        p=ground*ground
        alpha=float(p.max())
        h=max(1,math.floor(1/(8*alpha)))
        zeta=1-(2*h-1)*alpha
        assert zeta>0
        pair_sep=float(np.sum((np.abs(np.arange(R+1)[:,None]
                                      -np.arange(R+1)[None,:])>=h)*p[:,None]*p[None,:]))
        assert pair_sep>=zeta-4e-14
        for t in (1.,2.,64.):
            xt=(vec*ratios**t)@vec.T
            for scale in (2,4,8):
                w=math.ceil(scale*math.sqrt(beta))
                jf=coefficient_matrix(w,R+1)
                positive=jf*xt
                signed=(2*jf-jf*jf)*xt
                err1=float(linalg.norm(xt-positive,2,check_finite=False))
                err2=float(linalg.norm(xt-signed,2,check_finite=False))
                assert err2<err1
                W=2*w-2
                rr=math.cos(math.pi/(W//h+2))
                delta=1-math.sqrt(1-zeta*(1-rr*rr))
                sigma=jf*(ground[:,None]*ground[None,:])
                purity=float(np.sum(sigma*sigma))
                assert purity<=1-zeta*(1-rr*rr)+4e-13
                norm_sigma=float(linalg.eigvalsh(sigma,check_finite=False)[-1])
                assert norm_sigma<=1-delta+4e-13
                positive_eigs=linalg.eigvalsh(positive,check_finite=False)
                qt=float(ratios[-2]**t)
                assert 1-positive_eigs[-1]>=(1-qt)*delta-8e-13
                # This derivative comparison is checked at the full
                # finite charge matrix; analytic tails remain separate.
                distance=np.arange(R+1)[:,None]-np.arange(R+1)[None,:]
                ad4=distance**4*xt
                commutator_bound=(math.pi**4/w**4)*float(linalg.norm(ad4,2,check_finite=False))
                assert err2<=commutator_bound+4e-13
                records.append({"beta":beta,"R":R,"t":t,"w":w,
                    "true_compressed_ratio":float(ratios[-2]),
                    "positive_error":err1,"signed_order2_error":err2,
                    "positive_perron_loss":float(1-positive_eigs[-1]),
                    "positive_induced_second_ratio":float(positive_eigs[-2]/positive_eigs[-1]),
                    "signed_min_eigenvalue":float(linalg.eigvalsh(signed,check_finite=False)[0]),
                    "universal_loss_lower":float((1-qt)*delta),
                    "finite_matrix_ad4_bound":commutator_bound,
                    "relative_cutoff_tail_bound_float":tail_bound})
        # The actual stationary rank-one block, with a rational signed
        # multiplier, has a strictly negative three-label minor.
        jf=coefficient_matrix(2,R+1)
        signed=(2*jf-jf*jf)*(ground[:,None]*ground[None,:])
        minor=float(np.linalg.det(signed[:3,:3]))
        predicted=float(-F(2225,11664))*float(np.prod(ground[:3]**2))
        assert minor<0 and abs(minor-predicted)<1e-14*max(1,abs(predicted))
        negative_cases.append({"beta":beta,"stationary_three_charge_determinant":minor,
                               "determinant_formula":predicted})
    assert worst_tail<1e-15
    return {"cases":records,"stationary_negative_cases":negative_cases,
            "max_tail_bound_float":worst_tail,
            "scope":"Actual continuous single magnetic face, complete class-function physical space before displayed charge compression. Bessel integration is exact analytically; all reported eigenvalues and tails are floating diagnostics, not interval certificates or target4D data."}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',default='results.json')
    args=parser.parse_args()
    out={"status":"PASS","exact":exact_checks(),"fejer":fejer_checks(),
         "actual":actual_checks()}
    Path(args.output).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('PASS exact groups',out['exact']['assertion_groups'])
    print('PASS Fejer diagnostics',out['fejer']['checks'])
    print('PASS actual continuous operator cases',len(out['actual']['cases']))
    print('negative exact minor',out['exact']['negative_principal_determinant'])
    print('largest floating cutoff bound',format(out['actual']['max_tail_bound_float'],'.9g'))


if __name__=='__main__':main()
