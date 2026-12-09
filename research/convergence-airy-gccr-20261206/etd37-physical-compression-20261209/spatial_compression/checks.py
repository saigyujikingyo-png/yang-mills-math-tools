#!/usr/bin/env python3
"""ETD38 spatial compression checks; exact algebra plus actual SU(2) diagnostics.

No Gibbs sampling or interval-certified eigensolver is claimed. Gaussian-limit
statements are proved in SC5; these finite continuous-Haar calculations audit the
normalizations and all angular channels through an explicit representation cutoff.
The kinetic truncation and quadrature error formulas are analytical; numerical
roundoff is not interval-enclosed. Run from any directory; writes only this folder.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import itertools
import json
import math
import sys
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.linalg as la
from scipy.special import eval_gegenbauer, gammaln, ive
from scipy.stats import poisson
import sympy as sp

HERE = Path(__file__).resolve().parent


def phi(beta, x):
    return x * (x + 2) / (4 * beta + x + 2)


def fusion(weights):
    out = {0}
    for n in weights:
        out = {q for a in out for q in range(abs(a - n), a + n + 1, 2)}
    return out


def fusion_budget_checks():
    count = 0
    min_margin = None
    beta_values = [Fraction(1, 4), Fraction(1), Fraction(4), Fraction(16), Fraction(64)]
    for beta in beta_values:
        for m in (1, 2, 3):
            for weights in itertools.product(range(7), repeat=m):
                budget = sum(phi(beta, Fraction(n)) for n in weights)
                for q in fusion(weights):
                    rhs = m * phi(beta, Fraction(q, m))
                    margin = budget - rhs
                    assert margin >= 0, (beta, weights, q, margin)
                    min_margin = margin if min_margin is None else min(min_margin, margin)
                    count += 1
    # Exact singlet-projector operator realignments, including multiplicity factors.
    ranks = []
    for d in range(1, 6):
        v = np.eye(d).reshape(-1) / math.sqrt(d)
        p = np.outer(v, v)
        realigned = p.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d*d, d*d)
        rank = int(np.linalg.matrix_rank(realigned, tol=1e-12))
        assert rank == d*d
        ranks.append({"irrep_dimension": d, "operator_schmidt_rank": rank})
    return {"exact_admissible_fusion_budgets": count,
            "minimum_exact_margin": str(min_margin), "singlet_ranks": ranks}


def recoupling_checks():
    p = sp.diag(1, 0)
    f = sp.Matrix([[1, sp.sqrt(3)], [sp.sqrt(3), -1]]) / 2
    q = f*p*f.T
    c = p*q-q*p
    assert f*f == sp.eye(2)
    assert c.T*c == sp.eye(2)*sp.Rational(3,16)
    assert p*q*p == p/4
    assert q*sp.Matrix([1,0]) != sp.Matrix([1,0])
    # Explicit original cubic spin-network support, no finite-group surrogate.
    v=(0,0,0); w=(2,0,0)
    paths=[
        [v,(1,0,0),w],
        [v,(0,1,0),(1,1,0),(2,1,0),w],
        [v,(0,-1,0),(1,-1,0),(2,-1,0),w],
        [v,(0,0,1),(1,0,1),(2,0,1),w],
    ]
    edges=set(); degree={}
    interiors=[]
    for path in paths:
        interiors.append(set(path[1:-1]))
        for a,b in zip(path,path[1:]):
            assert sum(abs(x-y) for x,y in zip(a,b))==1
            e=tuple(sorted((a,b)))
            assert e not in edges
            edges.add(e)
            for x in (a,b): degree[x]=degree.get(x,0)+1
    for a,b in itertools.combinations(interiors,2): assert not a & b
    assert len(edges)==14 and degree[v]==degree[w]==4
    assert all(d in (2,4) for d in degree.values())
    assert all(0 in fusion([1]*d) for d in degree.values())
    return {"commutator_squared_exact": "3/16", "path_edge_count": len(edges),
            "admissible_vertices": len(degree), "full_magnetic_witness":
            "<M^-1 psi0,(A_seq-A_seq*)M^-1 psi1>=c1(beta)^14 sqrt(3)/4"}


def casimir_checks():
    # Exact four-half-spin generator algebra; includes nested and disjoint cuts.
    pauli = [sp.Matrix([[0,1],[1,0]]),sp.Matrix([[0,-sp.I],[sp.I,0]]),sp.diag(1,-1)]
    identity=sp.eye(2)
    generators=[]
    for i in range(4):
        generators.append([sp.kronecker_product(*[pauli[a]/2 if k==i else identity
                                                  for k in range(4)]) for a in range(3)])
    def casimir(subset):
        return sum((sum((generators[i][a] for i in subset),sp.zeros(16))**2
                    for a in range(3)),sp.zeros(16))
    pairs=[({0},{0,1}),({0,1},{0,1,2}),({0,1},{2,3}),({1},{0,1,2,3})]
    for a,b in pairs:
        ca,cb=casimir(a),casimir(b)
        assert ca*cb==cb*ca
    total=casimir(set(range(4)))
    g=(total-2*sp.eye(16))*(total-6*sp.eye(16))/12
    assert g*g==g and sp.trace(g)==2
    checks=0
    for mask in range(1,15):
        s={k for k in range(4) if mask>>k&1}
        assert (casimir(s)-casimir(set(range(4))-s))*g == sp.zeros(16)
        checks+=1
    assert casimir({0,1})*casimir({1,2}) != casimir({1,2})*casimir({0,1})
    return {"exact_compatible_casimir_pairs": len(pairs),
            "exact_physical_complement_identities": checks,
            "physical_four_half_spin_dimension": 2}


def geometry_checks(period=6):
    vertices=list(itertools.product(range(period),repeat=3))
    edges=[(v,k) for v in vertices for k in range(3)]
    endpoint={}
    incident={v:set() for v in vertices}
    for i,(v,k) in enumerate(edges):
        w=list(v);w[k]=(w[k]+1)%period;w=tuple(w)
        endpoint[i]=(v,w)
        incident[v].add(i);incident[w].add(i)
    # A geometrically ordered hierarchy on original link coordinates.
    order=sorted(range(len(edges)),key=lambda i:(edges[i][0],edges[i][1]))
    clusters=[]
    def split(seq):
        clusters.append(set(seq))
        if len(seq)>8:
            m=len(seq)//2;split(seq[:m]);split(seq[m:])
    split(order)
    local={v:set() for v in vertices}
    for cluster in clusters:
        for v,ends in incident.items():
            s=frozenset(cluster & ends)
            if s and len(s)<len(ends):local[v].add(s)
    assert all(len(s)<=10 for s in local.values())
    # Twelve spatial plaquettes at a vertex correspond to non-opposite directions.
    directions=[(axis,sgn) for axis in range(3) for sgn in (-1,1)]
    corner_pairs=[(i,j) for i,j in itertools.combinations(range(6),2)
                  if directions[i][0]!=directions[j][0]]
    counts={}
    for mask in range(1,63):
        z=sum(bool(mask>>i&1)!=bool(mask>>j&1) for i,j in corner_pairs)
        assert z<=8
        counts[str(z)]=counts.get(str(z),0)+1
    return {"original_cubic_vertices":len(vertices),"original_links":len(edges),
            "hierarchy_nodes":len(clusters),
            "distinct_local_charge_conditions":sum(map(len,local.values())),
            "maximum_per_vertex_conditions":max(map(len,local.values())),
            "all_nontrivial_incident_masks":62,"crossing_face_counts":counts}


def radial_basis(nmax,ell,x):
    ns=np.arange(ell,nmax+1)
    lognorm=(2*ell*math.log(2)+gammaln(ns-ell+1)+np.log(ns+1)
             +2*gammaln(ell+1)-gammaln(ns+ell+2))/2
    pref=np.maximum(0,1-x*x)**(ell/2)
    return np.stack([math.exp(lognorm[i])*pref*eval_gegenbauer(int(n-ell),ell+1,x)
                     for i,n in enumerate(ns)])


def haar_nodes(order):
    theta=np.arange(1,order+1)*math.pi/(order+1)
    return np.cos(theta),2/(order+1)*np.sin(theta)**2


def one_square_halo_checks():
    # A physical square: bivalent Gauss gives the complete character basis.
    results=[]
    for beta,j,degree in [(1.,2,8),(4.,5,20),(12.,12,48)]:
        nmax=80;order=256
        x,w=haar_nodes(order)
        r=radial_basis(nmax,0,x)
        c=ive(np.arange(nmax+2)+1,beta)/ive(1,beta)
        kinetic=c[:nmax+1]**4
        b=np.exp(beta*(x-1))
        term=np.ones_like(x);poly=np.ones_like(x)
        for k in range(1,degree+1):
            term=term*beta*(1+x)/k;poly+=term
        bd=np.exp(-2*beta)*poly
        h=(r*(w*b))@r.T
        hd=(r*(w*bd))@r.T
        sk=np.sqrt(kinetic)
        h=sk[:,None]*h*sk[None,:]
        hd=sk[:,None]*hd*sk[None,:]
        lam=float(la.eigh(h,subset_by_index=[nmax,nmax],eigvals_only=True)[0])
        h/=lam;hd/=lam
        err=(h-hd)[j+1:,:j+1]
        md=hd[:j+1,:j+1]
        eta=float(poisson.sf(degree,2*beta));kappa=1-eta
        delta=min(1.,2**(1.5-float(phi(beta,j+1))))
        allowance=eta**2*delta/kappa*md
        diff=(allowance-err.T@err)
        smallest=float(la.eigh(diff,eigvals_only=True)[0])
        allowance_norm=float(la.norm(allowance,2))
        assert smallest >= -1e-12*max(1.,allowance_norm)
        halo=hd[j+degree+1:,:j+1]
        halo_max=float(np.max(np.abs(halo))) if halo.size else 0.
        assert halo_max<2e-13
        results.append({"beta":beta,"cutoff_J":j,"polynomial_degree_D":degree,
            "nonzero_actual_cross_residual_norm":float(la.norm(h[j+1:,:j+1],2)),
            "eta_poisson":eta,"relative_high_charge_allowance":delta,
            "relative_error_gram_min_eigenvalue":smallest,
            "beyond_exact_halo_max_abs":halo_max,
            "omitted_kinetic_norm_allowance":float(c[nmax+1]**4) if c[nmax+1]**4>0 else "positive; below floating exponent range",
            "log_omitted_kinetic_norm_allowance":float(4*math.log(c[nmax+1])),
            "scope":"actual continuous single-square magnetic multiplication; floating diagnostics"})
    return results


def full_figure_eight(beta):
    length=4
    nmax=8+math.ceil(5*math.sqrt(beta))
    order=nmax+math.ceil(beta+10*math.sqrt(beta))+50
    x,w=haar_nodes(order)
    c=ive(np.arange(nmax+2)+1,beta)/ive(1,beta)
    multipliers=c[:nmax+1]**length
    magnetic=np.exp(beta*(x-1))
    tops=[]
    radial_second=None
    max_orth_error=0.
    for ell in range(nmax+1):
        r=radial_basis(nmax,ell,x)
        gram=(r*w)@r.T
        max_orth_error=max(max_orth_error,float(np.max(np.abs(gram-np.eye(len(r))))))
        k=np.sqrt(multipliers[ell:])
        h=(r*(w*magnetic))@r.T
        h=k[:,None]*h*k[None,:]
        vals=la.eigh(h,subset_by_index=[max(0,len(h)-2),len(h)-1],eigvals_only=True)
        tops.append(float(vals[-1]))
        if ell==0:radial_second=float(vals[-2])
    ground=tops[0]
    angular_candidate=max(t*t for t in tops[1:])
    first=max(ground*radial_second,angular_candidate)
    kinetic_tail=float(c[nmax+1]**length)
    # Gaussian-Chebyshev(U) quadrature integrates radial products times a degree-D
    # Wilson polynomial exactly. Comparing true and quadrature positive measures
    # gives <=2*PoissonTail in each radial block. Roundoff remains un-enclosed.
    degree_exact=2*order-1-2*nmax
    quadrature_allowance=2*float(poisson.sf(degree_exact,2*beta))
    rho=3-2*math.sqrt(2)
    assert max_orth_error<1e-9
    q=first/(ground*ground)
    assert 0<q<1
    tail_ratios={str(j):max((t*t for t in tops[j+1:]),default=0)/(ground*ground)
                 for j in range(4)}
    return {"beta":beta,"raw_highest_weight_cutoff":nmax,
            "continuous_Haar_quadrature_order":order,"angular_blocks_checked":nmax+1,
            "max_Haar_orthogonality_error":max_orth_error,
            "single_loop_ground":ground,"physical_ground":ground**2,
            "physical_centered_ratio":q,
            "radial_first_ratio":radial_second/ground,
            "paired_angular_first_ratio":angular_candidate/(ground*ground),
            "physical_angular_tail_ratios":tail_ratios,
            "limiting_centered_ratio":rho**2,
            "limiting_physical_ground":rho**3,
            "single_loop_kinetic_truncation_allowance":kinetic_tail,
            "single_loop_quadrature_form_allowance_before_roundoff":quadrature_allowance,
            "two_loop_operator_allowance_before_roundoff":2*(kinetic_tail+quadrature_allowance),
            "scope":"all angular channels through cutoff; analytic omitted kinetic allowance; no rounding certificate"}


def gaussian_checks():
    # Independent Gaussian integration of Hermite generating functions at several
    # L values verifies the exact normalization and ratios in SC5.
    out=[]
    for length in (1,2,4,8,16):
        a=(length+2)/(4*length);b=1/length
        gamma=math.sqrt(4*a*a-b*b);d=a+gamma/2
        rho=(length+2-math.sqrt(length*length+4*length))/2
        assert abs(b/(2*d)-rho)<2e-14
        assert abs(1/math.sqrt(2*length*d)-math.sqrt(rho))<2e-14
        out.append({"length":length,"rho":rho,"SU2_two_loop_centered_ratio":rho**2,
                    "U1_two_loop_centered_ratio":rho})
    return out


def theta_cutoff_checks():
    # Check the original two-square incidence and the weighted PW projection
    # identity on continuous SU(2), not a finite-group or Gaussian replacement.
    # These are actual magnetic projection norms furnishing the bound on theta;
    # they are NOT direct numerical eigenvalues of the full theta transfer.
    v=(0,0);w=(1,0)
    paths=[[v,(0,1),(1,1),w],[v,(0,-1),(1,-1),w],[v,w]]
    edges=set();vertices=set()
    for path in paths:
        vertices.update(path)
        for s,t in zip(path,path[1:]):
            assert sum(abs(si-ti) for si,ti in zip(s,t))==1
            edge=tuple(sorted((s,t)))
            assert edge not in edges
            edges.add(edge)
    assert len(edges)==7 and len(vertices)==6
    sigma=sp.Matrix([[4,1],[1,4]])
    assert sigma.eigenvals()=={sp.Integer(3):1,sp.Integer(5):1}
    c_h=8/(3*math.pi**3);c_z=math.pi**2.5/2**2.5;a=.5
    c_star=c_h**7*a**21/c_z**7*math.exp(-57*a*a/2)
    assert c_star>0
    su2=[];u1=[]
    for beta in (1.,4.,16.,64.,256.,1024.):
        j=max(0,math.floor(beta**.25)-1)
        order=2*j+math.ceil(beta+10*math.sqrt(beta))+64
        x,wgt=haar_nodes(order)
        magnetic=np.exp(beta*(x-1))
        trace=0.;largest=0.
        for ell in range(j+1):
            r=radial_basis(j,ell,x)
            block=(r*(wgt*magnetic))@r.T
            trace+=(2*ell+1)*float(np.trace(block))
            largest=max(largest,float(la.eigh(block,eigvals_only=True)[-1]))
        dim=(j+1)*(j+2)*(2*j+3)//6
        z=2*float(ive(1,beta))/beta
        target=dim*z
        relerr=abs(trace-target)/target
        assert relerr<2e-10,(beta,j,trace,target)
        assert largest<=target*(1+2e-10)
        assert z<=c_z*beta**-1.5
        su2.append({"beta":beta,"raw_path_cutoff_J":j,"dimension":dim,
                    "actual_projection_norm_squared":largest,
                    "exact_HS_bound_dJ_zbeta":target,
                    "trace_identity_relative_error":relerr,
                    "continuous_Haar_quadrature_order":order,
                    "beta_3over2_zbeta":beta**1.5*z,
                    "scope":"actual continuous Wilson multiplication; bound input, not theta spectrum"})
        ns=np.arange(-j,j+1)
        toeplitz=ive(abs(ns[:,None]-ns[None,:]),beta)
        norm=float(la.eigh(toeplitz,eigvals_only=True)[-1])
        bound=(2*j+1)*float(ive(0,beta))
        assert norm<=bound*(1+1e-13)
        assert abs(np.trace(toeplitz)-bound)<1e-13
        u1.append({"beta":beta,"cutoff_J":j,"actual_projection_norm_squared":norm,
                   "exact_HS_bound":bound})
    rho3=(5-math.sqrt(21))/2;rho5=(7-math.sqrt(45))/2
    return {"actual_graph_edges":len(edges),"actual_graph_vertices":len(vertices),
            "path_lengths":[3,3,1],"covariance_exact":[[4,1],[1,4]],
            "covariance_eigenvalues_exact":[3,5],"explicit_Perron_cap_lower_bound":c_star,
            "full_theta_limiting_Perron":(rho3*rho5)**1.5,
            "full_theta_limiting_centered_ratio":rho3**2,
            "SU2_continuous_projection_controls":su2,"U1_continuous_projection_controls":u1,
            "scope":"analytic full-operator theorem in SC6; no numerical theta diagonalization claimed"}


def main():
    report={"started_utc":datetime.now(timezone.utc).isoformat(),
            "status":"mathematical drafts with exact algebra and floating actual-Wilson diagnostics",
            "fusion_and_rank":fusion_budget_checks(),
            "actual_lattice_recoupling_witness":recoupling_checks(),
            "compatible_casimirs":casimir_checks(),
            "spatial_geometry":geometry_checks(),
            "actual_single_square_halo":one_square_halo_checks(),
            "gaussian_normalizations":gaussian_checks(),
            "theta_cutoff_obstruction":theta_cutoff_checks()}
    spectra=[]
    for beta in (4.,16.,64.,256.):
        result=full_figure_eight(beta)
        spectra.append(result)
        print(f"actual Wilson beta={beta:g}: q={result['physical_centered_ratio']:.12g}; "
              f"Perron={result['physical_ground']:.12g}; all ell=0..{result['raw_highest_weight_cutoff']}",flush=True)
    report["actual_figure_eight_spectra"]=spectra
    target=(3-2*math.sqrt(2))**2
    assert abs(spectra[-1]["physical_centered_ratio"]-target)<0.002
    report["completed_utc"]=datetime.now(timezone.utc).isoformat()
    report["all_checks_passed"]=True
    (HERE/"CHECKS.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({"all_checks_passed":True,
                      "exact_fusion_budgets":report["fusion_and_rank"]["exact_admissible_fusion_budgets"],
                      "actual_Wilson_beta_values":len(spectra),
                      "scope":"not four-dimensional Gibbs sampling; no interval certificate"},indent=2))


if __name__=="__main__":
    class Tee:
        def __init__(self, *streams): self.streams=streams
        def write(self, text):
            for stream in self.streams: stream.write(text)
        def flush(self):
            for stream in self.streams: stream.flush()
    with (HERE/"EXECUTION.log").open("w") as logfile:
        original_stdout=sys.stdout
        sys.stdout=Tee(original_stdout,logfile)
        try:
            print("Command: python spatial_compression/checks.py")
            main()
        finally:
            sys.stdout=original_stdout
