#!/usr/bin/env python3
"""Finite exact checks and explicitly floating diagnostics for ETD34-PS1..5.

This is not Wilson Gibbs sampling, a spectral-gap computation, or a Lean run.
Run from any directory; JSON and a text log are written beside this script.
"""
from __future__ import annotations

from collections import deque
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import hashlib
import json
import math
import platform
import time

import mpmath as mp
import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.special import dawsn, j1
from scipy.stats import poisson


OUT = Path(__file__).resolve().parent
RNG = np.random.default_rng(342705)
REPORT = {"status": "PASS", "event_count_added_by_checks": 0,
          "external_model_reviews": 0, "lean_runs": 0,
          "interacting_Wilson_Gibbs_samples": 0, "groups": {}}


def lattice(shape):
    coords = list(product(*(range(n) for n in shape)))
    dim = len(shape)
    edges = [(x, mu) for x in coords for mu in range(dim)]
    lookup = {e: i for i, e in enumerate(edges)}
    def shift(x, mu):
        y = list(x); y[mu] = (y[mu] + 1) % shape[mu]
        return tuple(y)
    faces, meta = [], []
    for x in coords:
        for mu, nu in combinations(range(dim), 2):
            faces.append([lookup[(x, mu)], lookup[(shift(x, mu), nu)],
                          lookup[(shift(x, nu), mu)], lookup[(x, nu)]])
            meta.append((x, mu, nu))
    return edges, lookup, np.asarray(faces, dtype=int), meta, shift


def geometry_checks():
    cases = []
    total_faces = total_selected = 0
    for spatial, steps, active in [((8,8,8),(4,4,4),(1,2,3)),
                                   ((12,8,8),(6,4,4),(1,2,3)),
                                   ((8,12,8),(4,6,4),(1,3))]:
        reference = None
        for nt in (4,6,8):
            shape = (nt,) + spatial
            edges, lookup, faces, _, _ = lattice(shape)
            selected, counts = set(), []
            for c in product(*(range(0,n,h) for n,h in zip(spatial,steps))):
                for mu in active:
                    length = steps[mu-1]
                    path_set = []
                    for j in range(1,length-1):
                        x = [0,*c]; x[mu] = (x[mu]+j) % shape[mu]
                        if sum(x[1:]) % 2 == 0:
                            idx = lookup[(tuple(x),mu)]
                            assert idx not in selected
                            selected.add(idx); path_set.append(idx)
                    assert len(path_set) >= (length-2)//2
                    counts.append(len(path_set))
            marks = np.zeros(len(edges), dtype=int)
            marks[list(selected)] = 1
            hits = marks[faces].sum(axis=1)
            assert int(hits.max()) <= 1
            assert all(not marks[i] for i,(x,mu) in enumerate(edges)
                       if x[0] == 1 and mu != 0)
            current = (len(selected), tuple(counts))
            if reference is None: reference = current
            assert current == reference, "temporal size entered source count"
            cases.append({"shape":shape,"steps":steps,"active":active,
                          "plaquettes":len(faces),"selected_links":len(selected),
                          "coarse_paths":len(counts),"max_selected_per_face":int(hits.max())})
            total_faces += len(faces); total_selected += len(selected)
    REPORT["groups"]["PS1_exact_4D_incidence"] = {
        "evidence":"EXACT-FINITE-COMBINATORICS", "cases":cases,
        "plaquette_incidences_checked":total_faces,
        "selected_link_occurrences":total_selected}


def mm(a,b):
    return [[sum((a[i][k]*b[k][j] for k in range(len(b))),F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def determinant(a):
    a = [list(row) for row in a]; n = len(a); det = F(1)
    for j in range(n):
        nz = next((i for i in range(j,n) if a[i][j]),None)
        if nz is None: return F(0)
        if nz != j: a[j],a[nz] = a[nz],a[j]; det = -det
        pivot = a[j][j]; det *= pivot
        for i in range(j+1,n):
            q = a[i][j]/pivot
            for k in range(j+1,n): a[i][k] -= q*a[j][k]
    return det


def rational_source_checks():
    states = list(product((-1,1),repeat=2))
    cases = 0; minors = 0; filtered_identities = 0
    for eta,r in product((F(1,10),F(1,3),F(4,5)),(F(1,4),F(2,3),F(99,100))):
        pi = [(1+eta*x*y)/4 for x,y in states]
        p = [[(1+r*x*xx)*(1+eta*xx*yy)/4 for xx,yy in states]
             for x,y in states]
        assert all(sum(row) == 1 and all(z>0 for z in row) for row in p)
        assert all(pi[i]*p[i][j] == pi[j]*p[j][i] for i in range(4) for j in range(4))
        sym = [[pi[i]*p[i][j] for j in range(4)] for i in range(4)]
        for k in range(1,5):
            for ids in combinations(range(4),k):
                assert determinant([[sym[i][j] for j in ids] for i in ids]) >= 0
                minors += 1
        py = [sum(p[i][j]*states[j][1] for j in range(4)) for i in range(4)]
        assert py == [r*eta*x for x,y in states]
        g = sum(pi[i]*py[i]**2 for i in range(4))
        assert g == r*r*eta*eta
        pt = [[F(int(i==j)) for j in range(4)] for i in range(4)]
        for t in range(5):
            evolved = [sum(pt[i][j]*py[j] for j in range(4)) for i in range(4)]
            c = sum(pi[i]*py[i]*evolved[i] for i in range(4))
            assert c == r**(t+2)*eta**2 and c/g == r**t
            filtered_identities += 1; pt = mm(pt,p)
        cases += 1
    # Exact positive-half conditional projection and actual reflection norm.
    reflection_cases = 0
    for r,t in product((F(1,100),F(1,5),F(3,4)),(F(-1,3),F(1,4),F(2,3))):
        law = [(1+r*x*y)/4 for x,y in states]
        f = [x+t*y for x,y in states]
        g = [(1+t*r)*x for x,y in states]
        jf = [y+t*x for x,y in states]
        jg = [(1+t*r)*y for x,y in states]
        v2 = sum(p*x*x for p,x in zip(law,f))
        u2 = sum(p*x*x for p,x in zip(law,g))
        eps2 = sum(p*(x-y)**2 for p,x,y in zip(law,f,g))
        q = sum(p*x*y for p,x,y in zip(law,f,jf))
        qp = sum(p*x*y for p,x,y in zip(law,g,jg))
        assert u2 == v2-eps2 and qp == r*(1+t*r)**2 >= 0
        assert (q-qp)**2 <= 4*v2*eps2
        assert qp/u2 == r  # ordinary L2 norm does not lower-bound OS norm.
        reflection_cases += 1
    REPORT["groups"]["PS2_exact_filtered_control"] = {
        "evidence":"EXACT-RATIONAL-FINITE-CONTROL", "positive_reversible_models":cases,
        "nonnegative_principal_minors":minors,"filtered_Gram_identities":filtered_identities,
        "Wilson_model":False}
    REPORT["groups"]["PS4_exact_half_projection_control"] = {
        "evidence":"EXACT-RATIONAL-FINITE-CONTROL", "cases":reflection_cases,
        "Wilson_model":False,"ordinary_norm_not_physical_norm":True}


def relative_gram_checks():
    max_ratio = 0.; cases = 0
    for n in range(2,7):
        for repeat in range(5):
            q,_ = np.linalg.qr(RNG.normal(size=(n,n)))
            gh = q @ np.diag(np.geomspace(1,1.e-3,n)) @ q.T
            g = gh @ gh
            z,_ = np.linalg.qr(RNG.normal(size=(n,n)))
            b = z @ np.diag(np.linspace(.05,.95,n)) @ z.T
            c = gh @ b @ gh
            errors = []
            for eps in (.07,.03):
                z,_ = np.linalg.qr(RNG.normal(size=(n,n)))
                errors.append(gh @ (z@np.diag(RNG.uniform(-eps,eps,n))@z.T) @ gh)
            gt,ct = g+errors[0],c+errors[1]
            discrepancy = np.max(np.abs(eigh(ct,gt,eigvals_only=True)-eigh(c,g,eigvals_only=True)))
            bound = .1/.93
            assert discrepancy <= bound + 1.e-8
            max_ratio = max(max_ratio,float(discrepancy/bound)); cases += 1
    REPORT["groups"]["PS2_relative_Gram_diagnostic"] = {
        "evidence":"FLOATING-DIAGNOSTIC","cases":cases,
        "maximum_error_over_proved_bound":max_ratio,"largest_Gram_condition_number":1.e6}


def circle_equal(sigma):
    def integrand(theta):
        r = 2*math.sin(theta/2)
        d = (1/(8*math.pi**2*sigma**2) if r==0 else
             dawsn(r/(2*sigma))/(4*math.pi**2*sigma*r))
        return math.cos(theta)*d
    return 4*math.pi*quad(integrand,0,math.pi,epsabs=1.e-10,epsrel=1.e-10,limit=200)[0]


def maxwell_checks():
    perimeter = []
    target = math.sqrt(math.pi)/4
    for sigma in (.4,.2,.1,.05,.025,.0125):
        v = circle_equal(sigma)
        assert v>0
        perimeter.append({"sigma":sigma,"V0":v,"sigma_V0":sigma*v,
                          "relative_error_to_limit":abs(sigma*v/target-1)})
    assert perimeter[-1]["relative_error_to_limit"] < .04
    assert perimeter[-1]["relative_error_to_limit"] < perimeter[0]["relative_error_to_limit"]
    mu,weight = np.polynomial.legendre.leggauss(80)
    transverse = np.sqrt(1-mu*mu)
    tails = []
    for sigma in (.2,.6):
        v0 = circle_equal(sigma)
        for t in (10.,20.,40.,80.):
            def integrand(p):
                angular = float(weight @ (j1((p/t)*transverse)**2))
                return p*math.exp(-p-(sigma*p/t)**2)*angular
            v = quad(integrand,0,80,epsabs=1.e-13,epsrel=1.e-10,limit=150)[0]/(2*t*t)
            complex_c = math.expm1(v)/math.expm1(v0)
            real_c = (math.sinh(v/2)/math.sinh(v0/2))**2
            assert 0<real_c<1 and 0<complex_c<1
            tails.append({"sigma":sigma,"time":t,"t4_V":t**4*v,
                          "complex_tail_ratio":complex_c*t**4*math.expm1(v0),
                          "real_tail_ratio":real_c*t**8*2*(2*math.sinh(v0/2)**2)})
        assert abs(tails[-1]["t4_V"]-1)<.003
        assert abs(tails[-1]["real_tail_ratio"]-1)<.006
    REPORT["groups"]["PS3_Maxwell_circle_diagnostic"] = {
        "evidence":"FLOATING-QUADRATURE-DIAGNOSTIC","charge":1,"circle_radius":1,
        "perimeter_limit":target,"perimeter_rows":perimeter,"spectral_tail_rows":tails,
        "quadrature_not_interval_certificate":True}


def reflection_flow_checks():
    mp.mp.dps=60; rows=[]; maxerr=mp.mpf(0)
    for omega,s in product((mp.mpf('.5'),mp.mpf(1),mp.mpf(2)),
                           (mp.mpf('.02'),mp.mpf('.2'),mp.mpf(1))):
        alpha=2*s; decay=mp.exp(-alpha*omega**2)
        c0=mp.erfc(omega*mp.sqrt(alpha))/(2*omega)
        i0=1/(2*mp.sqrt(mp.pi*alpha)); i2=i0/(2*alpha)
        c2=-decay*i0+omega**2*c0
        m4=decay*i2-omega**2*decay*i0+omega**4*c0
        assert c2<0 and m4>0
        eps=mp.sqrt(3*abs(c2)/(217*m4))
        def c(t):
            return (mp.exp(-omega*t)*mp.erfc(omega*mp.sqrt(alpha)-t/(2*mp.sqrt(alpha)))+
                    mp.exp(omega*t)*mp.erfc(omega*mp.sqrt(alpha)+t/(2*mp.sqrt(alpha))))/(4*omega)
        q=c(2*eps)+c(4*eps)-2*c(3*eps)
        proved=-abs(c2)*eps**2/2
        assert q<=proved<0
        qsp=mp.exp(-alpha*omega**2-2*omega*eps)/(2*omega)*(1-mp.exp(-omega*eps))**2
        assert qsp>0
        integral=decay*mp.quad(lambda p:mp.cos(3*eps*p)*mp.exp(-alpha*p*p)/(p*p+omega*omega),[0,mp.inf])/mp.pi
        err=abs(integral-c(3*eps)); maxerr=max(maxerr,err)
        assert err<mp.mpf('1e-45')
        rows.append({"omega":str(omega),"s":str(s),"epsilon":mp.nstr(eps,20),
                     "reflection_Q":mp.nstr(q,20),"negative_upper_bound":mp.nstr(proved,20),
                     "spatial_reflection_Q":mp.nstr(qsp,20)})
    REPORT["groups"]["PS4_inherited_reflection_regression"]={
        "evidence":"HIGH-PRECISION-DIAGNOSTIC","counts_as_new_event":False,
        "decimal_precision":60,"cases":rows,"max_quadrature_error":mp.nstr(maxerr,12)}


def qmul(a,b):
    return np.concatenate(((a[...,:1]*b[...,:1]-np.sum(a[...,1:]*b[...,1:],axis=-1,keepdims=True)),
        a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])),axis=-1)


def conj(a):
    return a*np.array([1.,-1.,-1.,-1.])


def qexp(v,t):
    norm=np.linalg.norm(v,axis=-1,keepdims=True)
    ratio=np.divide(np.sin(t*norm),norm,out=np.full_like(norm,t),where=norm>0)
    return np.concatenate((np.cos(t*norm),ratio*v),axis=-1)


def haar_quaternions(n):
    q=RNG.normal(size=(n,4)); return q/np.linalg.norm(q,axis=1,keepdims=True)


def field_checks():
    edges,lookup,faces,meta,shift=lattice((4,4,4))
    n=len(edges); pnum=len(faces)
    eta=np.array([-1. if mu==0 and nu==1 and x[0]==x[1]==0 else 1.
                  for x,mu,nu in meta])
    def plaquettes(u):
        q=u[faces]
        return qmul(qmul(qmul(q[:,0],q[:,1]),conj(q[:,2])),conj(q[:,3]))[:,0]
    def energy(u): return float(np.sum(1-eta*plaquettes(u)))
    def velocity(u):
        qs=[u[faces[:,0]],u[faces[:,1]],conj(u[faces[:,2]]),conj(u[faces[:,3]])]
        h=np.zeros_like(u)
        for slot in range(4):
            for component in range(4):
                factors=list(qs)
                base=np.zeros((pnum,4)); base[:,component]=1
                factors[slot]=base if slot<2 else conj(base)
                val=qmul(qmul(qmul(factors[0],factors[1]),factors[2]),factors[3])[:,0]*eta
                np.add.at(h[:,component],faces[:,slot],val)
        return h-np.sum(h*u,axis=1,keepdims=True)*u
    def flow(u,t):
        sol=solve_ivp(lambda _,v:velocity(v.reshape(n,4)).ravel(),(0,t),u.ravel(),
                      method="DOP853",rtol=2.e-10,atol=2.e-12)
        assert sol.success
        return sol.y[:,-1].reshape(n,4)
    h=.002; hessian_ratios=[]; lap_errors=[]; gauge_errors=[]; force_errors=[]
    u=haar_quaternions(n)
    for k in range(16):
        v=RNG.normal(size=(n,3)); v/=np.linalg.norm(v)
        up=qmul(qexp(v,h),u); um=qmul(qexp(v,-h),u)
        hess=(energy(up)-2*energy(u)+energy(um))/h**2
        assert abs(hess)<16+1.e-6
        hessian_ratios.append(abs(hess)/16)
        tangent=qmul(np.concatenate((np.zeros((n,1)),v),axis=1),u)
        fd=(energy(up)-energy(um))/(2*h)
        exact=-float(np.sum(velocity(u)*tangent))
        force_errors.append(abs(fd-exact))
        assert abs(fd-exact)<2.e-6
    # Sum every unit-S3 link-axis second difference; compare the exact cosine formula.
    delta_sum=0.; e0=energy(u)
    for e in range(n):
        for axis in range(3):
            v=np.zeros((1,3)); v[0,axis]=1
            up=u.copy(); um=u.copy()
            up[e]=qmul(qexp(v,h),u[e:e+1])[0]
            um[e]=qmul(qexp(v,-h),u[e:e+1])[0]
            delta_sum+=(energy(up)+energy(um)-2*e0)/h**2
    lap=12*float(eta@plaquettes(u))
    cosine_factor=2*(1-math.cos(h))/h**2
    lap_error=abs(delta_sum-lap*cosine_factor)
    assert lap_error<5.e-5
    coords=list(product(range(4),repeat=3)); g=haar_quaternions(len(coords))
    gl={x:g[i] for i,x in enumerate(coords)}
    left=np.array([gl[x] for x,mu in edges]); right=np.array([gl[shift(x,mu)] for x,mu in edges])
    gu=qmul(qmul(left,u),conj(right))
    gauge_error=abs(energy(gu)-energy(u)); assert gauge_error<1.e-11
    cov_force=np.max(np.abs(velocity(gu)-qmul(qmul(left,velocity(u)),conj(right))))
    assert cov_force<1.e-11
    center=np.array([-1. if mu==0 and x[0]==0 else 1. for x,mu in edges])[:,None]
    center_error=abs(energy(center*u)-energy(u)); assert center_error<1.e-11
    assert np.max(np.abs(velocity(center*u)-center*velocity(u)))<1.e-11
    tau=.03; fu=flow(u,tau); fgu=flow(gu,tau); inverse=flow(fu,-tau)
    flow_gauge=float(np.max(np.abs(fgu-qmul(qmul(left,fu),conj(right)))))
    inverse_error=float(np.max(np.abs(inverse-u)))
    unit_error=float(np.max(np.abs(np.sum(fu*fu,axis=1)-1)))
    assert flow_gauge<1.e-8 and inverse_error<1.e-8 and unit_error<1.e-8
    assert energy(fu)<energy(u)
    v=RNG.normal(size=(n,3)); v/=np.linalg.norm(v)
    perturb=1.e-5
    fpert=flow(qmul(qexp(v,perturb),u),tau)
    observed_ratio=float(np.linalg.norm(fpert-fu)/perturb)
    assert observed_ratio<=math.exp(16*tau)+1.e-5
    assert observed_ratio>=math.exp(-16*tau)-1.e-5
    REPORT["groups"]["PS5_actual_SU2_geometry_and_flow_diagnostic"]={
        "evidence":"FLOATING-CONTINUOUS-GROUP-DIAGNOSTIC","lattice":[4,4,4],
        "spatial_links":n,"spatial_plaquettes":pnum,"directional_Hessian_checks":16,
        "max_Hessian_ratio_to_16":max(hessian_ratios),"max_force_FD_error":max(force_errors),
        "Laplacian_link_axis_checks":3*n,"Laplacian_FD_residual":lap_error,
        "gauge_action_error":gauge_error,"gauge_force_error":float(cov_force),
        "center_action_error":center_error,"flow_time":tau,"flow_gauge_error":flow_gauge,
        "flow_inverse_error":inverse_error,"flow_unit_norm_error":unit_error,
        "observed_flow_differential_ratio":observed_ratio,
        "proved_ratio_interval":[math.exp(-16*tau),math.exp(16*tau)],
        "field_law":"independent Haar diagnostic initial coordinates, not Wilson Gibbs samples"}


def influence_tail_checks():
    edges,_,faces,_,_=lattice((4,4,4,4)); n=len(edges)
    rows=[]; cols=[]
    for face in faces:
        for i,j in product(face,repeat=2): rows.append(i); cols.append(j)
    matrix=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(n,n))
    assert np.all(matrix.diagonal()==6)
    assert np.all(np.asarray(matrix.sum(axis=1)).ravel()==24)
    start=0; dist=np.full(n,-1,dtype=int); dist[start]=0; queue=deque([start])
    while queue:
        e=queue.popleft()
        for f in matrix.indices[matrix.indptr[e]:matrix.indptr[e+1]]:
            if dist[f]<0: dist[f]=dist[e]+1; queue.append(f)
    cases=[]; basis=np.zeros(n); basis[start]=1
    for tau in (.01,.04,.1):
        kernel=expm_multiply(tau*matrix,basis)
        assert abs(kernel.sum()-math.exp(24*tau))<1.e-10
        for d in range(1,int(dist.max())+1):
            actual=float(kernel[dist>=d].sum())
            bound=math.exp(24*tau)*poisson.sf(d-1,24*tau)
            assert actual<=bound+1.e-12
            cases.append({"tau":tau,"distance":d,"matrix_tail":actual,"factorial_tail":float(bound)})
    chernoff=[]
    for x in (.24,1.,4.,12.):
        for d in (math.ceil(x),math.ceil(2*math.e*x)+1):
            exact=math.exp(x)*poisson.sf(d-1,x); bound=(math.e*x/d)**d
            assert exact<=bound*(1+1.e-12)
            chernoff.append({"x":x,"d":d,"tail":float(exact),"bound":bound})
    REPORT["groups"]["PS4_actual_incidence_influence_tail"]={
        "evidence":"EXACT-GEOMETRY-WITH-FLOATING-MATRIX-DIAGNOSTIC",
        "lattice":[4,4,4,4],"links":n,"plaquettes":len(faces),
        "incidence_row_sum":24,"incidence_diagonal":6,
        "matrix_tail_cases":cases,"Chernoff_cases":chernoff}


def main():
    started=time.perf_counter()
    checks=(geometry_checks,rational_source_checks,relative_gram_checks,maxwell_checks,
            reflection_flow_checks,field_checks,influence_tail_checks)
    log=[]
    for check in checks:
        t=time.perf_counter(); check()
        log.append(f"PASS {check.__name__} ({time.perf_counter()-t:.3f}s)")
        print(log[-1],flush=True)
    REPORT["runtime_seconds"]=time.perf_counter()-started
    REPORT["versions"]={"python":platform.python_version(),"numpy":np.__version__,
                        "scipy":scipy.__version__,"mpmath":mp.__version__}
    REPORT["script_sha256"]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (OUT/"CHECKS.json").write_text(json.dumps(REPORT,indent=2)+"\n")
    log.append("All finite checks passed. Floating diagnostics are not interval certificates.")
    log.append("No Wilson Gibbs sampling, Lean verification, external-model review, or mass-gap computation.")
    (OUT/"checks.log").write_text("\n".join(log)+"\n")
    print(log[-2]); print(log[-1])


if __name__ == "__main__": main()
