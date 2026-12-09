#!/usr/bin/env python3
"""OP1--OP5 finite diagnostics, 2026-12-09.

Only the Fraction checks are exact finite certificates. Quadrature, floating
quaternion calculations and conditional Bingham rejection samples are numerical
diagnostics. No samples from the full interacting Wilson law are taken.
Quaternion/complete-plaquette conventions follow the inherited ETD35-ST checks;
the assertions and source Gram computations here are new to this stream.
"""
from __future__ import annotations

import itertools
import json
import math
import platform
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import i0e, i1e, ive, roots_legendre, roots_hermite
from scipy.stats import qmc, norm

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(2026120904)
PAIRS = list(itertools.combinations(range(4), 2))
I = np.array([1., 0., 0., 0.])
E = np.eye(4)
RESULTS = {
    "seed": 2026120904,
    "baseline": "fec2cdf76673dd65e90b7c738928c70026acb23c",
    "dedup_midround_head": "1bdbe96df246fdcef722991d5b8fe195329328b1",
    "python": platform.python_version(),
    "numpy": np.__version__,
    "scipy": scipy.__version__,
    "full_wilson_gibbs_sampling": False,
    "physical_open_center_norm_verified": False,
    "external_model_review": False,
    "lean_or_interval_proof": False,
}


def qm(a, b):
    a, b = np.broadcast_arrays(np.asarray(a), np.asarray(b))
    return np.concatenate((
        a[..., :1] * b[..., :1] - np.sum(a[..., 1:] * b[..., 1:], axis=-1, keepdims=True),
        a[..., :1] * b[..., 1:] + b[..., :1] * a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    ), axis=-1)


def qc(a):
    return np.asarray(a) * np.array([1., -1., -1., -1.])


def qunit(shape=()):
    a = RNG.normal(size=tuple(shape) + (4,))
    return a / np.linalg.norm(a, axis=-1, keepdims=True)


def qcomm(p, q):
    return qm(qm(qm(p, q), qc(p)), qc(q))


def qexp(a):
    a = np.asarray(a)
    theta = np.linalg.norm(a)
    return I.copy() if theta == 0 else np.r_[math.cos(theta), math.sin(theta) * a / theta]


def coherent_field(shape, p, q):
    U = np.broadcast_to(I, tuple(shape) + (4, 4)).copy()
    grid = np.indices(shape)
    U[..., 2, :][grid[2] == shape[2] - 1] = p
    U[..., 3, :][grid[3] == shape[3] - 1] = q
    return U


def factors(U, d, e):
    return [U[..., d, :], np.roll(U[..., e, :], -1, axis=d),
            qc(np.roll(U[..., d, :], -1, axis=e)), qc(U[..., e, :])]


def product(fs):
    out = fs[0]
    for a in fs[1:]:
        out = qm(out, a)
    return out


def action(U, s, beta):
    shape = U.shape[:4]
    grid = np.indices(shape)
    total = 0.
    for d, e in PAIRS:
        vals = product(factors(U, d, e))[..., 0]
        signs = np.ones(shape)
        if (d, e) == (2, 3):
            signs[(grid[2] == shape[2]-1) & (grid[3] == shape[3]-1)] = s
        total += beta * np.sum(signs * vals)
    return float(total)


def action_derivative(U, dU, s, beta):
    shape = U.shape[:4]
    grid = np.indices(shape)
    total = 0.
    for d, e in PAIRS:
        fs, ds = factors(U, d, e), factors(dU, d, e)
        vals = sum(product([ds[k] if j == k else fs[j] for j in range(4)])[..., 0]
                   for k in range(4))
        signs = np.ones(shape)
        if (d, e) == (2, 3):
            signs[(grid[2] == shape[2]-1) & (grid[3] == shape[3]-1)] = s
        total += beta * np.sum(signs * vals)
    return float(total)


def protected_holonomy(U):
    out = I.copy()
    for j in range(U.shape[3]):
        out = qm(out, U[0, 0, 0, j, 3])
    return out


def exact_polynomial_checks():
    def poly(j, t):
        out = [F(0)] * (j+1)
        for k in range(j//2+1):
            out[j-2*k] = F((-1)**k * math.factorial(j),
                          math.factorial(k)*math.factorial(j-2*k)) / (8*t)**k
        return out

    def gm(k, t):
        if k % 2:
            return F(0)
        n = k//2
        return F(math.factorial(2*n), 2**n * math.factorial(n)) / (4*t)**n

    checks = 0
    for t in [F(1, 2), F(1), F(3), F(5)]:
        polys = [poly(j, t) for j in range(11)]
        for j, p in enumerate(polys):
            for k, q in enumerate(polys):
                val = sum((a*b*gm(r+s, t) for r, a in enumerate(p) for s, b in enumerate(q)), F(0))
                expected = F(math.factorial(j))/(4*t)**j if j == k else F(0)
                assert val == expected
                checks += 1
        assert polys[2] == [F(-1)/(4*t), F(0), F(1)]
    # The global conjugations by 1,i,j,k average the imaginary representation to zero.
    mats = [[1,1,1], [1,-1,-1], [-1,1,-1], [-1,-1,1]]
    assert all(sum(m[j] for m in mats) == 0 for j in range(3))
    # Central-binomial lower bound used uniformly over all degrees checked here.
    for j in range(101):
        assert F(math.comb(2*j, j), 4**j) >= F(1, 2*j+1)
        checks += 1
    RESULTS["exact_fraction"] = {
        "hermite_orthogonality_and_norm_identities": 484,
        "central_binomial_bound_instances": 101,
        "total_exact_fraction_checks": checks,
        "finite_conjugation_average_zero": True,
        "scope": "exact polynomial coefficients and Gaussian/arcsine comparison identities; not exact Wilson quadrature",
    }


def bingham_integrals(a):
    a = np.asarray(a)

    def vals(w):
        r = 1-w
        c1, c2 = r*(a[1]-a[0])/2, w*(a[3]-a[2])/2
        z = math.exp(-r*a[0]-w*a[2]) * i0e(c1) * i0e(c2)
        m = np.array([r*(1+i1e(c1)/i0e(c1))/2, r*(1-i1e(c1)/i0e(c1))/2,
                      w*(1+i1e(c2)/i0e(c2))/2, w*(1-i1e(c2)/i0e(c2))/2])
        return np.r_[z, z*m]
    splits = sorted(set([0., 1.] + [min(1., x/max(1., a[2])) for x in [.01, .1, 1., 5., 20.]]))
    sums = []
    for j in range(5):
        sums.append(sum(quad(lambda w: vals(w)[j], lo, hi, epsabs=1e-15, epsrel=2e-11, limit=160)[0]
                        for lo, hi in zip(splits, splits[1:])))
    return sums[0], np.array(sums[1:])/sums[0]


def check_op1():
    n = 160000
    cases = [[0,0,0,0], [0,0,0,30], [0,0,10,30], [0,1,2,3],
             [0,.1,10,100], [0,10,10,10], [0,100,200,300], [0,10000,10000,10000]]
    alpha0 = 2/(3*math.sqrt(3)*math.pi**2)
    out = []
    for a in cases:
        a = np.asarray(a, dtype=float)
        z, moments = bingham_integrals(a)
        exact_alpha = math.e/4*z*math.sqrt(np.prod(1+a))
        g = RNG.normal(size=(n, 4))/np.sqrt(1+a)
        p = g/np.linalg.norm(g, axis=1, keepdims=True)
        y = p*p @ a
        acceptance = math.e/4*np.exp(-y)*(1+y)**2
        assert np.max(acceptance) <= 1+2e-15
        take = RNG.uniform(size=n) < acceptance
        alpha = float(np.mean(take))
        empirical_moments = np.mean(p[take]**2, axis=0)
        assert exact_alpha >= alpha0
        assert abs(alpha-exact_alpha) <= 6*math.sqrt(exact_alpha*(1-exact_alpha)/n)+1/n
        maxerr = float(np.max(np.abs(empirical_moments-moments)))
        assert maxerr < 6/math.sqrt(np.sum(take))
        scalar_from_alpha = math.log(4/math.e)-.5*np.sum(np.log1p(a))+math.log(exact_alpha)
        assert abs(scalar_from_alpha-math.log(z)) < 5e-13
        out.append({"A_eigenvalues": a.tolist(), "acceptance_quadrature": exact_alpha,
                    "acceptance_conditional_sample": alpha, "accepted": int(np.sum(take)),
                    "max_component_second_moment_error": maxerr,
                    "log_Z_A": math.log(z)})
    RESULTS["OP1"] = {"alpha0_proved": alpha0, "proposal_budget_per_case": n,
                      "conditional_only": True, "cases": out,
                      "scope": "auxiliary root Bingham proposals, independent one-dimensional Hopf quadrature; not full Wilson Gibbs"}


def check_geometry_and_flip():
    err = 0.
    for j in range(1800):
        p, q = qunit(), qunit()
        v = q[1:]/np.linalg.norm(q[1:])
        seed = np.eye(3)[np.argmin(np.abs(v))]
        w = seed-v*np.dot(v, seed)
        w /= np.linalg.norm(w)
        z = np.cross(v, w)
        B = np.column_stack((I, np.r_[0,v], np.r_[0,w], np.r_[0,z]))
        O = B[:, [2,3,0,1]] @ B.T
        pp = O @ p
        err = max(err, abs(qcomm(pp,q)[0]+qcomm(p,q)[0]-2*q[0]**2),
                  float(np.max(np.abs(O@O-np.eye(4)))), abs(np.linalg.norm(pp)-1))
    assert err < 2e-13
    action_error = holonomy_error = 0.
    faces = 0
    for shape in [(4,4,4,4), (4,6,4,4)]:
        for j in range(8):
            p, q = qunit(), qunit()
            U = coherent_field(shape,p,q)
            beta = .11+j/13
            for s in [1,-1]:
                expected = beta*(6*math.prod(shape)-shape[0]*shape[1])+s*beta*shape[0]*shape[1]*qcomm(p,q)[0]
                action_error = max(action_error, abs(action(U,s,beta)-expected))
                faces += 6*math.prod(shape)
            holonomy_error = max(holonomy_error, float(np.max(np.abs(protected_holonomy(U)-q))))
    assert action_error < 1e-10 and holonomy_error < 2e-14
    root_err = 0.
    for t in [.01, .3, 1, 4, 20, 128]:
        for x in [0, .01, .3, .9, .999, 1]:
            h = 1-x*x
            zp = 1 if h == 0 else -math.expm1(-2*t*h)/(2*t*h)
            for s, expected in [(1,zp), (-1,zp*math.exp(-2*t*x*x))]:
                val = quad(lambda r: math.exp(s*t*(1-2*h*r)-t), 0, 1, epsabs=1e-13, epsrel=1e-12)[0]
                root_err = max(root_err, abs(val-expected))
    assert root_err < 2e-13
    RESULTS["complete_geometry_and_OP2_flip"] = {
        "continuous_plane_exchange_instances": 1800, "max_exchange_error": err,
        "complete_4d_cases": 16, "plaquette_evaluations": faces,
        "max_complete_action_error": action_error,
        "max_time2_spatial_winding_holonomy_error": holonomy_error,
        "independent_scaled_root_quadratures": 72, "max_root_integral_error": root_err,
    }


def hermite_values(x, L, t):
    phi = np.empty((len(x), L+1))
    phi[:,0] = (2*t/math.pi)**.25
    if L:
        phi[:,1] = 2*math.sqrt(t)*x*phi[:,0]
    for j in range(1,L):
        phi[:,j+1] = 2*math.sqrt(t)/math.sqrt(j+1)*x*phi[:,j]-math.sqrt(j/(j+1))*phi[:,j-1]
    return phi


def source_grams(t, L, nodes=None):
    n = max(240, int(24*math.sqrt(t))+1) if nodes is None else nodes
    u, w = roots_legendre(n)
    theta = math.pi/2*u
    w *= math.pi/2
    x = np.sin(theta)
    phi = hermite_values(x,L,t)
    endpoint = -np.expm1(-2*t*(1-x*x))
    central = np.exp(-2*t*x*x)
    D = phi.T @ ((w*endpoint*(1+central))[:,None]*phi)
    N = phi.T @ ((w*endpoint*central)[:,None]*phi)
    D0 = phi.T @ (w[:,None]*phi)
    rho = 2/eigh(D,N,subset_by_index=[L,L],eigvals_only=True)[0]
    parity = np.arange(L%2, L+1, 2)
    Dp, Np = D[np.ix_(parity,parity)], N[np.ix_(parity,parity)]
    rho_parity = 2/eigh(Dp,Np,subset_by_index=[len(parity)-1,len(parity)-1],eigvals_only=True)[0]
    return float(rho), float(rho_parity), D, N, D0, n


def finite_bounds(t,L):
    a = math.sqrt(math.pi)*math.factorial(2*L)*t**L*math.sqrt(2*t)/math.factorial(L)**3
    d = math.sqrt(2*L+1)*math.expm1(L*L/(8*t))
    e = (2*L+1)*(math.sqrt(math.pi/(2*t))+math.exp(-2*t))
    if L >= 2*t or d >= 1 or e >= 1:
        return None
    u = (1+d)**2*a/(1-L/(2*t))
    r2 = ((L+1)*math.log(3)+2*math.log(t))/t
    C = 3**(L+1)*math.sqrt(t)/(2*math.sqrt(math.pi))
    nm = 1-C*math.exp(-t)/t-math.exp(-2*t)*u
    if r2 >= 1 or nm <= 0:
        return None
    np_ = (1-r2)**(-.5)+math.sqrt(math.pi)/(2*t**1.5)
    lower = (2/a)*nm*(1-L/(2*t))/((1+e)*(1+d)**2)
    upper = (2/a)*np_/((1-e)*(1-d)**2)
    return lower, upper, 2/a, d, e


def check_op2_op3():
    out = []
    max_refinement = max_parity_error = 0.
    finite_bound_checks = 0
    for t in [32,128,512,2048,8192]:
        for L in [0,1,2,4,6,8]:
            rho,rhop,D,N,D0,n = source_grams(t,L)
            a = math.sqrt(math.pi)*math.factorial(2*L)*t**L*math.sqrt(2*t)/math.factorial(L)**3
            parity_err = abs(rho-rhop)/rho
            max_parity_error = max(max_parity_error, parity_err)
            assert parity_err < 2e-10
            # Refinement changes the actual continuous quadrature, not the algebraic test.
            rr,_,_,_,_,_ = source_grams(t,L,nodes=2*n)
            refinement = abs(rr-rho)/rho
            max_refinement = max(max_refinement,refinement)
            assert refinement < 2e-8
            # All lower-degree interference is retained by the generalized eigenproblem.
            trial = 2*N[L,L]/D[L,L]
            assert rho <= trial*(1+2e-12)
            bounds = finite_bounds(t,L)
            if bounds:
                lo,hi,_,d,e = bounds
                assert lo*(1-1e-10) <= rho <= hi*(1+1e-10)
                finite_bound_checks += 1
            out.append({"t":t,"degree":L,"rho_whole_span":rho,
                        "rho_same_parity":rhop,"rho_over_leading":rho*a/2,
                        "Hermite_trial_over_optimal":trial/rho,
                        "quadrature_relative_refinement_change":refinement,
                        "finite_bounds":None if bounds is None else list(bounds[:2])})
    assert finite_bound_checks >= 18
    RESULTS["OP2_OP3"] = {
        "whole_Gram_generalized_eigenproblems":len(out),
        "same_parity_subspace_eigenproblems":len(out),
        "independent_quadrature_refinements":len(out),
        "finite_t_degree_bounds_checked":finite_bound_checks,
        "max_relative_refinement_change":max_refinement,
        "max_relative_same_parity_difference":max_parity_error,
        "cases":out,
        "scope":"continuous one-dimensional true conditional source Gram; not a full physical cutoff or outer-law probability",
    }


def face_links(shape,x,d,e):
    xd,xe = list(x),list(x)
    xd[d]=(xd[d]+1)%shape[d]
    xe[e]=(xe[e]+1)%shape[e]
    return [(x,d),(tuple(xd),e),(tuple(xe),d),(x,e)]


def check_op4():
    shape=(4,4,4,4)
    beta=.15
    changes={((1,2,3,0),2):np.array([.009,-.007,.005]),
             ((2,1,0,3),3):np.array([-.006,.011,.004]),
             ((0,1,2,1),0):np.array([.01,.003,-.008]),
             ((3,2,1,2),1):np.array([-.005,-.006,.009])}
    face_data=[]
    for x in np.ndindex(shape):
        for d,e in PAIRS:
            links=face_links(shape,x,d,e)
            bp=sum(np.linalg.norm(changes.get(k,np.zeros(3))) for k in links)
            if bp:
                face_data.append((x,d,e,links,bp))
    B1=beta*sum(z[4] for z in face_data)
    B2=beta/2*sum(z[4]**2 for z in face_data)
    remainder=derivative_mean_error=holonomy_error=0.
    for _ in range(36):
        p,q=qunit(),qunit()
        for s in [1,-1]:
            derivatives=[]
            for h in E:
                pp,qq=qm(qm(h,p),qc(h)),qm(qm(h,q),qc(h))
                U=coherent_field(shape,pp,qq)
                V=U.copy()
                dU=np.zeros_like(U)
                for (x,d),a in changes.items():
                    V[x+(d,)]=qm(U[x+(d,)],qexp(a))
                    dU[x+(d,)]=qm(U[x+(d,)],np.r_[0,a])
                deriv=action_derivative(U,dU,s,beta)
                derivatives.append(deriv)
                rem=abs(action(V,s,beta)-action(U,s,beta)-deriv)
                remainder=max(remainder,rem)
                assert rem <= B2+3e-11
                holonomy_error=max(holonomy_error,float(np.max(np.abs(protected_holonomy(V)-qq))))
            derivative_mean_error=max(derivative_mean_error,abs(np.mean(derivatives)))
    assert derivative_mean_error < 3e-12 and holonomy_error < 3e-14

    # Independent integrated whole-source diagnostic. All action changes are
    # reconstructed from their actual affected original faces; unaffected faces
    # cancel exactly against the coherent full action.
    raw=qmc.Sobol(d=8,scramble=True,seed=2026120904).random_base2(10)
    gs=norm.ppf(raw)
    ps=gs[:,:4]/np.linalg.norm(gs[:,:4],axis=1,keepdims=True)
    qs=gs[:,4:]/np.linalg.norm(gs[:,4:],axis=1,keepdims=True)
    ps=np.concatenate([qm(qm(h,ps),qc(h)) for h in E])
    qs=np.concatenate([qm(qm(h,qs),qc(h)) for h in E])

    def batch_link(key,perturbed):
        x,d=key
        if d==2 and x[2]==shape[2]-1:
            base=ps
        elif d==3 and x[3]==shape[3]-1:
            base=qs
        else:
            base=np.broadcast_to(I,ps.shape)
        return qm(base,qexp(changes[key])) if perturbed and key in changes else base

    class_forms=[]
    x=qs[:,0]
    phi=np.stack([np.ones(len(x)),x,x*x,x*x*x],axis=1)
    lo,hi=math.exp(-B2),math.exp(B2+B1*B1/2)
    for s in [1,-1]:
        ds=np.zeros(len(x))
        for site,d,e,links,bp in face_data:
            z=[]
            for perturbed in [False,True]:
                fac=[batch_link(k,perturbed) for k in links]
                fac[2],fac[3]=qc(fac[2]),qc(fac[3])
                z.append(product(fac)[:,0])
            sign=s if (d,e)==(2,3) and site[2]==shape[2]-1 and site[3]==shape[3]-1 else 1
            ds += beta*sign*(z[1]-z[0])
        w=np.exp(s*beta*shape[0]*shape[1]*qcomm(ps,qs)[:,0])
        G0=phi.T@((w/len(w))[:,None]*phi)
        Gz=phi.T@((w*np.exp(ds)/len(w))[:,None]*phi)
        vals=eigh(Gz,G0,eigvals_only=True)
        assert np.min(vals)>=lo-2e-12 and np.max(vals)<=hi+2e-12
        class_forms.append({"class":s,"whole_source_relative_eigenvalues":vals.tolist()})
    RESULTS["OP4"]={"full_4d_perturbation_cases":36,"class_global_conjugation_cases":288,
                     "affected_original_faces":len(face_data),"B1":B1,"B2":B2,
                     "max_pointwise_score_remainder":remainder,
                     "max_first_derivative_conjugation_mean":derivative_mean_error,
                     "max_protected_spatial_holonomy_error":holonomy_error,
                     "conditional_group_symmetrized_quadrature_nodes":len(x),
                     "Loewner_lower":lo,"Loewner_upper":hi,"class_forms":class_forms,
                     "scope":"engineered retained shapes, actual original face action, no typical-exterior probability"}


def class_moments(t):
    n=max(300,int(32*math.sqrt(t))+1)
    u,w=roots_legendre(n)
    theta=math.pi/2*u
    w*=math.pi/2
    x=np.sin(theta)
    plus=-np.expm1(-2*t*(1-x*x))
    minus=np.exp(-2*t*x*x)*plus
    moments=[]
    for density in [plus,minus]:
        z=np.sum(w*density)
        moments.append([float(np.sum(w*density*x**j)/z) for j in [2,4]])
    return moments


def check_op5():
    out=[]
    maxerr=0.
    for t in [.01,.1,1,4,16,64,256,1024,4096,16384]:
        moments=class_moments(t)
        e0,e1,h=ive(0,t),ive(1,t),math.exp(-2*t)
        exact=[(1-e0-e1)/(2*(1-e0)),(e0-e1-h)/(2*(e0-h))]
        for j in range(2):
            maxerr=max(maxerr,abs(exact[j]-moments[j][0]))
        vp,vm=moments[0][0],moments[1][0]
        fp,fm=moments[0][1],moments[1][1]
        out.append({"t":t,"second_plus":vp,"second_minus":vm,
                    "fourth_plus":fp,"fourth_minus":fm,
                    "all_coupling_cost_interval_x":[(math.sqrt(vp)-math.sqrt(vm))**2,(math.sqrt(vp)+math.sqrt(vm))**2],
                    "all_coupling_cost_interval_x_squared":[(math.sqrt(fp)-math.sqrt(fm))**2,(math.sqrt(fp)+math.sqrt(fm))**2]})
    assert maxerr<1e-11
    assert abs(out[-1]["second_plus"]-.5)<.002
    assert abs(out[-1]["fourth_plus"]-.375)<.002
    assert abs(4*out[-1]["t"]*out[-1]["second_minus"]-1)<.001
    RESULTS["OP5"]={"continuous_class_moment_quadratures":40,
                    "max_exact_Bessel_second_moment_error":maxerr,"cases":out,
                    "U1_control":{"commutator":1,"normalized_class_root_laws":"identical Haar",
                                  "class_bias":"tanh(t)","optimal_spatial_source_displacement":0},
                    "scope":"normalized true conditional class root laws, original unequal class masses not replaced"}


def large_t_source_grams(t,L,nodes=96):
    """Numerical Gaussian-coordinate quadrature, no interval certificate.

    The analytic proof pays the tails in OP3. Here all Gaussian nodes are
    inside the actual integration interval; refinement tests the numerical
    regime. D0 uses a polynomial-exact Gauss--Chebyshev formula.
    """
    nc=max(32,2*L+2)
    x=np.cos((np.arange(nc)+.5)*math.pi/nc)
    phi=hermite_values(x,L,t)
    D0=(math.pi/nc)*(phi.T@phi)
    y,w=roots_hermite(nodes)
    xc=y/math.sqrt(2*t)
    assert np.max(np.abs(xc))<1
    weights=w/math.sqrt(2*t)/np.sqrt(1-xc*xc)
    phic=hermite_values(xc,L,t)
    central=phic.T@(weights[:,None]*phic)
    xp=np.sqrt(1-xc*xc)
    phip,phim=hermite_values(xp,L,t),hermite_values(-xp,L,t)
    endpoint=.5*(phip.T@(weights[:,None]*phip)+phim.T@(weights[:,None]*phim))
    h=math.exp(-2*t)
    N=central-h*D0
    D=D0+central-endpoint-h*D0
    return D,N,D0


def centered_eigenproblem(D,N,L):
    inds=np.arange(0,L,2)
    B=np.zeros((L+1,len(inds)))
    for k,j in enumerate(inds):
        B[j,k]=1
        B[L,k]=-D[j,0]/D[L,0]
    Dc,Nc=B.T@D@B,B.T@N@B
    rho=2/eigh(Dc,Nc,subset_by_index=[len(inds)-1,len(inds)-1],eigvals_only=True)[0]
    residual=float(np.max(np.abs(B.T@D[:,0])/np.sqrt(np.diag(Dc)*D[0,0])))
    v=-B[L,:]
    rankerr=float(np.max(np.abs(B.T@B-(np.eye(len(inds))+np.outer(v,v)))))
    trial=2*Nc[-1,-1]/Dc[-1,-1]
    return float(rho),residual,rankerr,float(trial)


def centered_finite_bounds(t,L):
    # The complete explicit constants of OP6.5, not fitted to numerical data.
    if not finite_bounds(t,L):
        return None
    J=L-2
    aJ=math.sqrt(math.pi)*math.factorial(2*J)*t**J*math.sqrt(2*t)/math.factorial(J)**3
    aL=math.sqrt(math.pi)*math.factorial(2*L)*t**L*math.sqrt(2*t)/math.factorial(L)**3
    d=math.sqrt(2*L+1)*math.expm1(L*L/(8*t))
    e=(2*L+1)*(math.sqrt(math.pi/(2*t))+math.exp(-2*t))
    k=math.sqrt(2*L+1)*(d+e*(1+d))
    if k>=1:
        return None
    R=(1+k)/(1-k)
    b0=L/(L-1)
    FL=(3*L-4)/(4*(L-1)**3)
    B=R*math.sqrt(2*L+1)
    tau=(d*(1+b0*R)+b0*(R-1))/math.sqrt(FL)
    if tau>=1:
        return None
    K=(1+d)**2*(1+B)**2
    h=(L/(2*t))**2
    q=L*(L-1)/(16*t*t)
    r2=((L+1)*math.log(3)+2*math.log(t))/t
    C=3**(L+1)*math.sqrt(t)/(2*math.sqrt(math.pi))
    uL=(1+d)**2*aL/(1-L/(2*t))
    nm=1-C*math.exp(-t)/t-math.exp(-2*t)*uL
    np_=(1-r2)**(-.5)+math.sqrt(math.pi)/(2*t**1.5)
    lead=2/(FL*aJ)
    lower=lead*nm/((1+e)*((1+tau)**2+(K/FL)*h/(1-h)))
    upper=lead*np_*(1+B*B*q)/((1-e)*(1-tau)**2)
    return lower,upper,tau


def check_op6():
    exact=0
    for L in range(2,102,2):
        J=L-2
        b=F(L,L-1)
        M=lambda j:F(math.comb(2*j,j),4**j)
        lhs=M(J)-2*b*M(J+1)+b*b*M(J+2)
        rhs=F(3*L-4,4*(L-1)**3)*M(J)
        assert lhs==rhs
        exact+=1
        # The auxiliary Wallis-type lower bound is used to control centering.
        mu=F(math.comb(L,L//2),2**L)
        assert mu*mu>=F(1,2*L+1)
        exact+=1
    out=[]
    max_residual=max_rankerr=max_refine=max_direct=0.
    bound_count=0
    for t in [512.,2048.,8192.,1e6,1e8,1e10]:
        for L in [2,4,6,8,10,12]:
            D,N,D0=large_t_source_grams(t,L)
            rho,resid,rankerr,trial=centered_eigenproblem(D,N,L)
            D2,N2,_=large_t_source_grams(t,L,nodes=192)
            r2,_,_,_=centered_eigenproblem(D2,N2,L)
            refine=abs(r2-rho)/rho
            assert refine<2e-9
            max_refine=max(max_refine,refine)
            max_residual=max(max_residual,resid)
            max_rankerr=max(max_rankerr,rankerr)
            assert resid<1e-12 and rankerr<1e-14 and trial>=rho*(1-1e-10)
            if t<=8192:
                _,_,Ddirect,Ndirect,_,_=source_grams(t,L)
                rd,_,_,_=centered_eigenproblem(Ddirect,Ndirect,L)
                diff=abs(rd-rho)/rho
                max_direct=max(max_direct,diff)
                assert diff<2e-9
            J=L-2
            c=math.sqrt(2)*math.factorial(J)**3/(math.sqrt(math.pi)*math.factorial(2*J))
            FL=(3*L-4)/(4*(L-1)**3)
            leading=(c/FL)*t**(-J-.5)
            bounds=centered_finite_bounds(t,L)
            if bounds:
                lo,hi,tau=bounds
                assert lo*(1-1e-8)<=rho<=hi*(1+1e-8)
                bound_count+=1
            out.append({"t":t,"even_degree":L,"centered_rho":rho,
                        "rho_over_centered_leading":rho/leading,
                        "centered_trial_over_optimal":trial/rho,
                        "normalized_actual_centering_residual":resid,
                        "quadrature_relative_refinement_change":refine,
                        "finite_OP6_bounds":None if bounds is None else list(bounds[:2])})
    assert bound_count>=10
    RESULTS["OP6"]={"exact_fraction_constraint_norm_checks":exact,
                    "whole_centered_neutral_Gram_eigenproblems":len(out),
                    "quadrature_refinements":len(out),
                    "independent_original_theta_quadratures":18,
                    "explicit_finite_OP6_bounds_checked":bound_count,
                    "max_normalized_actual_centering_residual":max_residual,
                    "max_rank_one_Gram_error":max_rankerr,
                    "max_relative_quadrature_refinement_change":max_refine,
                    "max_relative_original_theta_comparison":max_direct,
                    "cases":out,
                    "scope":"exact conditional D_t centering; no identification with full physical Perron centering"}


def main():
    for fn in [exact_polynomial_checks,check_op1,check_geometry_and_flip,check_op2_op3,check_op4,check_op5,check_op6]:
        print("RUN",fn.__name__,flush=True)
        fn()
        print("PASS",fn.__name__,flush=True)
    RESULTS["status"]="ALL_CHECKS_PASSED"
    (ROOT/"CHECKS.json").write_text(json.dumps(RESULTS,indent=2)+"\n")
    print(json.dumps({"status":RESULTS["status"],"checks_file":"CHECKS.json"}),flush=True)


if __name__=="__main__":
    main()
