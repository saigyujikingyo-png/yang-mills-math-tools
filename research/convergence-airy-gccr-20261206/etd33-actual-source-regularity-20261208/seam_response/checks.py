#!/usr/bin/env python3
"""ETD33 seam/source checks: actual face geometry, not Gibbs simulation.

Run from this directory: OPENBLAS_NUM_THREADS=1 python checks.py > checks.log
The mathematical proofs, rather than floating tests, justify asymptotic claims.
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path
import platform
import sys

import numpy as np
import scipy
from scipy.integrate import quad
import sympy as sp

SEED = 33081206
rng = np.random.default_rng(SEED)
ONE = np.array([1., 0., 0., 0.])
AXES = np.eye(3)
RESULTS = {}


def qmul(a, b):
    a, b = np.asarray(a), np.asarray(b)
    outshape = np.broadcast_shapes(a.shape, b.shape)
    out = np.empty(outshape)
    out[..., 0] = a[..., 0]*b[..., 0] - np.sum(a[..., 1:]*b[..., 1:], axis=-1)
    out[..., 1:] = (a[..., 0, None]*b[..., 1:] +
                   b[..., 0, None]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:]))
    return out


def qconj(a):
    out = np.array(a, copy=True)
    out[..., 1:] *= -1
    return out


def qexp(v):
    v = np.asarray(v)
    t = np.linalg.norm(v, axis=-1)
    return np.concatenate((np.cos(t)[..., None],
                           np.sinc(t/np.pi)[..., None]*v), axis=-1)


def qrand(shape=()):
    q = rng.normal(size=shape+(4,))
    return q/np.linalg.norm(q, axis=-1, keepdims=True)


def adjoint(q):
    return np.column_stack([qmul(qmul(q, np.r_[0., n]), qconj(q))[1:]
                            for n in AXES])


def product(chain):
    out = ONE.copy()
    for u in chain:
        out = qmul(out, u)
    return out


class Lattice:
    def __init__(self, n):
        self.n = n
        self.coords = np.array(list(itertools.product(range(n), repeat=4)))
        self.v = n**4
        self.index = {tuple(c): i for i, c in enumerate(self.coords)}
        self.faces = []
        self.face_meta = []
        for x in self.coords:
            a = self.index[tuple(x)]
            for mu in range(4):
                for nu in range(mu+1, 4):
                    xm = x.copy(); xm[mu] = (xm[mu]+1) % n
                    xn = x.copy(); xn[nu] = (xn[nu]+1) % n
                    self.faces.append((4*a+mu, 4*self.index[tuple(xm)]+nu,
                                       4*self.index[tuple(xn)]+mu, 4*a+nu))
                    self.face_meta.append((tuple(x), mu, nu))
        self.faces = np.asarray(self.faces, dtype=int)

    def traces(self, links, signs=None):
        f = self.faces
        words = qmul(qmul(qmul(links[f[:, 0]], links[f[:, 1]]),
                           qconj(links[f[:, 2]])), qconj(links[f[:, 3]]))
        return words[:, 0] if signs is None else signs*words[:, 0]

    def path(self, direction, start, length):
        x = list(start)
        out = []
        for _ in range(length):
            out.append(4*self.index[tuple(x)]+direction)
            x[direction] = (x[direction]+1) % self.n
        return np.asarray(out)


def check_flat_toron_action():
    maxerr, cases, face_count = 0., 0, 0
    for n in (4, 6, 8):
        lat = Lattice(n)
        links0 = np.tile(ONE, (4*lat.v, 1))
        for ix, x in enumerate(lat.coords):
            if x[0] == n-1:
                links0[4*ix] = np.array([0., 1., 0., 0.])
            if x[3] == n-1:
                links0[4*ix+3] = np.array([0., 0., 1., 0.])
        signs = np.array([-1 if mu == 0 and nu == 3 and x[0] == n-1
                          and x[3] == n-1 else 1
                          for x, mu, nu in lat.face_meta])
        for axis, twist_axes in ((0, (2,)), (1, (0,)), (2, (0, 2))):
            for _ in range(4):
                phi = rng.uniform(-np.pi, np.pi, (n, n, n))
                links = links0.copy()
                for ix, x in enumerate(lat.coords):
                    if x[2] == n-1:
                        links[4*ix+2] = qexp(phi[x[0], x[1], x[3]]*AXES[axis])
                exact = np.sum(lat.traces(links, signs))
                reduced = 6*lat.v - 3*n**3
                for y in itertools.product(range(n), repeat=3):
                    for d in range(3):
                        z = list(y); z[d] = (z[d]+1) % n
                        s = -1 if d in twist_axes and y[d] == n-1 else 1
                        reduced += math.cos(phi[y]-s*phi[tuple(z)])
                err = abs(exact-reduced)
                maxerr = max(maxerr, err)
                cases += 1; face_count += len(lat.faces)
                assert err < 1e-9, (n, axis, err)
        assert np.max(np.abs(lat.traces(links0, signs)-1)) == 0
    fixed = np.vstack((adjoint(np.array([0., 1., 0., 0.]))-np.eye(3),
                       adjoint(np.array([0., 0., 1., 0.]))-np.eye(3)))
    assert sp.Matrix(fixed.astype(int)).rank() == 3
    RESULTS['actual_flat_toron'] = dict(cases=cases, original_faces=face_count,
                                        max_action_error=maxerr,
                                        common_infinitesimal_stabilizer_dimension=0)


def check_face_profile():
    max_jet, max_fd, min_slack = 0., 0., float('inf')
    cases = 2000
    eps = 1e-4
    for _ in range(cases):
        x, a, z, b = qrand((4,))
        u = qmul(qmul(qmul(x, a), qconj(z)), qconj(b))
        u *= rng.choice((-1, 1))
        oy, oz = adjoint(qrand()), adjoint(qrand())
        wy, wz = rng.uniform(0., 2., 2)
        aa = wy*oy
        bb = wz*adjoint(b)@oz
        d = 3-np.trace(oy.T@adjoint(b)@oz)
        deficit = 1-u[0]
        bound = 3*(wy-wz)**2 + 2*wy*wz*d + 4*wy*wz*math.sqrt(max(0., 3*d*deficit))
        hessian_sum = 0.
        for j in range(3):
            av, bv = aa[:, j], bb[:, j]
            formula = np.dot(av-bv, av-bv)*u[0] + 2*np.dot(np.cross(av, bv), u[1:])
            jet = (np.dot(av, av)+np.dot(bv, bv))*u[0] + \
                2*qmul(np.r_[0., bv], qmul(np.r_[0., av], u))[0]
            def value(t):
                return qmul(qmul(qexp(-t*bv), qexp(t*av)), u)[0]
            fd = -(value(eps)-2*u[0]+value(-eps))/eps**2
            max_jet = max(max_jet, abs(formula-jet))
            max_fd = max(max_fd, abs(formula-fd))
            hessian_sum += formula
        min_slack = min(min_slack, bound-hessian_sum)
        assert bound+1e-11 >= hessian_sum
    assert max_jet < 5e-14 and max_fd < 2e-6
    RESULTS['face_profile'] = dict(cases=cases, axis_second_derivatives=3*cases,
                                   max_exact_jet_error=max_jet,
                                   max_finite_difference_error=max_fd,
                                   minimum_bound_slack=min_slack)


def check_tree_frames():
    n, d = 4, 3
    vertices = list(itertools.product(range(n), repeat=d))
    edges, b = {}, {}
    for y in vertices:
        for k in range(d):
            z = list(y); z[k] = (z[k]+1) % n
            edges[(y, k)] = tuple(z)
            b[(y, k)] = qrand()
    root = (0,)*d
    frames, tree = {root: np.eye(3)}, []
    for z in sorted(vertices, key=sum):
        if z == root:
            continue
        k = next(k for k in range(d) if z[k] > 0)
        y = list(z); y[k] -= 1; y = tuple(y)
        frames[z] = adjoint(b[(y, k)]).T@frames[y]
        tree.append((y, k))
    max_tree = max(abs(3-np.trace(frames[y].T@adjoint(b[(y, k)])@frames[edges[(y,k)]]))
                   for y, k in tree)
    gauges = {y: qrand() for y in vertices}
    max_gauge = 0.
    for y, k in edges:
        z = edges[(y, k)]
        bp = qmul(qmul(gauges[y], b[(y, k)]), qconj(gauges[z]))
        old = frames[y].T@adjoint(b[(y, k)])@frames[z]
        new = (adjoint(gauges[y])@frames[y]).T@adjoint(bp)@(adjoint(gauges[z])@frames[z])
        max_gauge = max(max_gauge, np.max(np.abs(old-new)))
    assert max_tree < 1e-13 and max_gauge < 1e-13
    RESULTS['tree_frame_geometry'] = dict(vertices=len(vertices), edges=len(edges),
                                          tree_edges=len(tree), max_tree_deficit=max_tree,
                                          max_gauge_covariance_error=max_gauge)


def signed_laplacian(n, theta):
    d = len(theta)
    vertices = list(itertools.product(range(n), repeat=d))
    index = {y: j for j, y in enumerate(vertices)}
    L = np.zeros((n**d, n**d), dtype=int)
    for y in vertices:
        for k in range(d):
            z = list(y); z[k] = (z[k]+1) % n; z = tuple(z)
            s = -1 if theta[k] and y[k] == n-1 else 1
            i, j = index[y], index[z]
            L[i, i] += 1; L[j, j] += 1
            L[i, j] -= s; L[j, i] -= s
    return L


def fourier_green(n, theta):
    d = len(theta)
    den = np.zeros((n,)*d)
    for k, twist in enumerate(theta):
        view = [1]*d; view[k] = n
        den += (4*np.sin(np.pi*(np.arange(n)+twist)/n)**2).reshape(view)
    return np.mean(1/den)


def check_capacity():
    exact = []
    max_error = 0.
    for theta in ((.5,), (.5,.5), (.5,0.,.5)):
        L = signed_laplacian(4, theta)
        ls = sp.Matrix(L)
        g = ls.inv()[0, 0]
        cap = 1/g
        root = np.zeros(len(L)); root[0] = 1
        sol = np.linalg.solve(L, root)
        profile = sol/sol[0]
        schur = L[0, 0]-L[0, 1:]@np.linalg.solve(L[1:, 1:], L[1:, 0])
        err = max(abs(float(g)-fourier_green(4, theta)),
                  abs(float(cap)-schur), abs(profile@L@profile-float(cap)))
        max_error = max(max_error, err)
        assert err < 1e-12
        exact.append(dict(d=len(theta), n=4, theta=theta, green=str(g), capacity=str(cap)))
    table = []
    for n in (4, 8, 16, 32, 64, 128):
        g1 = fourier_green(n, (.5,))
        g2 = fourier_green(n, (.5,.5))
        g3 = fourier_green(n, (.5,0.,.5))
        assert abs(g1-n/4) < 1e-10
        table.append(dict(n=n, cap_d1=1/g1, cap_d2=1/g2, cap_d3=1/g3,
                          green_d2_log_offset=g2-np.log(n)/(2*np.pi)))
    RESULTS['tangent_capacity'] = dict(exact_rational_cases=exact,
                                       max_schur_fourier_energy_error=max_error,
                                       scaling_diagnostic=table,
                                       scope='Gaussian tangent only; not nonlinear Wilson integration')


def path_flow(chain, axis, weights, t, reverse=False):
    out = chain.copy()
    order = list(range(len(out)))
    if reverse:
        order.reverse()
    for e in order:
        pref = product(out[:e])
        generator = qmul(qmul(qconj(pref), np.r_[0., axis]), pref)[1:]
        out[e] = qmul(qexp(t*weights[e]*generator), out[e])
    return out


def check_path_ward_geometry():
    max_flow, max_commute = 0., 0.
    for L in (4, 7, 12):
        for _ in range(20):
            chain = qrand((L,))
            weights = rng.uniform(-.1, 1., L); weights /= sum(weights)
            axis = AXES[rng.integers(3)]
            t = rng.uniform(-1., 1.)
            a = path_flow(chain, axis, weights, t)
            b = path_flow(chain, axis, weights, t, reverse=True)
            target = qmul(qexp(t*axis), product(chain))
            max_flow = max(max_flow, np.max(np.abs(product(a)-target)))
            max_commute = max(max_commute, np.max(np.abs(a-b)))
    assert max_flow < 2e-13 and max_commute < 2e-13
    lat = Lattice(4)
    max_second = 0.
    incident_checked = 0
    for trial in range(20):
        links = qrand((4*lat.v,))
        mu = trial % 4
        path = lat.path(mu, tuple(rng.integers(4, size=4)), 4)
        counts = np.sum(np.isin(lat.faces, path), axis=1)
        assert np.max(counts) == 1
        incident_checked += len(counts)
        signs = rng.choice((-1, 1), len(lat.faces))
        W = lat.traces(links, signs)
        weights = rng.uniform(-.1, 1., 4); weights /= sum(weights)
        target = 3*sum(weights[e]**2*np.sum(W[np.any(lat.faces == edge, axis=1)])
                       for e, edge in enumerate(path))
        eps = 2e-4
        second = 0.
        for axis in AXES:
            up, um = links.copy(), links.copy()
            up[path] = path_flow(links[path], axis, weights, eps)
            um[path] = path_flow(links[path], axis, weights, -eps)
            second -= (np.sum(lat.traces(up, signs))-2*np.sum(W)
                       +np.sum(lat.traces(um, signs)))/eps**2
        max_second = max(max_second, abs(second-target))
    assert max_second < 2e-5
    RESULTS['transported_path_ward'] = dict(exact_flow_cases=60, full_action_cases=20,
                                           original_face_incidence_checks=incident_checked,
                                           max_holonomy_flow_error=max_flow,
                                           max_same_axis_commutation_error=max_commute,
                                           max_full_action_second_difference_error=max_second)


def one_link_integrals(t, c, complex_source=False):
    cc = 1j*c if complex_source else c
    def h(x):
        return 1+cc*x
    def measure(theta):
        return 2/np.pi*np.sin(theta)**2*np.exp(t*(np.cos(theta)-1))
    def integ(fn):
        return quad(lambda th: measure(th)*fn(np.cos(th)), 0., np.pi,
                    epsabs=2e-12, epsrel=2e-12, limit=200)[0]
    z = integ(lambda x: abs(h(x))**2)
    d = integ(lambda x: abs(cc)**2*(1-x*x))/z
    g = 3*t*integ(lambda x: x*abs(h(x))**2)/z
    ward = integ(lambda x: (1-x*x)*(t*t*abs(h(x))**2
                                    +2*t*np.real(np.conjugate(h(x))*cc)))/z
    fisher = integ(lambda x: abs(h(x))**2*(1-x*x)*
                   (t+2*np.real(np.conjugate(h(x))*cc)/abs(h(x))**2)**2)/z
    ent = integ(lambda x: abs(h(x))**2*(t*(x-1)+np.log(abs(h(x))**2)-np.log(z)))/z
    return dict(t=t,c=c,complex_source=complex_source,scaled_z=z,D=d,G=g,
                ward=ward,I=fisher,entropy=ent,
                upper=(np.sqrt(3*t+d)+np.sqrt(d))**2)


def check_continuous_source_ward():
    cases, maxward, minslack, minlsi = [], 0., float('inf'), float('inf')
    for t, c, complex_source in itertools.product((0.,.05,.5,3.,20.,100.),
                                                  (0.,.2,.75),(False,True)):
        a = one_link_integrals(t,c,complex_source)
        maxward = max(maxward, abs(a['G']-a['ward']))
        minslack = min(minslack, a['upper']-a['I'])
        minlsi = min(minlsi, a['I']/6-a['entropy'])
        assert abs(a['G']-a['ward']) < 1e-9
        assert a['I'] <= a['upper']+1e-10
        assert a['entropy'] <= a['I']/6+1e-10
        cases.append(a)
    # Two actual positive one-link conditional kernels, retaining their scalars.
    aa, bb = one_link_integrals(2.,.2), one_link_integrals(7.,.6)
    masses = np.array([.3*np.exp(aa['t'])*aa['scaled_z'],
                       .7*np.exp(bb['t'])*bb['scaled_z']])
    p = masses/sum(masses)
    average_I = p[0]*aa['I']+p[1]*bb['I']
    def haar(th): return 2/np.pi*np.sin(th)**2
    def density(a, x):
        return np.exp(a['t']*(x-1))*(1+a['c']*x)**2/a['scaled_z']
    def mi_integrand(th):
        f = np.array([density(aa,np.cos(th)),density(bb,np.cos(th))])
        return haar(th)*np.sum(p*f*np.log(f/(p@f)))
    mi = quad(mi_integrand,0.,np.pi,epsabs=1e-12,epsrel=1e-12)[0]
    ent_to_haar = p[0]*aa['entropy']+p[1]*bb['entropy']
    assert 0 <= mi <= ent_to_haar+1e-12 <= average_I/6+1e-12
    RESULTS['continuous_su2_source_ward'] = dict(cases=len(cases), max_ward_error=maxward,
                                                minimum_fisher_slack=minslack,
                                                minimum_log_sobolev_slack=minlsi,
                                                quadrature=cases,
                                                two_label=dict(probabilities=p.tolist(),
                                                               original_bias=float(p[0]-p[1]),
                                                               mutual_information=mi,
                                                               entropy_to_haar=ent_to_haar,
                                                               I=average_I),
                                                scope='One-link conditional Haar quadrature; not 4D Gibbs')


def check_skeleton_and_source_pullback():
    lat = Lattice(8)
    ell = 4
    mesh = range(0,8,ell)
    paths = [lat.path(mu,x,ell) for x in itertools.product(mesh,repeat=4)
             for mu in range(4)]
    assert len(paths) == 4*(8//ell)**4
    owner = np.full(4*lat.v,-1)
    for j,path in enumerate(paths):
        assert np.all(owner[path] == -1)
        owner[path] = j
    for face in lat.faces:
        tags = owner[face]; tags=tags[tags>=0]
        assert len(set(tags)) == len(tags)
    max_energy_error, max_transport_error = 0., 0.
    eps = 1e-5
    def phi(h):
        return 1+.2*h[0][0]+.13j*qmul(h[0],h[1])[0]
    for _ in range(20):
        chains = [qrand((4,)), qrand((7,))]
        hh = [product(c) for c in chains]
        for j, chain in enumerate(chains):
            coarse_energy, fine_energy = 0., 0.
            for axis in AXES:
                hp, hm = hh.copy(), hh.copy()
                hp[j], hm[j] = qmul(qexp(eps*axis),hh[j]),qmul(qexp(-eps*axis),hh[j])
                coarse = (phi(hp)-phi(hm))/(2*eps)
                coarse_energy += abs(coarse)**2
                hp[j] = product(path_flow(chain,axis,np.ones(len(chain))/len(chain),eps))
                hm[j] = product(path_flow(chain,axis,np.ones(len(chain))/len(chain),-eps))
                transported = (phi(hp)-phi(hm))/(2*eps)
                max_transport_error=max(max_transport_error,abs(transported-coarse))
                for e in range(len(chain)):
                    cp, cm = chain.copy(),chain.copy()
                    cp[e],cm[e] = qmul(qexp(eps*axis),chain[e]),qmul(qexp(-eps*axis),chain[e])
                    hp[j],hm[j] = product(cp),product(cm)
                    fine_energy += abs((phi(hp)-phi(hm))/(2*eps))**2
            max_energy_error=max(max_energy_error,abs(fine_energy-len(chain)*coarse_energy))
    assert max_energy_error < 2e-9 and max_transport_error < 2e-10
    RESULTS['growing_skeleton'] = dict(n=8,ell=ell,paths=len(paths),
                                     distinct_fine_links=int(np.sum(owner>=0)),
                                     original_face_incidence_checks=len(lat.faces),
                                     pullback_cases=40,
                                     max_source_energy_pullback_error=max_energy_error,
                                     max_transported_source_derivative_error=max_transport_error,
                                     uniform_B_over_beta=72*8**4/ell**5)


def main():
    for fn in (check_flat_toron_action,check_face_profile,check_tree_frames,check_capacity,
               check_path_ward_geometry,check_continuous_source_ward,
               check_skeleton_and_source_pullback):
        fn()
        print('PASS', fn.__name__, flush=True)
    RESULTS['metadata'] = dict(seed=SEED,python=sys.version.split()[0],
                              numpy=np.__version__,scipy=scipy.__version__,sympy=sp.__version__,
                              platform=platform.platform(),
                              scope='Deterministic/continuous finite checks; no Gibbs, interval or Lean certificate')
    target=Path(__file__).with_name('CHECKS.json')
    target.write_text(json.dumps(RESULTS,indent=2)+'\n')
    for key,value in RESULTS.items():
        if key == 'continuous_su2_source_ward':
            value={k:v for k,v in value.items() if k!='quadrature'}
        print(key, json.dumps(value,sort_keys=True))
    print('ALL CHECKS PASS')


if __name__ == '__main__':
    main()
