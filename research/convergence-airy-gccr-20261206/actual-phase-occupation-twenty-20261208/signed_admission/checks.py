#!/usr/bin/env python3
"""Exact incidence plus floating continuous checks; no Wilson Gibbs samples."""
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ive, logsumexp

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(2026120817)


def qmul(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def qinv(a):
    return a*np.array([1., -1., -1., -1.])


def qprod(qs):
    out = np.array([1., 0., 0., 0.])
    for q in qs:
        out = qmul(out, q)
    return out


def unit(shape):
    z = RNG.normal(size=shape+(4,))
    return z/np.linalg.norm(z, axis=-1, keepdims=True)


def shifted(x, d, n):
    y = list(x)
    y[d] = (y[d]+1) % n[d]
    return tuple(y)


def faces(n):
    for x in itertools.product(*(range(a) for a in n)):
        for i in range(4):
            for j in range(i+1, 4):
                edges = ((x, i), (shifted(x, i, n), j),
                         (shifted(x, j, n), i), (x, j))
                yield x, i, j, edges


def private(n):
    return {((x0, x1, n[2]-1,
              n[3]-1 if (x0+x1) % 2 == 0 else 0), 2)
            for x0 in range(n[0]) for x1 in range(n[1])}


def phi(h):
    h = np.asarray(h, dtype=float)
    small = h < 1.e-4
    out = np.empty_like(h)
    h2 = h[small]**2
    out[small] = np.log1p(h2/8+h2*h2/192+h2*h2*h2/9216)
    x = h[~small]
    out[~small] = x+np.log(2*ive(1, x)/x)
    return out


def geometry_checks():
    total_faces = 0
    stars = 0
    rows = []
    for n in [(4,4,4,4), (4,6,5,7), (6,4,6,5), (6,6,4,4)]:
        p = private(n)
        incidence = {e: 0 for e in p}
        target = touched = 0
        for x, i, j, edges in faces(n):
            hit = p.intersection(edges)
            assert len(hit) <= 1
            istarget = i == 2 and j == 3 and x[2] == n[2]-1 and x[3] == n[3]-1
            if istarget:
                target += 1
                assert len(hit) == 1
            if hit:
                e = next(iter(hit))
                incidence[e] += 1
                touched += 1
            total_faces += 1
        assert all(x == 6 for x in incidence.values())
        assert target == len(p) == n[0]*n[1]
        assert touched == 6*len(p)
        stars += len(p)
        rows.append(dict(periods=n, private=len(p), target=target,
                         incident_faces=touched))
    return dict(exact_face_incidence_checks=total_faces,
                exact_stars=stars, geometries=rows)


def action_checks():
    # Recover the quaternion coefficient by evaluating the four basis
    # private links in the actual ordered Wilson face product. Thus signs
    # and inverse-link conventions are not copied from a staple formula.
    n = (4,4,4,4)
    ps = private(n)
    links = {(x,d): q for (x,d),q in zip(
        ((x,d) for x in itertools.product(*(range(a) for a in n)) for d in range(4)),
        unit((4*math.prod(n),)))}
    fs = list(faces(n))
    axis_pairs = list(itertools.combinations(range(4), 2))
    max_error = 0.
    decompositions = 0
    for trial in range(12):
        k = RNG.integers(0,2,size=6)
        k[5] = 0
        beta = float(np.exp(RNG.uniform(-2,3)))
        for s in [-1, 1]:
            fields = {e: np.zeros(4) for e in ps}
            outside = whole = 0.
            for x,i,j,edges in fs:
                sign = 1
                idx = axis_pairs.index((i,j))
                if x[i] == n[i]-1 and x[j] == n[j]-1:
                    sign *= (-1)**int(k[idx])
                    if (i,j) == (2,3):
                        sign *= s
                def value(replace=None):
                    qs = [replace[1] if replace and e == replace[0] else links[e]
                          for e in edges]
                    qs[2] = qinv(qs[2]); qs[3] = qinv(qs[3])
                    return beta*sign*qprod(qs)[0]
                z = value()
                whole += z
                hit = ps.intersection(edges)
                if not hit:
                    outside += z
                else:
                    e = next(iter(hit))
                    fields[e] += [value((e, b)) for b in np.eye(4)]
            rebuilt = outside+sum(links[e]@h for e,h in fields.items())
            max_error = max(max_error, abs(whole-rebuilt))
            decompositions += 1
    assert max_error < 2.e-10
    return dict(floating_actual_action_decompositions=decompositions,
                max_absolute_error=max_error)


def score_checks():
    count = 0
    max_violation = 0.
    min_norm_slack = float('inf')
    min_score_slack = float('inf')
    # Generic, coherent, antipodal and weak-field cases. All are
    # deterministic diagnostic configurations or Haar reference draws.
    for trial in range(6000):
        u = unit(())
        if trial % 3 == 0:
            vs = unit((6,))
        elif trial % 3 == 1:
            scale = np.exp(RNG.uniform(-12, 0))
            vs = u+scale*RNG.normal(size=(6,4))
            vs /= np.linalg.norm(vs,axis=1,keepdims=True)
        else:
            vs = np.vstack([u]*5+[-u])
        beta = np.exp(RNG.uniform(-12, 12))
        B, t = vs[:5].sum(axis=0), vs[5]
        D = 5-B@t
        hp, hm = np.linalg.norm(B+t), np.linalg.norm(B-t)
        norm_slack = hp-hm-2+D
        E = float(np.sum(1-vs@u))
        ell = float((phi(np.array(beta*hp))-phi(np.array(beta*hm)))/2)
        rhs = beta-3*beta*E-0.75*math.log(2)
        min_norm_slack = min(min_norm_slack, norm_slack)
        min_score_slack = min(min_score_slack, ell-rhs)
        max_violation = max(max_violation, abs(ell)-beta)
        assert norm_slack >= -2.e-12
        assert ell-rhs >= -2.e-7
        assert abs(ell) <= beta+2.e-7
        count += 1
    h = np.geomspace(1.e-9, 1.e8, 4000)
    ratio = ive(2,h)/ive(1,h)
    assert np.all(ratio >= 1-1.5/h-2.e-15)
    return dict(floating_score_configurations=count,
                bessel_ratio_points=len(h),
                minimum_norm_slack=min_norm_slack,
                minimum_score_slack=min_score_slack,
                largest_lipschitz_excess=max_violation)


def quadrature_checks():
    errs = []
    for h in [0., 1.e-6, .01, .1, .3, 1., 2., 5., 10., 20., 40., 80.]:
        # Scaled integral has a harmless positive integrand at large h.
        val = quad(lambda t: (2/math.pi)*math.sin(t)**2*
                   math.exp(h*(math.cos(t)-1)), 0, math.pi,
                   epsabs=1.e-13, epsrel=1.e-13)[0]
        exact = math.exp(float(phi(np.array(h)))-h)
        errs.append(abs(val-exact))
    assert max(errs) < 2.e-13
    return dict(continuous_haar_quadratures=len(errs), max_scaled_error=max(errs))


def posterior_checks():
    # Finite positive laws test normalization/overlap identities only;
    # they are explicitly not substituted for the interacting Wilson law.
    max_error = 0.
    for _ in range(240):
        L = RNG.uniform(-15, 15, size=17)
        base = RNG.normal(size=17)
        w = np.exp(np.vstack([base+L,base-L])-logsumexp(np.r_[base+L,base-L]))
        marginal = w.sum(axis=0)
        reverse = w[::-1]
        KL = float(np.sum(w*np.log(w/reverse)))
        rhs = float(2*np.sum((w[0]-w[1])*L))
        harmonic = float(np.sum(2*w*reverse/(w+reverse)))
        h_rhs = float(np.sum(marginal/np.cosh(L)**2))
        common = float(np.minimum(w,reverse).sum())
        c_rhs = float(np.sum(marginal*(1-abs(np.tanh(L)))))
        b = float(w[0].sum()-w[1].sum())
        b_rhs = float(marginal@np.tanh(L))
        max_error = max(max_error, abs(KL-rhs),abs(harmonic-h_rhs),
                        abs(common-c_rhs),abs(b-b_rhs))
    assert max_error < 1.e-12
    return dict(finite_positive_law_diagnostics=240,
                max_identity_error=max_error)


def ribbon_checks():
    n = (4,4,4,4)
    ps = private(n)
    x = (0,0,n[2]-1,n[3]-1)
    e = (x,2)
    lookup = {(y,i,j): edges for y,i,j,edges in faces(n)}
    ft, f0 = lookup[(x,2,3)], lookup[(x,0,2)]
    boundary = set(ft).symmetric_difference(f0)
    assert ft[0] == e and e in f0
    assert len(boundary) == 6 and not boundary.intersection(ps)
    # The pivot lies in no canonical stack, in all 64 label sectors.
    sector_checks = 0
    for label in itertools.product([0,1],repeat=6):
        mark = label[1] if x[0] == n[0]-1 and x[2] == n[2]-1 else 0
        assert mark == 0
        sector_checks += 1
    vertex = x
    remaining = set(boundary)
    path = []
    while remaining:
        choices = []
        for edge in remaining:
            a,d = edge
            b = shifted(a,d,n)
            if a == vertex:
                choices.append((edge,1,b))
            if b == vertex:
                choices.append((edge,-1,a))
        edge,orient,newvertex = sorted(choices)[0]
        path.append((edge,orient))
        remaining.remove(edge)
        vertex = newvertex
    assert vertex == x
    relevant = set(ft).union(f0)
    vertices = set(a for a,d in relevant).union(shifted(a,d,n) for a,d in relevant)
    max_error = 0.
    minimum_slack = float('inf')
    for trial in range(360):
        links = dict(zip(sorted(relevant),unit((len(relevant),))))
        def staple(edges, current):
            def f(q):
                qs = [q if edge == e else current[edge] for edge in edges]
                qs[2] = qinv(qs[2]); qs[3] = qinv(qs[3])
                return qprod(qs)[0]
            return np.array([f(q) for q in np.eye(4)])
        vt,v0 = staple(ft,links),staple(f0,links)
        G = float(vt@v0)
        perimeter = qprod([links[a] if o == 1 else qinv(links[a]) for a,o in path])[0]
        max_error = max(max_error,abs(G-perimeter))
        for s in [-1,1]:
            dt,d0 = 1-s*links[e]@vt,1-links[e]@v0
            slack = 2*(dt+d0)-(1-s*G)
            assert slack >= -3.e-14
            minimum_slack = min(minimum_slack,slack)
        gauges = dict(zip(sorted(vertices),unit((len(vertices),))))
        transformed = {a:qprod([gauges[a[0]],links[a],qinv(gauges[shifted(a[0],a[1],n)])])
                       for a in relevant}
        Gg = staple(ft,transformed)@staple(f0,transformed)
        max_error = max(max_error,abs(G-Gg))
        flipped = dict(links)
        flipped[next(iter(boundary))] *= -1
        Gf = staple(ft,flipped)@staple(f0,flipped)
        max_error = max(max_error,abs(G+Gf))
    assert max_error < 1.e-12
    # An exact degree-two Haar cubature: the eight signed coordinate
    # quaternions integrate all quadratic monomials exactly.
    basis = [tuple(s if i == j else 0 for i in range(4))
             for j in range(4) for s in [-1,1]]
    coefficient = Fraction(0)
    for u in basis:
        for v in basis:
            reuv = u[0]*v[0]-sum(u[i]*v[i] for i in range(1,4))
            coefficient += Fraction(u[0]*v[0]*reuv,64)
    assert coefficient == Fraction(1,16)
    return dict(exact_twist_independence_checks=sector_checks,
                exact_boundary_links=len(boundary),
                floating_ribbon_configurations=360,
                pointwise_true_sign_checks=720,
                max_trace_gauge_center_error=max_error,
                minimum_energy_slack=minimum_slack,
                exact_beta_squared_coefficient=str(coefficient))


def matrix_fiber_checks():
    max_error = 0.
    for _ in range(400):
        # All four class/loop-center states have positive weights.
        p = RNG.random((2,2)); p /= p.sum()
        s = np.array([1.,-1.])[:,None]
        X = np.array([1.,-1.])[None,:]
        g0 = RNG.uniform(.1,1.)*RNG.choice([-1,1])
        b,c,d = float(np.sum(p*s)),float(np.sum(p*X)),float(np.sum(p*s*X))
        C = np.array([[1,g0*c],[g0*c,g0*g0]])
        D = np.array([[b,g0*d],[g0*d,b*g0*g0]])
        N = D-b*C
        expected = np.array([[0,g0*(d-b*c)],[g0*(d-b*c),0]])
        vals,vecs = np.linalg.eigh(C)
        inverse = (vecs/np.sqrt(vals))@vecs.T
        actual_eigs = np.linalg.eigvalsh(inverse@D@inverse)
        wanted = np.sort([(b+d)/(1+c),(b-d)/(1-c)])
        norm = max(abs(np.linalg.eigvalsh(inverse@N@inverse)))
        max_error = max(max_error,float(np.max(abs(actual_eigs-wanted))),
                        float(np.max(abs(N-expected))))
        assert abs(N[0,1]) <= norm+1.e-12
        assert norm <= 1+abs(b)+1.e-12
    assert max_error < 1.e-11
    return dict(floating_positive_center_fibers=400,max_matrix_error=max_error)


def binary_current_checks():
    # A literal cubic patch has 12 links and 6 Wilson face incidence
    # vectors. This checks the complete finite center sum exactly, with
    # signed rational high-temperature factors and a nontrivial k mask.
    verts = list(itertools.product([0,1],repeat=3))
    edges = [(x,d) for x in verts for d in range(3) if x[d] == 0]
    edge_index = {e:i for i,e in enumerate(edges)}
    masks = []
    for i,j in itertools.combinations(range(3),2):
        for remaining in [0,1]:
            x = [0,0,0]
            x[next(k for k in range(3) if k not in (i,j))] = remaining
            y,z = list(x),list(x); y[i]=1; z[j]=1
            es = [(tuple(x),i),(tuple(y),j),(tuple(z),i),(tuple(x),j)]
            masks.append(sum(1 << edge_index[e] for e in es))
    tmask = 1
    kmask = 0b101100
    numerators = [1,-2,3,-1,2,-3]
    denominator = 5**6
    cases = [(0,0,0),(0,0,1),(masks[0]^masks[2],0,1),
             (masks[0]^masks[2],1,1),(masks[3],0,0),(masks[5],1,0)]
    checks = 0
    for Amask,r,j in cases:
        direct = 0
        for centers in range(1 << len(edges)):
            source_center = -1 if (centers & Amask).bit_count()%2 else 1
            for target_bit in [0,1]:
                source = source_center*((-1)**(target_bit*(r+j)))
                w = 1
                for p,mask in enumerate(masks):
                    parity = (centers & mask).bit_count()%2
                    parity ^= ((kmask>>p)&1) ^ (target_bit*((tmask>>p)&1))
                    w *= 5+numerators[p]*((-1)**parity)
                direct += source*w
        direct = Fraction(direct, denominator*(1 << (len(edges)+1)))
        expansion = Fraction(0)
        for F in range(1 << len(masks)):
            boundary = 0; coeff = Fraction(1)
            for p,mask in enumerate(masks):
                if (F>>p)&1:
                    boundary ^= mask
                    coeff *= Fraction(numerators[p],5)
            if boundary != Amask or ((F&tmask).bit_count()%2) != ((r+j)%2):
                continue
            expansion += coeff*((-1)**((F&kmask).bit_count()%2))
        assert direct == expansion
        checks += 1
    # Coordinate (2,3) torus of a genuine 4^4 geometry, enumerating all
    # 2^16 surfaces in that plane. Its nonzero closed surface has area16.
    side = 4
    edge_ids = {(i,j,d):n for n,(i,j,d) in enumerate(
        (i,j,d) for i in range(side) for j in range(side) for d in range(2))}
    plane_masks = []
    for i in range(side):
        for j in range(side):
            ee = [(i,j,0),((i+1)%side,j,1),(i,(j+1)%side,0),(i,j,1)]
            plane_masks.append(sum(1<<edge_ids[e] for e in ee))
    target = 1 << (side*side-1)
    fill_even = (1<<0)|(1<<1)
    fill_odd = (1<<(side*side-1))|(1<<(side*side-2))
    boundary_of = lambda B: __import__('functools').reduce(int.__xor__,
        (mask for p,mask in enumerate(plane_masks) if (B>>p)&1),0)
    b_even,b_odd = boundary_of(fill_even),boundary_of(fill_odd)
    minima = {'scalar':100,'compatible':100,'bare_detector':100,'dressed_detector':100}
    for F in range(1<<len(plane_masks)):
        bnd = boundary_of(F)
        odd = bool(F&target)
        size = F.bit_count()
        if bnd == 0 and odd:
            minima['scalar'] = min(minima['scalar'],size)
        if bnd == b_even and odd:
            minima['compatible'] = min(minima['compatible'],size)
        if bnd == b_odd and odd:
            minima['bare_detector'] = min(minima['bare_detector'],size)
        if bnd == b_odd and not odd:
            minima['dressed_detector'] = min(minima['dressed_detector'],size)
    assert minima == dict(scalar=16,compatible=14,bare_detector=2,dressed_detector=14)
    return dict(exact_rational_complete_center_sums=checks,
                center_states_per_case=1 << (len(edges)+1),
                exact_coordinate_torus_surface_states=1 << len(plane_masks),
                minimum_surface_orders=minima,
                scope='Cubic-patch full center algebra and coordinate-torus support selection; not enumeration of the full 4D partition function.')


def main():
    out = dict(status='PASS', seed=2026120817,
               scope='Exact integer incidence; floating continuous algebra, quadrature and finite-law identities. No Wilson Gibbs sampling.',
               geometry=geometry_checks(), action=action_checks(),
               score=score_checks(), haar=quadrature_checks(),
               posterior=posterior_checks(), ribbon=ribbon_checks(),
               matrix_fiber=matrix_fiber_checks(),
               binary_current=binary_current_checks())
    print(json.dumps(out,indent=2))
    (ROOT/'checks.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__ == '__main__':
    main()
