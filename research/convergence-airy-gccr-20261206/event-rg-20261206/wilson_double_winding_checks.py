#!/usr/bin/env python3
"""Exact controls for the Wilson double-winding note.

Z2 partition enumeration is a finite 3D toy control, not an SU(2)
simulation. SU(2) controls use exact fundamental character identities
and the actual torus/cylinder selection geometry. Standard library only.
"""

from fractions import Fraction
from itertools import combinations, product
import json


class Torus:
    """Cellular 3-torus with axes (time, x2, x3); parallel links retained."""

    def __init__(self, dims):
        self.dims = tuple(dims)
        self.vertices = list(product(*(range(n) for n in dims)))
        self.vi = {x: i for i, x in enumerate(self.vertices)}
        self.edges = [(x, mu) for x in self.vertices for mu in range(3)]
        self.ei = {e: i for i, e in enumerate(self.edges)}
        self.faces = [(x, mu, nu) for x in self.vertices
                      for mu, nu in combinations(range(3), 2)]
        self.fi = {f: i for i, f in enumerate(self.faces)}
        self.boundaries = []
        self.edge_supports = []
        self.twist_mask = 0
        for i, (x, mu, nu) in enumerate(self.faces):
            ee = [(x, mu), (self.shift(x, mu), nu),
                  (self.shift(x, nu), mu), (x, nu)]
            bd = support = 0
            for e in ee:
                bit = 1 << self.ei[e]
                bd ^= bit
                support |= bit
            self.boundaries.append(bd)
            self.edge_supports.append(support)
            if (mu, nu) == (1, 2) and x[1] == x[2] == 0:
                self.twist_mask |= 1 << i
        if all(n >= 2 for n in dims):
            assert all(b.bit_count() == 4 for b in self.boundaries)

    def shift(self, x, mu):
        y = list(x)
        y[mu] = (y[mu] + 1) % self.dims[mu]
        return tuple(y)

    def boundary(self, faces):
        result = 0
        for i in bits(faces):
            result ^= self.boundaries[i]
        return result

    def edge_support(self, faces):
        result = 0
        for i in bits(faces):
            result |= self.edge_supports[i]
        return result

    def odd_time_monodromy(self, faces):
        support = self.edge_support(faces)
        adj = [[] for _ in self.vertices]
        for e in bits(support):
            x, mu = self.edges[e]
            y = self.shift(x, mu)
            a, b = self.vi[x], self.vi[y]
            cut = int(mu == 0 and x[0] == self.dims[0] - 1)
            adj[a].append((b, cut))
            adj[b].append((a, cut))
        colors = {}
        for start in range(len(adj)):
            if start in colors or not adj[start]:
                continue
            colors[start] = 0
            stack = [start]
            while stack:
                a = stack.pop()
                for b, cut in adj[a]:
                    expected = colors[a] ^ cut
                    if b in colors:
                        if colors[b] != expected:
                            return True
                    else:
                        colors[b] = expected
                        stack.append(b)
        return False


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def kernel_basis(columns):
    pivots = {}
    basis = []
    for i, col in enumerate(columns):
        b, combination = col, 1 << i
        while b:
            pivot = b.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = (b, combination)
                break
            old_b, old_combination = pivots[pivot]
            b ^= old_b
            combination ^= old_combination
        if not b:
            basis.append(combination)
    return basis, len(pivots)


def project_face_support(faces, cover, base):
    result = 0
    for i in bits(faces):
        x, mu, nu = cover.faces[i]
        xx = (x[0] % base.dims[0], x[1], x[2])
        result |= 1 << base.fi[(xx, mu, nu)]
    return result


def enumerate_z2(torus, base):
    basis, rank = kernel_basis(torus.boundaries)
    nfaces = len(torus.faces)
    ordinary = [0] * (nfaces + 1)
    twisted = [0] * (nfaces + 1)
    cycles = 1 << len(basis)
    cur = 0
    minimum_bad_odd = None
    minimum_bad_example = None
    for i in range(cycles):
        if i:
            cur ^= basis[(i & -i).bit_length() - 1]
        size = cur.bit_count()
        odd = (cur & torus.twist_mask).bit_count() & 1
        ordinary[size] += 1
        twisted[size] += -1 if odd else 1
        if odd and (minimum_bad_odd is None or size < minimum_bad_odd):
            projected = project_face_support(cur, torus, base)
            if base.odd_time_monodromy(projected):
                minimum_bad_odd = size
                minimum_bad_example = list(bits(cur))
    q = base.dims[1] * base.dims[2] + 2 * base.dims[0]
    assert minimum_bad_odd is None or minimum_bad_odd >= q
    return ordinary, twisted, {
        "dims": torus.dims,
        "vertices": len(torus.vertices),
        "edges": len(torus.edges),
        "faces": nfaces,
        "boundary_rank": rank,
        "closed_surface_dimension": len(basis),
        "closed_surfaces_enumerated": cycles,
        "minimum_magnetic_odd_projected_time_bad_surface_size": minimum_bad_odd,
        "example_face_indices": minimum_bad_example,
    }


def formal_log(coefficients, order):
    assert coefficients[0] == 1
    out = [Fraction(0) for _ in range(order + 1)]
    for n in range(1, order + 1):
        pn = coefficients[n] if n < len(coefficients) else 0
        convolution = sum((Fraction(k) * out[k] * coefficients[n-k]
                           for k in range(1, n) if n-k < len(coefficients)),
                          Fraction(0))
        out[n] = Fraction(pn) - convolution / n
    return out


def poly_mul(a, b, order):
    out = [Fraction(0) for _ in range(order + 1)]
    for i, aa in enumerate(a[:order + 1]):
        if not aa:
            continue
        for j, bb in enumerate(b[:order + 1 - i]):
            if bb:
                out[i+j] += aa * bb
    return out


def tanh_series(order):
    out = [Fraction(0) for _ in range(order + 1)]
    if order:
        out[1] = Fraction(1)
    for n in range(2, order + 1):
        out[n] = -sum((out[i] * out[n-1-i] for i in range(1, n-1)),
                      Fraction(0)) / n
    return out


def compose(series, argument, order):
    power = [Fraction(1)] + [Fraction(0)] * order
    out = [Fraction(0)] * (order + 1)
    for n, coefficient in enumerate(series[:order + 1]):
        if n:
            power = poly_mul(power, argument, order)
        for j in range(order + 1):
            out[j] += coefficient * power[j]
    return out


def cumulant_z2(boundaries):
    n = len(boundaries)
    moments = [0] * (1 << n)
    xor = [0] * (1 << n)
    moments[0] = 1
    kappas = [0] * (1 << n)
    for mask in range(1, 1 << n):
        b = mask & -mask
        j = b.bit_length() - 1
        xor[mask] = xor[mask ^ b] ^ boundaries[j]
        moments[mask] = int(xor[mask] == 0)
        value = moments[mask]
        subset = (mask - 1) & mask
        while subset:
            if subset & b:
                value -= kappas[subset] * moments[mask ^ subset]
            subset = (subset - 1) & mask
        kappas[mask] = value
    return kappas[-1], [i for i, v in enumerate(moments) if v]


def fundamental_singlet_multiplicity(n):
    """Exact SU2 character ring: doubled-spin labels, times chi_(1/2)."""
    reps = {0: 1}
    for _ in range(n):
        nxt = {}
        for j2, multiplicity in reps.items():
            nxt[j2+1] = nxt.get(j2+1, 0) + multiplicity
            if j2:
                nxt[j2-1] = nxt.get(j2-1, 0) + multiplicity
        reps = nxt
    return reps.get(0, 0)


def witness(base):
    cover = Torus((2 * base.dims[0], base.dims[1], base.dims[2]))
    s = [i for i, (x, mu, nu) in enumerate(base.faces)
         if (mu, nu) == (1, 2) and x[0] == 0]
    r = [i for i, (x, mu, nu) in enumerate(base.faces)
         if (mu, nu) == (0, 1) and x[2] == 0]
    ss = sum(1 << i for i in s)
    rr = sum(1 << i for i in r)
    whole = ss | rr
    assert not (ss & rr)
    assert base.boundary(ss) == base.boundary(rr) == 0
    assert (whole & base.twist_mask).bit_count() & 1
    assert base.odd_time_monodromy(whole)
    cedges = base.edge_support(ss) & base.edge_support(rr)
    assert cedges.bit_count() == base.dims[1]
    assert all(base.edges[e][1] == 1 for e in bits(cedges))
    ordered = s + r
    k_z2, closed_subsets = cumulant_z2([base.boundaries[i] for i in ordered])
    assert len(closed_subsets) == 4
    assert k_z2 == 0
    lift_choices = []
    for i in ordered:
        x, mu, nu = base.faces[i]
        x1 = (x[0] + base.dims[0], x[1], x[2])
        lift_choices.append((cover.fi[(x, mu, nu)], cover.fi[(x1, mu, nu)]))
    closed_lifts = 0
    for assignment in range(1 << len(ordered)):
        parity = 0
        for j, choices in enumerate(lift_choices):
            parity ^= cover.boundaries[choices[(assignment >> j) & 1]]
        closed_lifts += int(parity == 0)
    assert closed_lifts == 0
    m2 = fundamental_singlet_multiplicity(2)
    m4 = fundamental_singlet_multiplicity(4)
    assert m2 == 1 and m4 == 2
    degree = len(ordered)
    su2_kappa = Fraction(m4-m2*m2, 4 ** degree)
    mixed_coefficient = 4 * su2_kappa
    return {
        "dims_3d_support": base.dims,
        "embedded_in_4d_by_fixed_x1": True,
        "A_spatial_sheet": len(s),
        "B_temporal_sheet": len(r),
        "common_cycle_links": cedges.bit_count(),
        "degree": degree,
        "nonempty_proper_center_closed_blocks": 2,
        "closed_subsets_total": len(closed_subsets),
        "Z2_joint_cumulant": k_z2,
        "all_squarefree_cover_assignments_checked": 1 << degree,
        "center_closed_cover_assignments": closed_lifts,
        "SU2_integral_chi_squared": m2,
        "SU2_integral_chi_fourth": m4,
        "SU2_joint_cumulant_from_exact_cylinder_identities": str(su2_kappa),
        "SU2_specific_multivariate_mixed_coefficient": str(mixed_coefficient),
        "isotropic_nonzero_coefficient_claimed": False,
    }


def nonzero(series):
    return {str(i): str(c) for i, c in enumerate(series) if c}


def main():
    order = 16
    base = Torus((2, 2, 2))
    cover = Torus((4, 2, 2))
    p0, p1, base_record = enumerate_z2(base, base)
    q0, q1, cover_record = enumerate_z2(cover, base)
    f_base = [a-b for a, b in zip(formal_log(p0, order), formal_log(p1, order))]
    f_cover = [a-b for a, b in zip(formal_log(q0, order), formal_log(q1, order))]
    mixed = [2*a-b for a, b in zip(f_base, f_cover)]
    threshold = 8
    assert all(c == 0 for c in mixed[:threshold])
    beta_mixed = compose(mixed, tanh_series(order), order)
    assert all(isinstance(c, Fraction) for c in f_base + f_cover + mixed + beta_mixed)
    assert all(c == 0 for c in beta_mixed[:threshold])
    exact_witness = witness(base)
    degenerate = witness(Torus((2, 1, 2)))
    assert exact_witness["degree"] == threshold
    assert degenerate["degree"] < degenerate["A_spatial_sheet"] + 4
    result = {
        "status": "all exact assertions passed",
        "scope": "No Monte Carlo; Z2 closed-surface toy enumeration is separate from SU2 exact character identities.",
        "regular_torus_Z2": [base_record, cover_record],
        "Z2_log_vortex_series_in_tanh_beta_base": nonzero(f_base),
        "Z2_log_vortex_series_in_tanh_beta_cover": nonzero(f_cover),
        "Z2_mixed_series_in_tanh_beta": nonzero(mixed),
        "Z2_mixed_series_in_beta": nonzero(beta_mixed),
        "proved_low_order_vanishing_threshold": threshold,
        "series_checked_through_order": order,
        "SU2_multivariate_sharpness_geometry": exact_witness,
        "one_site_spatial_period_scope_counterexample": degenerate,
        "strong_coupling_rational_calibration": {
            "analytic_radius_used": "1/1000",
            "beta_absolute_upper": "1/2000",
            "Q_upper": "1/253",
            "4_cubed_times_12": {
                "q": 40, "stack_roots": 48,
                "mixed_absolute_upper": str(Fraction(8 * 48, 253 * 2 ** 40)),
            },
            "6_cubed_times_18": {
                "q": 72, "stack_roots": 108,
                "mixed_absolute_upper": str(Fraction(8 * 108, 253 * 2 ** 72)),
            },
        },
    }
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
