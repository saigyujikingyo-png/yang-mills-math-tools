#!/usr/bin/env python3
"""Exact finite controls for NT1–NT3. Python standard library only.

No Wilson Monte Carlo, no claimed full Wilson partition enumeration and no
external formal verification. All linear algebra is over F2; weights are
fractions. The enumerated NT3 code is explicitly a finite closed subcode of
the genuine 2^4 cubical torus, retaining all six twist generators and two
exact generators. It checks the general admissible-removal algebra.
"""
import hashlib
import itertools as it
import json
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError("Exact controls require assertions; Python -O/-OO is refused.")


def pop(x):
    return x.bit_count()


def bits(x):
    while x:
        a = x & -x
        yield a.bit_length() - 1
        x ^= a


def face_boundary(cell, periods=None):
    x, mask = cell
    for d in bits(mask):
        m = mask ^ (1 << d)
        yield x, m
        y = list(x)
        y[d] += 1
        if periods and periods[d]:
            y[d] %= periods[d]
        yield tuple(y), m


def closure(cells, periods=None):
    out = set(cells)
    todo = list(cells)
    while todo:
        for f in face_boundary(todo.pop(), periods):
            if f not in out:
                out.add(f)
                todo.append(f)
    return out


def relative_complex(top_positions, periods=None):
    top = {(tuple(x), 15) for x in top_positions}
    all_cells = closure(top, periods)
    counts = {}
    for c in top:
        for f in face_boundary(c, periods):
            counts[f] = counts.get(f, 0) + 1
    boundary = closure({c for c, n in counts.items() if n == 1}, periods)
    rel = [sorted(c for c in all_cells - boundary if pop(c[1]) == k)
           for k in range(5)]
    rows = coboundary_rows(rel, periods)
    return rel, rows


def torus_complex(periods):
    cells = [[] for _ in range(5)]
    for x in it.product(*(range(n) for n in periods)):
        for mask in range(16):
            cells[pop(mask)].append((x, mask))
    cells = [sorted(c) for c in cells]
    return cells, coboundary_rows(cells, periods)


def coboundary_rows(cells, periods=None):
    mats = []
    for k in range(4):
        pos = {c: i for i, c in enumerate(cells[k])}
        mat = []
        for c in cells[k + 1]:
            row = 0
            for f in face_boundary(c, periods):
                if f in pos:
                    row ^= 1 << pos[f]
            mat.append(row)
        mats.append(mat)
    return mats


def apply(rows, v):
    return sum((pop(row & v) & 1) << i for i, row in enumerate(rows))


def rank(rows):
    piv = {}
    for a in rows:
        while a:
            p = a.bit_length() - 1
            if p in piv:
                a ^= piv[p]
            else:
                piv[p] = a
                break
    return len(piv)


def solve(rows, rhs, nvars):
    piv = {}
    for i, a in enumerate(rows):
        b = (rhs >> i) & 1
        while a:
            p = a.bit_length() - 1
            if p in piv:
                ar, br = piv[p]
                a ^= ar
                b ^= br
            else:
                piv[p] = (a, b)
                break
        if not a and b:
            return None
    v = 0
    for p in sorted(piv):
        a, b = piv[p]
        if b ^ (pop((a ^ (1 << p)) & v) & 1):
            v |= 1 << p
    assert apply(rows, v) == rhs
    return v


def nullspace(rows, nvars):
    piv = {}
    for a in rows:
        while a:
            p = a.bit_length() - 1
            if p in piv:
                a ^= piv[p]
            else:
                piv[p] = a
                break
    out = []
    for f in range(nvars):
        if f in piv:
            continue
        v = 1 << f
        for p in sorted(piv):
            a = piv[p] ^ (1 << p)
            if pop(a & v) & 1:
                v |= 1 << p
        assert apply(rows, v) == 0
        out.append(v)
    return out


def chain_checks(cells, rows):
    for k in range(3):
        for row in rows[k + 1]:
            comp = 0
            for i in bits(row):
                comp ^= rows[k][i]
            assert comp == 0
    rr = [rank(m) for m in rows]
    hh = [len(cells[k]) - (rr[k] if k < 4 else 0)
          - (rr[k - 1] if k else 0) for k in range(5)]
    return {"relative_cell_counts": list(map(len, cells)),
            "coboundary_ranks": rr, "cohomology_dimensions": hh,
            "delta_squared_zero": True}


def transfer(v, src, dst):
    pos = {c: i for i, c in enumerate(dst)}
    return sum(1 << pos[src[i]] for i in bits(v))


def nt1_checks():
    box, bm = relative_complex(it.product(range(2), repeat=4))
    out = {"box_2": chain_checks(box, bm)}
    assert out["box_2"]["cohomology_dimensions"] == [0, 0, 0, 0, 1]
    first_nonzero = next(apply(bm[1], 1 << i) for i in range(len(box[1]))
                         if apply(bm[1], 1 << i))
    eta = (1 << min(len(box[2]), 9)) - 1
    eta2 = eta ^ first_nonzero
    assert eta2 != eta and apply(bm[2], eta2) == apply(bm[2], eta)
    assert solve(bm[2], apply(bm[2], eta), len(box[2])) is not None
    out["repair_cochain_not_unique_in_ball"] = True

    ann_pos = [x for x in it.product(range(3), range(3), range(2), range(2))
               if x[:2] != (1, 1)]
    ann, am = relative_complex(ann_pos)
    out["contractible_cubes_with_annular_union"] = chain_checks(ann, am)
    assert out["contractible_cubes_with_annular_union"]["cohomology_dimensions"] == [0, 0, 0, 1, 1]
    obstructed = next(v for v in nullspace(am[3], len(ann[3]))
                      if solve(am[2], v, len(ann[2])) is None)
    filled, fm = relative_complex(it.product(range(3), range(3), range(2), range(2)))
    jfull = transfer(obstructed, ann[3], filled[3])
    assert apply(fm[3], jfull) == 0
    solution = solve(fm[2], jfull, len(filled[2]))
    assert solution is not None
    out["supported_closed_syndrome"] = {
        "syndrome_weight": pop(obstructed), "annulus_fill_exists": False,
        "larger_contractible_box_fill_exists": True,
        "larger_fill_weight": pop(solution)}

    shell_pos = [x for x in it.product(range(3), range(3), range(3), range(2))
                 if x[:3] != (1, 1, 1)]
    shell, sm = relative_complex(shell_pos)
    out["contractible_cubes_with_spherical_shell_union"] = chain_checks(shell, sm)
    assert out["contractible_cubes_with_spherical_shell_union"]["cohomology_dimensions"] == [0, 0, 1, 0, 1]

    periods = (2, 2, 4, 4)
    wrap, wm = relative_complex(it.product(range(2), repeat=4), periods)
    out["wrapping_T2_times_D2"] = chain_checks(wrap, wm)
    assert out["wrapping_T2_times_D2"]["cohomology_dimensions"] == [0, 0, 1, 2, 1]
    gamma = sum(1 << i for i, (x, m) in enumerate(wrap[2])
                if m == 12 and x[2:] == (0, 0))
    assert apply(wm[2], gamma) == 0
    global_cells, gm = torus_complex(periods)
    global_gamma = transfer(gamma, wrap[2], global_cells[2])
    assert apply(gm[2], global_gamma) == 0
    assert solve(gm[1], global_gamma, len(global_cells[1])) is None
    out["wrapping_repair_class_ambiguity"] = {
        "zero_syndrome": True, "zero_and_gamma_are_two_supported_repairs": True,
        "gamma_global_nonexact": True, "gamma_weight": pop(gamma)}
    return out


def sparse_delta(cells, periods):
    result = set()
    for x, mask in cells:
        for d in range(4):
            if mask & (1 << d):
                continue
            new_mask = mask | (1 << d)
            y = list(x)
            y[d] = (y[d] - 1) % periods[d]
            for c in [(x, new_mask), (tuple(y), new_mask)]:
                if c in result:
                    result.remove(c)
                else:
                    result.add(c)
    return result


def graph_components(vertices, neighbors):
    unseen = set(vertices)
    sizes = []
    while unseen:
        start = unseen.pop()
        stack = [start]
        size = 0
        while stack:
            u = stack.pop()
            size += 1
            for v in neighbors(u):
                if v in unseen:
                    unseen.remove(v)
                    stack.append(v)
        sizes.append(size)
    return sorted(sizes)


def nt2_checks():
    families = []
    for L, D, gap in [(16, 3, 1), (44, 8, 3), (88, 8, 3)]:
        assert L % (D + gap) == 0
        occupied = {(u, v) for u in range(L) for v in range(L)
                    if u % (D + gap) < D and v % (D + gap) < D}
        eta = {((u, v, 0, 0), 12) for u, v in occupied}
        periods = (L,) * 4
        syndrome = sparse_delta(eta, periods)
        assert sparse_delta(syndrome, periods) == set()
        sizes = graph_components(occupied, lambda u: [
            ((u[0] + 1) % L, u[1]), ((u[0] - 1) % L, u[1]),
            (u[0], (u[1] + 1) % L), (u[0], (u[1] - 1) % L)])
        assert set(sizes) == {D * D}
        assert len(syndrome) == len(sizes) * 4 * D
        alpha = F(len(eta), L * L)
        assert alpha > F(1, 2)
        V = L**4
        entropy_rank = 3 * V - 3
        # q=exp(-2J)=2^(-64L^2), an exact low-temperature joint-family control.
        power = 64 * L * L * (2 * len(eta) - L * L) - entropy_rank
        assert power > 0
        families.append({
            "L": L, "patch_side": D, "gap": gap,
            "patch_count": len(sizes), "patch_faces": D * D,
            "patch_graph_diameter": 2 * (D - 1),
            "syndrome_faces_3d": len(syndrome),
            "delta_syndrome_zero": True,
            "logical_sheet_fraction": str(alpha),
            "ambient_face_fraction": str(F(len(eta), 6 * V)),
            "zero_coset_minimum_by_disjoint_witnesses": len(eta),
            "twisted_coset_minimum_by_disjoint_witnesses": L * L - len(eta),
            "ratio_lower_bound_log2_at_q_2pow_minus_64L2": power,
            "scope": "Exact finite/low-temperature countercontrol; no physical scaling claim"})

    cells, mats = torus_complex((4,) * 4)
    flux_rows = []
    for u, v in it.product(range(4), repeat=2):
        face_ids = [i for i, (x, m) in enumerate(cells[2])
                    if m == 12 and x[:2] == (u, v)]
        a = 0
        for i in face_ids:
            a ^= mats[1][i]
        assert a == 0  # all center-link changes preserve each primal plane parity
        flux_rows.append(face_ids)
    assert len(set(i for row in flux_rows for i in row)) == 4**4
    return {"fragmented_families": families,
            "all_16_plane_parities_annihilate_full_4torus_delta1": True,
            "disjoint_witness_rows": len(flux_rows)}


def codeword(coeff, generators):
    out = 0
    for i in bits(coeff):
        out ^= generators[i]
    return out


def nt3_checks():
    cells, mats = torus_complex((2,) * 4)
    twists = []
    twist_masks = [3, 5, 9, 6, 10, 12]  # 01,02,03,12,13,23
    for mask in twist_masks:
        dims = list(bits(mask))
        twists.append(sum(1 << i for i, (x, m) in enumerate(cells[2])
                          if m == mask and all(x[d] == 0 for d in dims)))
    exact = []
    for i in range(len(cells[1])):
        e = apply(mats[1], 1 << i)
        if e and rank(twists + exact + [e]) > len(twists) + len(exact):
            exact.append(e)
        if len(exact) == 2:
            break
    generators = twists + exact
    assert rank(generators) == 8
    states = [codeword(i, generators) for i in range(256)]
    inv = {c: i for i, c in enumerate(states)}
    assert len(inv) == 256
    assert all(apply(mats[2], c) == 0 for c in states)
    q = [F(1, 2 + (i % 2)) for i in range(len(cells[2]))]
    eta_list = [0, twists[-1], (1 << len(cells[2])) - 1,
                sum(1 << i for i in range(len(cells[2])) if i % 7 == 0)]
    exact_relations = 0
    residual_bounds = 0
    entropy_fibers = []
    for eta in eta_list:
        weights = []
        for c in states:
            w = F(1)
            for i in bits(eta ^ c):
                w *= q[i]
            weights.append(w)
        Z = sum(weights)
        mu = [w / Z for w in weights]
        good = [i for i in range(256) if (i & 63) == 0]
        pg = sum(mu[i] for i in good)
        nu = [mu[i] / pg if i in good else F(0) for i in range(256)]
        assert sum(nu) == 1
        assert all(nu[i] / mu[i] == 1 / pg for i in good)
        entropy_fibers.append(pg)
        for gamma in generators:
            a = F(1)
            for j in bits(gamma):
                a *= q[j] if not ((eta >> j) & 1) else 1 / q[j]
            yes = [i for i, c in enumerate(states) if c & gamma == gamma]
            no = [i for i, c in enumerate(states) if c & gamma == 0]
            assert {inv[states[i] ^ gamma] for i in yes} == set(no)
            py = sum(mu[i] for i in yes)
            pn = sum(mu[i] for i in no)
            assert py == a * pn
            assert py <= a / (1 + a)
            exact_relations += 1
            source = [F(3 if i & 1 else 2) * (5 if i & 64 else 1)
                      for i in range(256)]
            tilted = [w * r for w, r in zip(weights, source)]
            Zt = sum(tilted)
            factor = max(source[i] / source[inv[states[i] ^ gamma]] for i in yes)
            assert sum(tilted[i] for i in yes) / Zt <= factor * a
            residual_bounds += 1

    # H=<01,02,03,23> omits the 12 generator: deletion is not admissible.
    h_indices = [i for i in range(256) if (i & ((1 << 3) | (1 << 4))) == 0]
    h_states = {states[i] for i in h_indices}
    assert states[0] ^ twists[3] not in h_states
    # A fixed internal-bit constraint may also forbid a class-trivial deletion.
    fixed_internal = {states[i] for i in range(256) if not (i & 64)}
    assert states[0] ^ exact[0] not in fixed_internal

    # Exact density factors for a changed outer marginal plus recovered-class conditioning.
    pY, lam = [F(1, 3), F(2, 3)], [F(2, 3), F(1, 3)]
    chain_factors = [(lam[i] / pY[i]) / entropy_fibers[i] for i in range(2)]
    assert chain_factors[0] != 1 / entropy_fibers[0]
    assert chain_factors[1] != 1 / entropy_fibers[1]

    r = F(759, 1600)  # exp(-2s)=1/16, s=log4; exact count certificate.
    area_certificates = []
    for L in (4, 8):
        bound = F(36, 25) * L**4 * r**(L * L) / (1 - r)
        area_certificates.append({"L": L, "A_min": L * L,
                                  "r": str(r), "exact_bound": str(bound),
                                  "decimal_bound": float(bound),
                                  "below_1_over_40000": bound < F(1, 40000)})
    assert area_certificates[-1]["below_1_over_40000"]
    return {
        "test_space": "Explicit closed 256-state subcode of 2^4 torus, all six twists plus two exact generators; not full Wilson center enumeration",
        "face_count": len(cells[2]), "state_count": len(states),
        "disorder_patterns": len(eta_list),
        "exact_signed_removal_relations": exact_relations,
        "exact_positive_source_residual_bounds": residual_bounds,
        "recovered_class_radon_nikodym_factors_exact": True,
        "changed_marginal_chain_rule_factors_retained": True,
        "restricted_H_deletion_blocked": True,
        "frozen_internal_constraint_deletion_blocked": True,
        "area_certificates_conditioned_on_surface_cost_hypothesis": area_certificates}


def main():
    result = {
        "schema_version": 1, "baseline": "c189657eb3f7e2cd2400d4bf42d21093aaf1bb56",
        "project_date": "2026-12-06", "method": "Python standard library, exact F2 and rational arithmetic",
        "NT1": nt1_checks(), "NT2": nt2_checks(), "NT3": nt3_checks(),
        "all_assertions_passed": True,
        "not_claimed": ["Wilson Monte Carlo reproduction", "independent external Fable review",
                        "Lean kernel replay", "physical continuum or class-balance estimate"]}
    script = Path(__file__)
    result["script_sha256"] = hashlib.sha256(script.read_bytes()).hexdigest()
    target = script.with_name("NT-CHECKS.json")
    target.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({"all_assertions_passed": True,
                      "script_sha256": result["script_sha256"],
                      "output": str(target),
                      "NT1_relative_H": {k: v["cohomology_dimensions"] for k, v in result["NT1"].items()
                                          if isinstance(v, dict) and "cohomology_dimensions" in v},
                      "NT3_removal_relations": result["NT3"]["exact_signed_removal_relations"],
                      "NT3_source_bounds": result["NT3"]["exact_positive_source_residual_bounds"]},
                     ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
