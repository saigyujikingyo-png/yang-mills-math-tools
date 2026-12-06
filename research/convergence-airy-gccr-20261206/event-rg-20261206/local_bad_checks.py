"""Exact finite controls for local-bad-patch center detection.

These are finite positive binary-center models and cochain constructions,
not SU(2) Wilson Monte Carlo or measured RG coefficients.
Run without -O; only the Python standard library is required.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod
import json
import random


def rank(rows):
    pivots = {}
    for row in rows:
        x = row
        while x:
            j = x.bit_length() - 1
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def geometry():
    periods = (2, 2, 2, 2)
    vertices = list(product(*(range(n) for n in periods)))
    edges = [(x, i) for x in vertices for i in range(4)]
    ei = {e: j for j, e in enumerate(edges)}

    def plus(x, i):
        y = list(x)
        y[i] = (y[i] + 1) % periods[i]
        return tuple(y)

    plane = []
    rows = []
    touch = []
    for x in vertices:
        if x[0] == x[1] == 0:
            e = [(x, 2), (plus(x, 2), 3), (plus(x, 3), 2), (x, 3)]
            ids = {ei[a] for a in e}
            rows.append(sum(1 << j for j in ids))
            touch.append(ids)
            plane.append((x, 2, 3))
    assert len(rows) == 4 and rank(rows) == 3
    t = [1, 0, 0, 0]
    assert rank([a | (b << len(edges)) for a, b in zip(rows, t)]) == 4
    return rows, touch, len(edges)


ROWS, FACE_EDGES, EDGE_COUNT = geometry()


def footprint_edges(mask):
    return set().union(*(FACE_EDGES[i] for i in range(4) if mask >> i & 1))


def adjacency(footprints):
    ed = [footprint_edges(p) for p in footprints]
    return [{j for j in range(len(footprints)) if j != i and ed[i] & ed[j]}
            for i in range(len(footprints))]


def connected(mask, adj):
    if not mask:
        return False
    first = (mask & -mask).bit_length() - 1
    seen = 1 << first
    todo = [first]
    while todo:
        i = todo.pop()
        for j in adj[i]:
            if mask >> j & 1 and not seen >> j & 1:
                seen |= 1 << j
                todo.append(j)
    return seen == mask


def cover_owner_check(marker_mask, footprints):
    """Canonical one-owner-per-face choice; repeated owners counted once."""
    owners = 0
    for face in range(4):
        candidates = [j for j, p in enumerate(footprints)
                      if marker_mask >> j & 1 and p >> face & 1]
        assert candidates
        owners |= 1 << min(candidates)
    adj = adjacency(footprints)
    assert connected(owners, adj)
    assert sum(footprints[j].bit_count() for j in range(len(footprints))
               if owners >> j & 1) >= 4
    assert any(owners >> j & 1 and footprints[j] & 1 for j in range(len(footprints)))
    return owners


def uniform_categories(pbar, p):
    cuts = sorted({F(0), pbar, p, F(1)})
    out = []
    for a, b in zip(cuts, cuts[1:]):
        mid = (a + b) / 2
        out.append((b - a, mid < pbar, mid < p))
    assert sum(x[0] for x in out) == 1
    return out


def exact_coupling_case(patches, q_weights, r_bounds, pbar=F(1, 1000)):
    """An actual positive finite center action with prescribed common q law.

    The four 23 flux bits are independent coordinates after averaging the
    magnetic bit (rank 4). At fixed q the density is product R_i^(match_i).
    A q-dependent common scalar makes the actual q marginal q_weights.
    Conditional active probability is (1-1/R_i) on a matched row, else zero.
    """
    assert len(patches) == len(r_bounds) == 2
    assert sum(q_weights.values()) == 1
    for s in range(4):
        actual = sum(p for c, p in q_weights.items() if c & s == s)
        envelope = prod(r_bounds[j] for j in range(2) if s >> j & 1)
        assert actual <= envelope
    footprints = [1 << i for i in range(4)] + list(patches)
    v = [pbar] * 4 + list(r_bounds)
    joint_marker_law = {}
    detection_probability = F(0)
    direct_partition_bias = F(0)
    states = 0
    covered_detections = 0
    for c, qprob in q_weights.items():
        bad_union = 0
        for j, patch in enumerate(patches):
            if c >> j & 1:
                bad_union |= patch
        p = [F(4, 5) if bad_union >> i & 1 else pbar for i in range(4)]
        odds = [1 / (1 - a) for a in p]
        partition = prod(1 + r for r in odds)
        # On this plane the magnetic label is the parity of the four flux bits.
        direct_partition_bias += qprob * prod((a - 1) / (a + 1) for a in odds)
        cats = [uniform_categories(pbar, a) for a in p]
        for flux in range(16):
            base_prob = qprob * prod(odds[i] if not flux >> i & 1 else 1
                                     for i in range(4)) / partition
            for choice in product(*cats):
                probability = base_prob * prod(z[0] for z in choice)
                g = sum(1 << i for i, z in enumerate(choice) if z[1])
                active = sum(1 << i for i, z in enumerate(choice)
                             if z[2] and not flux >> i & 1)
                assert active & ~(g | bad_union) == 0
                markers = g | (c << 4)
                joint_marker_law[markers] = joint_marker_law.get(markers, F(0)) + probability
                states += 1
                if active == 15:
                    detection_probability += probability
                    cover_owner_check(markers, footprints)
                    covered_detections += 1
    assert sum(joint_marker_law.values()) == 1
    assert direct_partition_bias == detection_probability
    joint_tests = 0
    for s in range(1 << len(footprints)):
        observed = sum(p for m, p in joint_marker_law.items() if m & s == s)
        upper = prod(v[j] for j in range(len(footprints)) if s >> j & 1)
        assert observed <= upper
        joint_tests += 1
    adj = adjacency(footprints)
    # kappa=alpha=log 2; all exponential weights here are exact powers of 2.
    w = [v[j] * 2 ** footprints[j].bit_count() for j in range(len(v))]
    X = [v[j] * 4 ** footprints[j].bit_count() for j in range(len(v))]
    local_H = max(sum(X[j] for j in range(len(v)) if e in footprint_edges(footprints[j]))
                  for e in set().union(*(footprint_edges(p) for p in footprints)))
    # log(2)>=1/2 gives alpha/4>=1/8, enough for these explicit cases.
    assert local_H <= F(1, 8)
    for i in range(len(v)):
        assert X[i] >= w[i] * prod(1 + X[j] for j in adj[i])
        connected_sum = sum(prod(w[j] for j in range(len(v)) if s >> j & 1)
                            for s in range(1 << len(v))
                            if s >> i & 1 and connected(s, adj))
        assert connected_sum <= X[i]
    roots = [j for j, p in enumerate(footprints) if p & 1]
    tail_union_bound = sum(prod(v[j] for j in range(len(v)) if s >> j & 1)
                           for s in range(1 << len(v))
                           if connected(s, adj)
                           and any(s >> j & 1 for j in roots)
                           and sum(footprints[j].bit_count() for j in range(len(v))
                                   if s >> j & 1) >= 4)
    tree_bound = sum(X[j] for j in roots) / 16
    assert detection_probability <= tail_union_bound <= tree_bound
    return {"patch_face_masks": list(patches), "common_q_law": {str(k): str(p) for k, p in q_weights.items()},
            "bad_joint_bounds": [str(r) for r in r_bounds], "coupling_states": states,
            "positive_detection_states": covered_detections, "mixed_joint_subset_tests": joint_tests,
            "detection_probability": str(detection_probability), "connected_cover_union_bound": str(tail_union_bound),
            "direct_partition_bias": str(direct_partition_bias),
            "weighted_tree_bound": str(tree_bound), "local_incidence_H": str(local_H),
            "overlaps_paid_once_per_marker": True}


def grouped_activation_checks():
    R = [F(2), F(3), F(5), F(7)]
    checks = 0
    for matched in range(16):
        p = [1 - 1 / R[i] if matched >> i & 1 else F(0) for i in range(4)]
        direct = F(0)
        for active in range(16):
            mass = prod(p[i] if active >> i & 1 else 1 - p[i] for i in range(4))
            if active:
                direct += mass
        formula = 1 - prod(1 / R[i] for i in range(4) if matched >> i & 1)
        envelope = 1 - 1 / prod(R)
        assert direct == formula <= envelope
        checks += 1
    rng = random.Random(20261206)
    walsh_checks = 0
    for rank_dim in range(1, 5):
        n = 1 << rank_dim
        for _ in range(32):
            values = [F(rng.randrange(-20, 21), 7) for _ in range(n)]
            coeff = [sum(values[v] * (-1 if (v & a).bit_count() % 2 else 1)
                         for v in range(n)) / n for a in range(n)]
            osc = max(values) - min(values)
            l1 = sum(abs(a) for a in coeff[1:])
            assert 4 * l1 * l1 <= (n - 1) * osc * osc
            assert sum(a * a for a in coeff[1:]) <= osc * osc / 4
            walsh_checks += 1
    return {"exact_group_any_active_identities": checks,
            "exact_walsh_oscillation_l1_squared_checks": walsh_checks,
            "maximum_character_rank": 4}


def filling_and_marker_cover_checks():
    rng = random.Random(4192026)
    cases = 0
    detected = 0
    for _ in range(256):
        n = rng.randrange(1, 7)
        fillings = [rng.randrange(1, 16) for _ in range(n)]
        drows = []
        tbits = []
        for f in fillings:
            row = 0
            for i in range(4):
                if f >> i & 1:
                    row ^= ROWS[i]
            drows.append(row)
            tbits.append(f & 1)
        active = rng.randrange(1 << n)
        selected = [j for j in range(n) if active >> j & 1]
        d = [drows[j] for j in selected]
        aug = [drows[j] | (tbits[j] << EDGE_COUNT) for j in selected]
        event = rank(aug) > rank(d)
        if event:
            witness = None
            for y in range(1 << len(selected)):
                boundary = 0
                chain = 0
                for a, j in enumerate(selected):
                    if y >> a & 1:
                        boundary ^= drows[j]
                        chain ^= fillings[j]
                if not boundary and chain & 1:
                    witness = chain
                    break
            assert witness == 15
            marker_mask = active
            cover_owner_check(marker_mask, fillings)
            detected += 1
        cases += 1
    # A disconnected footprint is permitted; the owner-graph proof still works.
    footprints = [9, 6]
    assert not (FACE_EDGES[0] & FACE_EDGES[3])
    cover_owner_check(3, footprints)
    return {"general_filling_detection_cases": cases, "detected_cases": detected,
            "disconnected_footprint_control_passed": True,
            "underlying_geometry": "a 23 plane in an actual 2^4 cubical torus"}


def necessary_condition_countercontrols():
    r = F(1, 100)
    c = F(4, 5)  # tanh(log 3)
    A = 4
    # Common-q Bernoulli Y controls every one-face bad marker simultaneously.
    actual = r * c ** A
    false_product = r ** A
    assert actual > false_product
    # One twist-only interaction has filling equal to the full closed 23 plane.
    # Replacing that footprint by a single intersecting face loses its topology.
    twist_detection = r * c
    wrong_small_patch_tree_bound = r * 2 / (2 ** A)
    assert twist_detection > wrong_small_patch_tree_bound
    # Absorbing bit-independent partition growth changes the common q marginal.
    prior = F(1, 100)
    Zfast = F(5, 3) ** 8
    actual_q = prior * Zfast / (1 - prior + prior * Zfast)
    assert actual_q > prior
    # Same auxiliary bit used for G and C: marginal bounds do not factor.
    shared = F(1, 10)
    assert shared > shared * shared
    return {
        "marginals_not_joint_bad_bound": {"each_bad_marginal": str(r), "all_bad_probability": str(r),
            "actual_center_detection": str(actual), "false_product_of_bad_marginals": str(false_product),
            "model": "one common q bit switches four plaquette couplings between 0 and log 3"},
        "intersecting_patch_does_not_cover_extended_filling": {"filling_area": A, "wrong_patch_area": 1,
            "actual_twist_only_detection": str(twist_detection), "wrong_footprint_tree_bound": str(wrong_small_patch_tree_bound)},
        "one_patch_cannot_be_charged_once_per_face": {"one_bad_patch_probability": str(r),
            "probability_of_its_four_faces_being_covered": str(r), "false_independent_face_probability": str(r ** A)},
        "actual_q_law_not_bare_background": {"bare_q_bad_probability": str(prior),
            "relative_partition_weight": str(Zfast), "actual_common_q_bad_probability": str(actual_q)},
        "bad_events_must_precede_auxiliary_uniforms": {"marginal_G_and_C": str(shared),
            "joint_when_using_same_bit": str(shared), "false_factorized_joint": str(shared ** 2)}}


def volume_without_global_good():
    # Each face has an independent bad mark with probability 1/1000 and an
    # independent good marker with the same probability. alpha=kappa=log 2.
    p = r = F(1, 1000)
    H = 6 * (p + r) * 4
    assert H <= F(1, 8)  # <= log(2)/4, certified without floating logs.
    assert 2 * 999 ** 1000 < 1000 ** 1000
    rows = []
    for N in (4, 8, 12):
        face_count = 6 * N ** 4
        # (1-r)^face_count <= 2^-floor(face_count/1000).
        any_bad_lower = 1 - F(1, 2 ** (face_count // 1000))
        root_sum = N ** 2 * (p + r) * 4
        detector_upper = root_sum / 2 ** (N ** 2)
        rows.append({"N": N, "total_plaquettes": face_count,
                     "probability_any_bad_lower_bound": str(any_bad_lower),
                     "detector_upper_bound": str(detector_upper),
                     "detector_upper_decimal": float(detector_upper)})
    return {"local_incidence_H": str(H), "certified_H_upper": "1/8 <= log(2)/4",
            "exponents": "alpha=kappa=log 2", "rows": rows,
            "scope": "independent marker model satisfying the theorem, not a Wilson RG trajectory"}


def main():
    if not __debug__:
        raise RuntimeError("Run without -O: assertions are part of these controls")
    rb = F(1, 500)
    # Actual marginals 1/1000, with positive correlation; joint <= rb^2.
    both = F(3, 2000000)
    single = F(1, 1000) - both
    qlaw = {0: 1 - 2 * single - both, 1: single, 2: single, 3: both}
    output = {
        "scope": "Exact finite algebra and dependent-marker probability controls; no interacting SU2 or RG estimate",
        "coupling_controls": [exact_coupling_case((3, 6), qlaw, (rb, rb)),
                              exact_coupling_case((9, 6), qlaw, (rb, rb))],
        "grouped_walsh_controls": grouped_activation_checks(),
        "topological_cover_controls": filling_and_marker_cover_checks(),
        "necessary_condition_countercontrols": necessary_condition_countercontrols(),
        "volume_limit_without_global_good": volume_without_global_good()}
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
