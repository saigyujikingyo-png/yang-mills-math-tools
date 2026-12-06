"""Exact finite controls for neutral temporal projection and double covers.

The full closed-surface enumeration is a Z2 control, not an SU(2) simulation.
SU(2) coefficient checks combine exact cellular geometry and proved Haar
character identities. No continuum or weak-coupling estimate is asserted.
"""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import hashlib
import importlib.util
import json

if not __debug__:
    raise RuntimeError("Run without Python optimization")

reference = Path(__file__).resolve().parent.parent / 'event-rg-20261206/wilson_double_winding_checks.py'
if not reference.is_file():
    reference = Path.cwd() / 'research/convergence-airy-gccr-20261206/event-rg-20261206/wilson_double_winding_checks.py'
assert hashlib.sha256(reference.read_bytes()).hexdigest() == '31b1a7fc20641e4ca83046923e41a8184dfbc9d3d85a25c615690a1d78b83e1e'
spec = importlib.util.spec_from_file_location('reference_winding', reference)
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)


def temporal_masks(t):
    return [sum(1 << i for i, (x, mu, nu) in enumerate(t.faces)
                if mu == 0 and nu == j and x[0] == x[j] == 0)
            for j in (1, 2)]


def charge(mask, ts):
    return sum(((mask & t).bit_count() % 2) << j for j, t in enumerate(ts))


def neutral_z2(t):
    basis, rank = ref.kernel_basis(t.boundaries)
    p = [[0] * (len(t.faces) + 1) for _ in range(2)]
    cur = count = 0
    ts = temporal_masks(t)
    for i in range(1 << len(basis)):
        if i:
            cur ^= basis[(i & -i).bit_length() - 1]
        if charge(cur, ts):
            continue
        count += 1
        n = cur.bit_count()
        p[0][n] += 1
        p[1][n] += (-1) ** ((cur & t.twist_mask).bit_count() % 2)
    return p, {'dims': t.dims, 'enumerated_closed_surfaces': 1 << len(basis),
               'neutral_surfaces': count, 'boundary_rank': rank}


def support_topology(t, mask):
    face_ids = list(ref.bits(mask))
    incidence = {}
    vs = set()
    for j in face_ids:
        x, mu, nu = t.faces[j]
        edges = [(x, mu, 1), (t.shift(x, mu), nu, 1),
                 (t.shift(x, nu), mu, -1), (x, nu, -1)]
        for v, d, sign in edges:
            e = t.ei[(v, d)]
            incidence.setdefault(e, []).append((j, sign))
            vs.update((v, t.shift(v, d)))
    assert all(len(a) == 2 for a in incidence.values())
    adj = {j: [] for j in face_ids}
    for (a, sa), (b, sb) in incidence.values():
        adj[a].append((b, -sa * sb))
        adj[b].append((a, -sa * sb))
    colors = {face_ids[0]: 1}
    stack = [face_ids[0]]
    orientable = True
    while stack:
        a = stack.pop()
        for b, sign in adj[a]:
            expect = colors[a] * sign
            if b in colors:
                orientable &= colors[b] == expect
            else:
                colors[b] = expect
                stack.append(b)
    return {'connected': len(colors) == len(face_ids),
            'orientable': bool(orientable),
            'euler': len(vs) - len(incidence) + len(face_ids)}


def witnesses(base, cover):
    s = [j for j, (x, mu, nu) in enumerate(base.faces) if x[0] == 0 and (mu, nu) == (1, 2)]
    r = [[j for j, (x, mu, nu) in enumerate(base.faces) if x[2] == a and (mu, nu) == (0, 1)] for a in (0, 1)]
    groups = [s] + r
    n = sum(map(len, groups))
    whole = sum(1 << j for group in groups for j in group)
    closed_masks = []
    neutral_masks = []
    ids = [j for group in groups for j in group]
    for choice in range(1 << n):
        mask = sum(1 << ids[i] for i in ref.bits(choice))
        if not base.boundary(mask):
            closed_masks.append(mask)
            if not charge(mask, temporal_masks(base)):
                neutral_masks.append(mask)
    group_masks = [sum(1 << j for j in group) for group in groups]
    assert set(closed_masks) == {sum(g for j, g in enumerate(group_masks) if x >> j & 1) for x in range(8)}
    assert set(neutral_masks) == {0, group_masks[0], group_masks[1] | group_masks[2], whole}
    choices = []
    for j in ids:
        x, mu, nu = base.faces[j]
        choices.append([cover.fi[((x[0] + sheet * base.dims[0], x[1], x[2]), mu, nu)] for sheet in (0, 1)])
    closed = neutral = 0
    records = []
    for assignment in product((0, 1), repeat=n):
        mask = sum(1 << choices[i][sheet] for i, sheet in enumerate(assignment))
        if cover.boundary(mask):
            continue
        closed += 1
        topology = support_topology(cover, mask)
        assert topology['connected'] and topology['euler'] == 0 and topology['orientable']
        _, rk = ref.kernel_basis([cover.boundaries[j] for j in ref.bits(mask)])
        assert rk == n - 1  # no proper nonempty center-closed face subset
        neutral += charge(mask, temporal_masks(cover)) == 0
        records.append({'lift_assignment': list(assignment), 'electric_charge': charge(mask, temporal_masks(cover)), **topology})
    assert closed == 8 and neutral == 4
    scale = F(1, 4 ** n)
    # S|C1,C2 gives chi(H1)^2 chi(H2)^2; each R adds chi(Hj)^2.
    # Integral chi^2 = 1 and integral chi^4 = 2, with normalized Haar.
    neutral_full_moment = 4 * scale
    neutral_proper_partition = scale
    neutral_cumulant = neutral_full_moment - neutral_proper_partition
    neutral_double_difference = 4 * neutral_cumulant - 2 * neutral * scale
    assert neutral_cumulant == 3 * scale
    assert neutral_double_difference == F(1, 4194304)
    # One temporal torus is electric-odd: every neutral cumulant block
    # containing it vanishes. Its original 1/16384 term is thus removed.
    one_torus_neutral_coefficient = F(0)
    return {'areas': list(map(len, groups)), 'base_closed_subsets': len(closed_masks),
            'base_neutral_subsets': len(neutral_masks), 'cover_assignments': 1 << n,
            'closed_cover_assignments': closed, 'neutral_cover_assignments': neutral,
            'neutral_SU2_cumulant': str(neutral_cumulant),
            'neutral_SU2_mixed_coefficient': str(neutral_double_difference),
            'one_temporal_torus_neutral_coefficient': str(one_torus_neutral_coefficient),
            'cover_geometry_records': records}


def local_twist_removal(t):
    # Exhaust subsets of a chosen twelve-face window, then check every
    # time-good support admits link-sign removal for BOTH temporal twists.
    sample = list(range(12))
    count = 0
    for choice in range(1 << len(sample)):
        mask = sum(1 << sample[i] for i in ref.bits(choice))
        if t.odd_time_monodromy(mask):
            continue
        rows = [t.boundaries[j] for j in ref.bits(mask)]
        _, rk = ref.kernel_basis(rows)
        for ts in temporal_masks(t):
            augmented = [t.boundaries[j] | (((ts >> j) & 1) << len(t.edges)) for j in ref.bits(mask)]
            assert ref.kernel_basis(augmented)[1] == rk
            count += 1
    # A full temporal torus is a negative control: its own twist is not
    # removable by any signs on its links.
    r = sum(1 << j for j, (x, mu, nu) in enumerate(t.faces)
            if x[2] == 0 and (mu, nu) == (0, 1))
    rows = [t.boundaries[j] for j in ref.bits(r)]
    rk = ref.kernel_basis(rows)[1]
    ts = temporal_masks(t)[0]
    aug = [t.boundaries[j] | (((ts >> j) & 1) << len(t.edges)) for j in ref.bits(r)]
    assert t.odd_time_monodromy(r)
    assert ref.kernel_basis(aug)[1] == rk + 1
    return {'candidate_supports': 1 << len(sample), 'exact_twist_removal_rank_checks': count,
            'time_bad_nonremovable_control': 'PASS'}


def main():
    base, cover = ref.Torus((2, 2, 2)), ref.Torus((4, 2, 2))
    pp, bp = neutral_z2(base)
    qq, cp = neutral_z2(cover)
    order = 16
    lf = [ref.formal_log(p, order) for p in pp]
    lg = [ref.formal_log(p, order) for p in qq]
    diff = [2 * (lf[0][j] - lf[1][j]) - (lg[0][j] - lg[1][j]) for j in range(order + 1)]
    q = 4 + 2 * 2
    assert not any(diff[:q])
    result = {'scope': 'neutral finite-cellular controls; Z2 enumeration and SU2 character witness, no Monte Carlo',
              'reference_script_sha256': hashlib.sha256(reference.read_bytes()).hexdigest(),
              'Z2_base': bp, 'Z2_cover': cp,
              'Z2_neutral_mixed_tanh_series': ref.nonzero(diff),
              'twist_removal': local_twist_removal(base),
              'SU2_three_torus_witness': witnesses(base, cover)}
    # Exact neutral average polynomial on M independent but equally twisted
    # planes; no floating complex root computation is needed.
    neutral_polynomials = {}
    for m in (2, 4, 8, 16):
        p = [F(comb(m, j) * (1 + (-1)**j), 2) for j in range(m + 1)]
        assert all(p[j] == (comb(m, j) if j % 2 == 0 else 0) for j in range(m + 1))
        neutral_polynomials[str(m)] = ref.nonzero(p)
    assert neutral_polynomials['4'] == {'0': '1', '2': '6', '4': '1'}
    result['decoupled_plane_neutral_polynomials'] = neutral_polynomials
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
