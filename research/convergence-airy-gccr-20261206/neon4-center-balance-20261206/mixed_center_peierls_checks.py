"""Exact controls for mixed center-active laws and weighted witness bounds.

No Wilson Monte Carlo or effective RG coupling is fitted here. Run without -O.
The calibration is an analytic sufficient bound on the actual finite Wilson
law, obtained from p_active <= 2 beta and the independently proved animal bound.
"""
from fractions import Fraction as F
from itertools import product
from decimal import Decimal, localcontext, ROUND_CEILING
import json, math, random

def rank_bits(rows):
    piv = {}
    for a in rows:
        while a:
            p = a.bit_length()-1
            if p in piv:
                a ^= piv[p]
            else:
                piv[p] = a
                break
    return len(piv)

def detecting(mask, rows, twist, n):
    ids = [i for i in range(len(rows)) if mask >> i & 1]
    return rank_bits([rows[i] | twist[i] << n for i in ids]) > rank_bits([rows[i] for i in ids])

def active_controls():
    rng = random.Random(2026120604)
    inclusion_checks = 0
    case_count = 16
    records = []
    for case in range(case_count):
        n, m = 3, 5
        rows = [rng.randrange(1 << n) for _ in range(m)]
        twist = [rng.randrange(2) for _ in range(m)]
        qdata = []
        for q in range(3):
            qdata.append((F(rng.randrange(1, 20), rng.randrange(1, 8)),
                          [F(rng.randrange(4, 9), 4) for _ in range(m)],
                          [rng.randrange(2) for _ in range(m)]))
        pbar = [max(1-r[i]**-2 for _, r, _ in qdata) for i in range(m)]
        latent = []
        for weight, rs, zs in qdata:
            for x in range(1 << (n+1)):
                match = [((rows[i] & x).bit_count() + twist[i]*(x >> n) + zs[i]) % 2 == 0 for i in range(m)]
                w = weight * math.prod(rs[i] if match[i] else 1/rs[i] for i in range(m))
                ps = [1-rs[i]**-2 if match[i] else F(0) for i in range(m)]
                latent.append((w, x >> n, ps))
        normal = sum(w for w, _, _ in latent)
        distribution = [F(0) for _ in range(1 << m)]
        det_bias = F(0)
        direct_bias = sum(w*(1-2*bit) for w, bit, _ in latent)/normal
        for w, bit, ps in latent:
            for mask in range(1 << m):
                conditional = math.prod(ps[i] if mask >> i & 1 else 1-ps[i] for i in range(m))
                mass = w*conditional/normal
                distribution[mask] += mass
                if detecting(mask, rows, twist, n):
                    det_bias += mass*(1-2*bit)
        assert sum(distribution) == 1
        assert det_bias == direct_bias
        for included in range(1 << m):
            actual = sum(distribution[b] for b in range(1 << m) if b & included == included)
            upper = math.prod(pbar[i] for i in range(m) if included >> i & 1)
            assert actual <= upper
            inclusion_checks += 1
        pdet = sum(distribution[b] for b in range(1 << m) if detecting(b, rows, twist, n))
        independent_det = sum(
            math.prod(pbar[i] if b >> i & 1 else 1-pbar[i] for i in range(m))
            for b in range(1 << m) if detecting(b, rows, twist, n))
        assert abs(direct_bias) <= pdet <= independent_det
        records.append({"case":case, "bias":str(direct_bias),
                        "detection":str(pdet), "independent_envelope":str(independent_det)})
    # A pure twist interaction cannot be hidden in a common center-blind background.
    z0, z1 = F(2), F(1,2)
    pure_twist_bias = (z0-z1)/(z0+z1)
    assert pure_twist_bias == F(3,5)
    return {"cases":case_count, "mixed_background_states_per_case":3,
            "joint_inclusion_checks":inclusion_checks,
            "exact_bias_and_monotone_detection_checks":case_count,
            "pure_twist_counterexample_bias":str(pure_twist_bias),
            "records":records}

def is_connected(mask, adjacency):
    if not mask:
        return False
    first = (mask & -mask).bit_length()-1
    seen, frontier = 1 << first, 1 << first
    while frontier:
        bit = frontier & -frontier
        frontier ^= bit
        vertex = bit.bit_length()-1
        new = adjacency[vertex] & mask & ~seen
        seen |= new
        frontier |= new
    return seen == mask

def weighted_animal_controls():
    rng = random.Random(64061)
    graphs = roots = connected_sets = 0
    for n in range(1, 9):
        for kind in range(12):
            adjacency = [0 for _ in range(n)]
            for a in range(n):
                for b in range(a+1, n):
                    edge = (b == a+1) if kind == 0 else ((b == a+1 or (a == 0 and b == n-1)) if kind == 1 else (True if kind == 2 else rng.random() < kind/12))
                    if edge:
                        adjacency[a] |= 1 << b
                        adjacency[b] |= 1 << a
            degree = max((a.bit_count() for a in adjacency), default=0)
            v = [F(rng.randrange(1,6), 15*max(1,degree)) for _ in range(n)]
            for a in range(n):
                neighbor_sum = sum(v[b] for b in range(n) if adjacency[a] >> b & 1)
                assert neighbor_sum <= F(1,3)
                assert math.prod(1+2*v[b] for b in range(n) if adjacency[a] >> b & 1) <= 2
            totals = [F(0) for _ in range(n)]
            for mask in range(1, 1 << n):
                if is_connected(mask, adjacency):
                    connected_sets += 1
                    weight = math.prod(v[b] for b in range(n) if mask >> b & 1)
                    for b in range(n):
                        if mask >> b & 1:
                            totals[b] += weight
            for a in range(n):
                assert totals[a] <= 2*v[a]
                roots += 1
            graphs += 1
    return {"graphs":graphs, "rooted_sum_checks":roots,
            "connected_sets_enumerated":connected_sets,
            "criterion":"sum_neighbor v <= 1/3; rooted connected sum <= 2v"}

def cell_rows(L):
    N = (L,)*4
    xs = list(product(range(L), repeat=4))
    edges = {(x,mu):i for i,(x,mu) in enumerate(product(xs,range(4)))}
    E = len(edges)
    def plus(x,mu):
        y = list(x);y[mu] = (y[mu]+1)%L
        return tuple(y)
    rows, tw, labels = [], [], []
    for x in xs:
        for i in range(4):
            for j in range(i+1,4):
                row = (1 << edges[x,i]) ^ (1 << edges[plus(x,i),j]) ^ (1 << edges[plus(x,j),i]) ^ (1 << edges[x,j])
                seam = int(x[i] == L-1 and x[j] == L-1)
                if i == 0:
                    row |= seam << (E+j-1)
                rows.append(row)
                tw.append(row | ((seam and i == 2 and j == 3) << (E+3)))
                labels.append((x,i,j))
    return rows, tw, labels

def vanishing_marginal_countercontrol():
    out = []
    for L in (2,3,4):
        rows, tw, labels = cell_rows(L)
        assert rank_bits(tw) == rank_bits(rows)+1
        deletion_count = None
        for a,b in product(range(L),repeat=2):
            keep = [not (i == 2 and j == 3 and x[2] == a and x[3] == b) for x,i,j in labels]
            assert rank_bits([r for r,k in zip(rows,keep) if k]) == rank_bits([r for r,k in zip(tw,keep) if k])
            count = len(keep)-sum(keep)
            assert count == L*L
            deletion_count = count
        out.append({"L":L, "random_cut_positions":L*L,
                    "inactive_23_face_marginal":str(F(1,L*L)),
                    "deleted_faces_per_sample":deletion_count,
                    "detection_probability":0,
                    "scope":"correlated deletion law, not a Wilson sample"})
    return out

def upper_decimal(value):
    with localcontext() as c:
        c.prec = 28
        c.rounding = ROUND_CEILING
        return str(Decimal(value.numerator)/Decimal(value.denominator))

def rational_wilson_gates():
    Np, A, degree = 3072, 16, 20
    target = F(1,40000)
    out = []
    for beta in [F(1,1000),F(1,500),F(1,400),F(1,320),F(1,300)]:
        p = 2*beta
        Q = 1/(3*degree*p)
        assert Q > 1 and degree*p*Q == F(1,3)
        bound = 2*Np*p*Q**(1-A)
        old = Np*p*(80*p)**(A-1)/(1-80*p) if 80*p < 1 else None
        out.append({"beta":str(beta), "activity_upper":str(p), "Q":str(Q),
                    "new_bias_upper_exact":str(bound),
                    "new_bias_upper_decimal":upper_decimal(bound),
                    "new_odd_probability_upper_exact":str(bound/(1+bound)),
                    "new_odd_probability_upper_decimal":upper_decimal(bound/(1+bound)),
                    "prior_80_animal_bias_upper_exact":str(old) if old is not None else None,
                    "passes_stricter_bias_target_1_over_40000":bound <= target})
    return {"geometry":[8,4,4,4], "Np":Np, "minimal_area":A,
            "maximum_face_degree":degree, "target_exact":str(target),
            "scope":"actual finite Wilson analytic sufficient bound; arbitrary common center-blind background also allowed",
            "cases":out}

def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    result = {"evidence":"Exact Fraction and GF(2) controls; no Monte Carlo or RG-flow measurement",
              "mixed_active":active_controls(),
              "weighted_animals":weighted_animal_controls(),
              "vanishing_marginal_counterexample":vanishing_marginal_countercontrol(),
              "finite_wilson_gates":rational_wilson_gates()}
    print(json.dumps(result,indent=2)+"\n",end="")

if __name__ == "__main__":
    main()
