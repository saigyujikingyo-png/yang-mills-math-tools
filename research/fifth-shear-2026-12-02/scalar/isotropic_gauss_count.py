"""Finite-box SU(2) spectral count, cubic degeneracies, and exact-sampling costs."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
import json
from math import comb, factorial, log
from pathlib import Path

from columns.certificate import bessel, exp_upper, lower, upper


BETA = F("2.299188")
BIPARTITE_BOUND = F("4.96e42")
TRACE_BOUND = F("2.127e42")
TARGET = F(13, 18)
FRONTIER = Path(__file__).resolve().parents[1] / "math_tools" / "frontier_2026"


def radial_moments(spins, degree):
    """Even moments of the length of a sum of independent uniform S^3 vectors."""
    moments = [1] + [0]*degree
    for _ in range(spins):
        rows = []
        for k in range(degree+1):
            coefficients = [comb(k+1, j)*comb(k+1, j+1)//(k+1) for j in range(k+1)]
            rows.append(sum(m*c for m, c in zip(moments, coefficients)))
        moments = rows
    return moments


def positive_log(x):
    """Rational bounds from the positive atanh series for x >= 1."""
    assert x >= 1
    z = (x-1)/(x+1)
    short = 2*sum(z**k/k for k in range(1, 49, 2))
    return lower(short), upper(short + 2*z**49/(49*(1-z*z)))


def magnetic_trial():
    comparison = F(3, 16)
    i1lo, i1hi = bessel(1, BETA)
    _, small_ihi = bessel(1, 4*comparison)
    unit_log_lo = positive_log(lower(2*i1lo/BETA))[0]
    small_log_hi = positive_log(upper(2*small_ihi/(4*comparison)))[1]
    face_mean = lower((128*unit_log_lo-48*small_log_hi)/(192*(BETA-comparison)))
    r1 = lower(bessel(2, BETA)[0]/i1hi)
    trial = lower(1+768*r1**4*face_mean**2)
    assert face_mean > F("0.18142606") and trial > F("2.33256")
    assert BIPARTITE_BOUND < TRACE_BOUND*trial
    return face_mean, trial


def complete_bipartite(degree=112):
    radial = radial_moments(6, degree)
    assert radial[:3] == [1, 6, 51]
    z = BETA**2/4
    # Each radial length is at most 6, hence the product of two lengths is at most 36.
    worst = z*36**2
    exact = sum(z**k*moment**2/(factorial(k)*factorial(k+1))
                for k, moment in enumerate(radial))
    k = degree+1
    ratio = worst/((k+1)*(k+2))
    assert ratio < 1
    tail = worst**k/(factorial(k)*factorial(k+1))/(1-ratio)
    low, high = lower(exact), upper(exact+tail)
    c_lo, c_hi = bessel(1, BETA)
    c_lo, c_hi = lower(2*c_lo/BETA), upper(2*c_hi/BETA)
    # D^3 = Z(K_6,6)^16 / c(beta)^576.  Test the outward endpoints without roots.
    assert high**16 < BIPARTITE_BOUND**3 * c_lo**576
    assert low**16 > F("4.95998e42")**3 * c_hi**576
    face_mean, trial = magnetic_trial()
    cuts = [F("0.003"), F("0.0092"), F("0.0096"), F("0.01")]
    tails = {str(cut): float(TRACE_BOUND*cut**23) for cut in cuts}
    middle = F("0.17661")
    assert TARGET*(1+middle+TRACE_BOUND*F("0.0096")**23)**2 < 1
    assert F("5.91e-44")**47*TRACE_BOUND**48 < 1
    return dict(complete_bipartite_interval=[str(low), str(high)],
                omitted_series_upper=float(tail), k66_degree=degree,
                bipartite_constant_bracket=[4.95998e42, 4.96e42],
                magnetic_plaquette_lower=float(face_mean), vacuum_trial_factor_lower=float(trial),
                trace_upper=float(TRACE_BOUND), thermal_tail_upper=tails,
                middle_budget_at_0096=str(middle), unconditional_purity_floor=5.91e-44)


def sector_orbits():
    labels = set(product(range(4), range(4), range(4), range(2), range(2), range(2)))
    counts = Counter()
    while labels:
        point = min(labels)
        orbit = {tuple((s[i]*point[p[i]]) % 4 for i in range(3)) +
                 tuple(point[3+p[i]] for i in range(3))
                 for p in permutations(range(3)) for s in product((-1, 1), repeat=3)}
        assert orbit <= labels
        labels -= orbit
        counts[len(orbit)] += 1
    assert counts == {1: 4, 3: 12, 6: 12, 8: 2, 12: 20, 24: 6}
    result = []
    for d in sorted(counts):
        def test(z):
            return (1+d*z*z) - TARGET*(1+d*z)**2
        lo, hi = F(0), F(1)
        for _ in range(70):
            mid = (lo+hi)/2
            if test(mid) >= 0:
                lo = mid
            else:
                hi = mid
        assert test(lo) >= 0 > test(hi)
        result.append(dict(multiplicity=d, orbits=counts[d], weight_threshold=float(hi),
                           gap_necessary=-log(float(hi))/24))
    assert (1+3*F(1, 16)**2)/(1+3*F(1, 16))**2 == F(259, 361) < TARGET
    return result


def seam_geometry(n):
    """At each endpoint enumerate every spatial, direct, and crossed face."""
    base = set(product(range(4), repeat=3))
    def shifted(x, axis):
        return tuple((v+(j == axis)) % 4 for j, v in enumerate(x))

    degree = [Counter(), Counter()]
    counts = [0, 0]
    for s, t, x in product(range(2), range(n), base):
        for i, j in ((0, 1), (0, 2), (1, 2)):
            face = [(s, t, x, i), (s, t, shifted(x, i), j),
                    (s, t, shifted(x, j), i), (s, t, x, j)]
            assert len(set(face)) == 4
            for end in range(2):
                degree[end].update(face)
                counts[end] += 1
        for i, end in product(range(3), range(2)):
            crossed = end == 1 and t == n-1
            to_sheet = 1-s if crossed else s
            time_link = 4 if crossed else 3
            face = [(s, t, x, time_link), (to_sheet, (t+1) % n, x, i),
                    (s, t, shifted(x, i), time_link), (s, t, x, i)]
            assert len(set(face)) == 4
            degree[end].update(face)
            counts[end] += 1
    assert counts == [768*n, 768*n]
    assert all(set(table.values()) == {6} for table in degree)
    variables = len(degree[0].keys() | degree[1].keys())
    assert variables == 512*n+128
    return dict(faces_per_endpoint=counts[0], interpolation_links=variables)


def seam_cost():
    beta6 = 6*BETA
    i1lo, i1hi = bessel(1, beta6)
    _, i2hi = bessel(2, beta6)
    exp6_lo = sum(beta6**k/factorial(k) for k in range(76))
    one_face_ceiling = upper(2*i1hi/(beta6*exp6_lo))
    assert one_face_ceiling < F(1, 64)
    face_count = seam_geometry(8)["faces_per_endpoint"]
    assert face_count//6 == 1024
    # Upper proposal cost by Jensen and a rational comparison e^(6 beta) < 2^(20380/1024).
    assert exp_upper(beta6)**1024 < 2**20380
    score_limit = 768*BETA
    variation = upper(score_limit*i2hi/i1lo)
    assert variation < F("1577.536")
    assert variation/20000 < F("0.078877")
    strata, delta = 2200000, F("0.08")
    variance = variation/strata + variation**2/(4*strata**2)
    tail_exponent = delta**2/(2*(variance+2*score_limit*delta/(3*strata)))
    assert tail_exponent > F("4.2")
    assert sum(F("4.2")**k/factorial(k) for k in range(31)) > F(200, 3)
    return dict(p8_geometry=seam_geometry(8), p24_geometry=seam_geometry(24),
                haar_face_factor_upper=float(one_face_ceiling),
                mean_Haar_proposals_power_of_2_bracket=[6144, 20380],
                variation_upper=float(variation), midpoint_10000_error=float(variation/20000),
                independent_exact_samples=strata, one_sided_accuracy=float(delta),
                bernstein_exponent_lower=float(tail_exponent))


def read_direct():
    from .midpoint_purity_seam import compute

    design = json.loads((FRONTIER/"purity-direct-design.json").read_text())
    archive = FRONTIER/"purity-direct-ladders.zip"
    assert design["short_period"] == 24 and design["sewn_period"] == 48
    assert F(design["coupling"]) == BETA and design["spatial_side"] == 4
    assert sha256(archive.read_bytes()).hexdigest() == "59d7f09d6af72bd7fea20fc1a47e1d82bbe34adaab39211eebfd5baa691ed716"
    result = compute(archive, design)
    stored = json.loads((FRONTIER/"purity-direct-seam.json").read_text())
    keys = ("log_estimate", "se_working", "one_sided_985_lower", "two_sided_95_raw",
            "min_adjacent_overlap", "min_roundtrips_per_label")
    for k in keys:
        if isinstance(stored[k], list):
            assert max(abs(a-b) for a,b in zip(result[k], stored[k], strict=True)) < 1e-10
        else:
            assert abs(result[k]-stored[k]) < 1e-10
    return {k:result[k] for k in keys}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", action="store_true", help="also read the independent 24-to-48 ladders")
    args = parser.parse_args()
    report = dict(trace=complete_bipartite(), sectors=sector_orbits(), costs=seam_cost())
    if args.direct:
        report["direct_long_circle"] = read_direct()
    print(json.dumps(report, indent=2))
