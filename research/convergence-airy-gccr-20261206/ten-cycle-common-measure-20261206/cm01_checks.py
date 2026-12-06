"""Exact controls for CM01; standard library only, no Wilson sampling."""
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial, ceil, isqrt, log10
import json
import random

if not __debug__:
    raise RuntimeError("Assertions must remain enabled.")


def qmul(a, b):
    w, x, y, z = a
    W, X, Y, Z = b
    return (w*W-x*X-y*Y-z*Z, w*X+x*W+y*Z-z*Y,
            w*Y-x*Z+y*W+z*X, w*Z+x*Y-y*X+z*W)


def conj(q):
    return (q[0], -q[1], -q[2], -q[3])


def rational_quaternion(rng):
    v = [F(rng.randrange(-3, 4), rng.randrange(1, 4)) for _ in range(3)]
    s = sum(t*t for t in v)
    q = ((1-s)/(1+s), *(2*t/(1+s) for t in v))
    assert sum(t*t for t in q) == 1
    return q


def exp_upper(x, n):
    x = F(x)
    assert x >= 0 and x < n+1
    term = total = F(1)
    for k in range(1, n+1):
        term *= x/k
        total += term
    ratio = x/(n+1)
    return total+term*ratio/(1-ratio)


def log3_interval(n=64):
    z = F(1, 2)
    lo = 2*sum((z**(2*k+1)/(2*k+1) for k in range(n)), F())
    tail = 2*z**(2*n+1)/((2*n+1)*(1-z*z))
    return lo, lo+tail


def sqrt_upper(x, scale=10**8):
    x = F(x)
    z = (x.numerator*scale*scale+x.denominator-1)//x.denominator
    k = isqrt(z)
    if k*k < z:
        k += 1
    out = F(k, scale)
    assert out*out >= x
    return out


def bessel_partition_lower(kappa, n=128):
    """Z=2 I1(kappa)/kappa = sum kappa^(2m)/(4^m m! (m+1)!)."""
    kappa = F(kappa)
    term = total = F(1)
    for m in range(1, n+1):
        term *= kappa*kappa/(4*m*(m+1))
        total += term
    return total


def staple_controls():
    rng = random.Random(8101)
    sites = list(product(range(2), repeat=4))
    edges = [(x, mu) for x in sites for mu in range(4)]
    index = {e:i for i,e in enumerate(edges)}
    def shift(x, mu):
        y = list(x); y[mu] ^= 1
        return tuple(y)
    faces = []
    for x in sites:
        for mu, nu in combinations(range(4), 2):
            faces.append(((index[(x, mu)], 1),
                          (index[(shift(x, mu), nu)], 1),
                          (index[(shift(x, nu), mu)], -1),
                          (index[(x, nu)], -1)))
    U = [rational_quaternion(rng) for _ in edges]
    signs = [rng.choice((-1, 1)) for _ in faces]
    beta = F(23, 10)
    basis = [tuple(F(int(i == j)) for i in range(4)) for j in range(4)]
    def face_value(face, free, trial):
        q = basis[0]
        for e, orientation in face:
            v = trial if e == free else U[e]
            q = qmul(q, v if orientation > 0 else conj(v))
        return q[0]
    checks = 0
    for e in range(len(edges)):
        touched = [i for i, face in enumerate(faces) if any(j == e for j, _ in face)]
        assert len(touched) == 6
        assert all(sum(j == e for j, _ in faces[i]) == 1 for i in touched)
        coeff = [F()]*4
        for i in touched:
            hi = [signs[i]*beta*face_value(faces[i], e, u) for u in basis]
            assert sum(x*x for x in hi) == beta*beta
            coeff = [a+b for a,b in zip(coeff, hi)]
        assert sum(x*x for x in coeff) <= (6*beta)**2
        for _ in range(2):
            trial = rational_quaternion(rng)
            direct = sum(signs[i]*beta*face_value(faces[i], e, trial) for i in touched)
            assert direct == sum(h*u for h,u in zip(coeff, trial))
            checks += 1
    return {"geometry":[2,2,2,2],"positive_links":len(edges),"plaquettes":len(faces),
            "exact_conditional_linear_action_checks":checks,
            "six_distinct_incident_plaquettes_per_link":True,
            "exact_staple_norm_ceiling":"6 beta",
            "scope":"fixed rational quaternion configurations and arbitrary plaquette signs; no ensemble sampling"}


def density_controls():
    out = []
    for k in map(F, ["0", ".25", "1", "6", "13.8", "32", "96"]):
        n = max(128, 4*ceil(k)+32)
        e_hi = exp_upper(k, n)
        z_lo = bessel_partition_lower(k, n)
        density_hi = e_hi/z_lo
        poly_hi = 32*(1+k)*sqrt_upper(1+k)
        assert density_hi <= poly_hi
        out.append({"kappa":str(k),"terms":n,
                    "positive_series_and_polynomial_ceiling":"PASS"})
    # The elementary proof's round constant: e < 25/9 and pi < 22/7.
    assert exp_upper(F(1), 24) < F(25, 9)
    assert 6*F(22, 7)*F(5, 3) < 32
    return out


def simplex_controls():
    # Exact polynomial-in-L recursion, no quadrature:
    # V_K(L)=int_0^L 2d V_(K-1)(L-d) dd.
    coefficient = F(1)
    records = []
    for k in range(1, 17):
        coefficient *= F(2, (2*k-1)*(2*k))
        assert coefficient == F(2**k, factorial(2*k))
        records.append({"chords":k,"simplex_coefficient":str(coefficient)})
    return records


def main():
    beta, V, K, L = F(23, 10), 128, 257, F(11, 46)
    assert K == 2*V+1
    assert log3_interval()[1] < F(11, 10)
    assert L*beta == F(11, 20)
    q = 1+6*beta
    assert F(77, 20)**2 >= q
    D = 32*q*F(77, 20)
    assert D == F(45584, 25)
    net = ceil(16*K*K/(L*L))
    assert net == 18480620
    bound = 6**(V-1)*net*(8*D)**K*L**(2*K)/factorial(2*K)
    assert bound < F(1, 10**300)
    print(json.dumps({
        "status":"EXACT-FINITE-CERTIFICATE",
        "cycle":"CM01",
        "baseline":"15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9",
        "actual_cell_staples":staple_controls(),
        "density_series_controls":density_controls(),
        "simplex_controls":simplex_controls(),
        "optimized_tree_axis_probability":{
            "beta":str(beta),"V":V,"K":K,"L_upper":str(L),
            "density_upper":str(D),"axis_net_upper":net,
            "tree_count_upper":"6^127","target_local_ratio":"1/2",
            "probability_strictly_less_than":"10^-300",
            "rational_comparison_passed":True,
            "bound_numerator_digits":len(str(bound.numerator)),
            "bound_denominator_digits":len(str(bound.denominator)),
            "diagnostic_log10":log10(bound.numerator)-log10(bound.denominator),
            "diagnostic_not_used_for_acceptance":True},
        "scope":"CM01 explicit actual-law probability bound under its fine Wilson/even-mixture hypotheses; geometric proof still separately reviewed. No Monte Carlo, no weak-coupling mass gap, no assertion that the kernel contracts only on this certificate event."
    },indent=2))


if __name__ == "__main__":
    main()
