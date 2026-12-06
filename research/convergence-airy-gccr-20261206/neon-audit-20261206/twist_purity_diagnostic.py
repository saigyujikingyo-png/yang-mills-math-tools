"""Exact twist-eater algebra and a diagnostic oscillator-purity calculation.

The quaternion arithmetic is integral and exact. The free-mode sums use
floating arithmetic and are expressly diagnostic. No interacting Wilson
mass-gap or nonperturbative tunnelling rate is computed here.
"""

from itertools import product
from math import exp, expm1, fsum, log, log1p, pi, sqrt
import json


I = (1, 0, 0, 0)
# Quaternion q=(a,v) represents a I - i v.sigma, hence these are i sigma_i.
GAMMA = ((0, -1, 0, 0), (0, 0, -1, 0), (0, 0, 0, -1))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def scale(s, q):
    return tuple(s * x for x in q)


def mul(q, r):
    a, x, y, z = q
    b, u, v, w = r
    return (a*b-x*u-y*v-z*w,
            a*u+b*x+y*w-z*v,
            a*v+b*y+z*u-x*w,
            a*w+b*z+x*v-y*u)


def conj(q):
    return (q[0], -q[1], -q[2], -q[3])


def conjugate(g, q):
    return mul(mul(g, q), conj(g))


def triple(signs):
    return tuple(scale(s, g) for s, g in zip(signs, GAMMA))


def classify_sign_orbits():
    all_signs = list(product((-1, 1), repeat=3))
    records = []
    orbits = set()
    for signs in all_signs:
        h = triple(signs)
        for i in range(3):
            require(mul(h[i], conj(h[i])) == I, 'unitarity')
            for j in range(i):
                require(mul(h[i], h[j]) == scale(-1, mul(h[j], h[i])),
                        'pairwise anticommutation')
        invariant = mul(mul(h[0], h[1]), h[2])
        require(invariant == scale(signs[0]*signs[1]*signs[2], I),
                'winding-product invariant')
        orbit = []
        for g in (I,) + GAMMA:
            transformed = tuple(conjugate(g, x) for x in h)
            matched = tuple(next(s for s in (-1, 1) if x == scale(s, base))
                            for x, base in zip(transformed, GAMMA))
            orbit.append(matched)
        orbit = tuple(sorted(set(orbit)))
        require(len(orbit) == 4, 'four simultaneous-conjugacy partners')
        orbits.add(orbit)
        records.append({'signs':signs, 'half_trace_P1P2P3':invariant[0]})
    require(len(orbits) == 2, 'two gauge-inequivalent flat orbits')
    return {'sign_assignments': records,
            'simultaneous_conjugation_orbits':sorted(orbits),
            'number_of_orbits':len(orbits),
            'exact_gaussian_integer_algebra':True}


def lattice_zero_action(L, signs):
    h = triple(signs)

    def shift(x, mu):
        y = list(x); y[mu] = (y[mu]+1) % L
        return tuple(y)

    def link(x, mu):
        return h[mu-1] if mu and x[mu] == L-1 else I

    defects = 0
    plaquettes = 0
    for x in product(range(L), repeat=4):
        for mu in range(4):
            for nu in range(mu+1, 4):
                p = mul(mul(link(x, mu), link(shift(x, mu), nu)),
                        mul(conj(link(shift(x, nu), mu)), conj(link(x, nu))))
                z = -1 if mu and x[mu] == L-1 and x[nu] == L-1 else 1
                defects += 1-z*p[0]
                require(scale(z, p) == I, 'twisted plaquette must equal identity')
                plaquettes += 1
    require(defects == 0, 'zero classical Wilson action')
    return {'L':L, 'signs':signs, 'plaquettes_checked':plaquettes,
            'exact_action_divided_by_beta':defects}


def adjoint_boundary_signs():
    table = []
    for g in GAMMA:
        table.append([next(s for s in (-1, 1) if conjugate(g, a) == scale(s,a))
                      for a in GAMMA])
    require(table == [[1,-1,-1],[-1,1,-1],[-1,-1,1]], 'adjoint boundary signs')
    require(all(any(table[i][a] == -1 for i in range(3)) for a in range(3)),
            'no common invariant adjoint colour direction')
    return {'boundary_signs_direction_by_colour':table,
            'minimum_continuum_oscillator_energy_times_L':'pi*sqrt(2)',
            'minimum_scalar_lattice_Laplacian_eigenvalue':'8*sin(pi/(2*L))^2',
            'scope':'linearized continuous zero modes only; discrete vacua remain'}


def oscillator_purity(rho, cutoff):
    # Cubic symmetry: sum one colour, multiply by 3 colours and 2 polarisations.
    # All spatial momenta are counted, as appropriate for real bosonic fields.
    summands = []
    for n in product(range(-cutoff,cutoff+1), repeat=3):
        radius = sqrt(n[0]**2+(n[1]+0.5)**2+(n[2]+0.5)**2)
        q = exp(-2*pi*rho*radius)
        summands.append(6*(log1p(q)-log1p(-q)))
    psi = fsum(summands)
    return {'rho_T_over_L':rho,'integer_momentum_cutoff':cutoff,
            'one_well_oscillator_psi_float':psi,
            'two_identical_wells_psi_float':log(2)+psi,
            'two_well_identity':'psi_double=log(2)+psi_oscillator',
            'interval_certificate':False}


def split_doublet_diagnostic():
    target = 1/4097
    x = expm1(target)
    rmax = x/(1+sqrt(1-x*x))
    return {'target_psi_exact':'1/4097',
            'two_level_lower_bound':'g(exp(-T*Delta)); g(r)=2*log(1+r)-log(1+r^2)',
            'largest_allowed_exp_minus_T_Delta_float':rmax,
            'necessary_T_Delta_float':-log(rmax),
            'necessary_L_Delta_at_T_3L_float':-log(rmax)/3,
            'exact_degenerate_pair_psi_lower':'log(2)',
            'scope':'an exact spectral implication, not a calculation of Wilson Delta'}


def main():
    signs=list(product((-1,1),repeat=3))
    report={'algebra':classify_sign_orbits(),
            'lattice_action_checks':[lattice_zero_action(L,s) for L in (2,4) for s in signs],
            'adjoint_linearization':adjoint_boundary_signs(),
            'oscillator_diagnostics':[oscillator_purity(rho,N) for rho in (0.5,3.0) for N in (10,14)],
            'doublet_obstruction':split_doublet_diagnostic(),
            'interacting_finite_Wilson_exact_degeneracy_claimed':False,
            'nonperturbative_tunnelling_rate_computed':False}
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
