"""Exact plane/shell/clone comparison, followed by a continuum Gaussian control."""
from fractions import Fraction as F
import json
from math import exp, sin, sinh, sqrt

import numpy as np
from scipy.special import ive, kve, roots_hermitenorm


def finite_transfer():
    # Strictly positive symmetric transfer with positive spectrum, on ten sites.
    transfer = np.array([[7, 2, 1], [2, 5, 2], [1, 2, 4]], dtype=object)
    powers = [np.linalg.matrix_power(transfer, k) for k in range(11)]
    z = int(np.trace(powers[10]))
    states = range(3)
    observed = [F(-1), F(1, 3), F(3, 4)]
    def c(k):
        return sum(observed[u]*observed[v]*powers[k][u, v]*powers[10-k][v, u]
                   for u in states for v in states) / z
    q = c(4) - 2*c(5) + c(6)
    # The two reflecting planes are at 0 and 5. The closed boundary Y
    # at sites 1,4 encloses the difference at 2,3.
    joint = {(a, b, u, v): F(transfer[a, u]*powers[3][u, v]*transfer[v, b]*powers[5][b, a], z)
             for a in states for b in states for u in states for v in states}
    assert sum(joint.values()) == 1
    inner_means = {}
    residual = F(0)
    fixed_u = F(0)
    gram = [[F(0) for _ in range(3)] for _ in range(3)]
    coeff = (F(0), F(-1, 2), F(3, 2))
    for u in states:
        for v in states:
            roots = [(i, j) for i in states for j in states]
            law = { (i, j): F(transfer[u, i]*transfer[i, j]*transfer[j, v], powers[3][u, v])
                   for i, j in roots}
            root_mass = sum(joint[a, b, u, v] for a in states for b in states)
            values = [{(i, j): observed[i]-observed[j] for i, j in roots}]
            mean = sum(law[x]*values[0][x] for x in roots)
            inner_means[u, v] = mean
            # One ordered conditional heat bath sweep, first site i and then site j.
            def next_values(current):
                return {(i, j): sum(F(transfer[u, k]*transfer[k, j], powers[2][u, j])
                                    * F(transfer[k, l]*transfer[l, v], powers[2][k, v])*current[k, l]
                                    for k, l in roots) for i, j in roots}
            for _ in range(2):
                values.append(next_values(values[-1]))
            assert all(sum(law[x]*value[x] for x in roots) == mean for value in values)
            for x in roots:
                weight = root_mass*law[x]
                conditional = sum(a*vstep[x] for a, vstep in zip(coeff, values))
                fixed_u += weight*conditional**2
                residual += weight*(conditional-mean)**2
                for p in range(3):
                    for j in range(3):
                        gram[p][j] += weight*values[p][x]*values[j][x]
    shell = sum(mass*inner_means[u, v]**2 for (a, b, u, v), mass in joint.items())
    plane = F(0)
    wall_residual = F(0)
    for a in states:
        for b in states:
            prob = sum(joint[a, b, u, v] for u in states for v in states)
            wall_mean = sum(joint[a, b, u, v]*inner_means[u, v]
                            for u in states for v in states) / prob
            plane += prob*wall_mean**2
            wall_residual += sum(joint[a, b, u, v]*(inner_means[u, v]-wall_mean)**2
                                 for u in states for v in states)
    assert plane == q and shell == q + wall_residual
    assert fixed_u == shell + residual
    assert fixed_u == sum(coeff[i]*coeff[j]*gram[i][j] for i in range(3) for j in range(3))
    assert gram[2][2] <= gram[1][1] <= gram[0][0]
    distance = gram[1][1] - 2*gram[1][2] + gram[2][2]
    weight_one = (gram[2][2] - gram[1][2]) / distance
    minimum = gram[2][2] - (gram[2][2] - gram[1][2])**2 / distance
    assert shell <= minimum <= gram[2][2]
    return dict(plane_curvature_exact=str(q), plane=float(q), shell=float(shell),
                boundary_loss=float(wall_residual), clone_diagonal=[float(gram[i][i]) for i in range(3)],
                signed_filter=float(fixed_u), signed_filter_residual=float(residual),
                optimum_two_depths=float(minimum), optimum_depth_one_weight=float(weight_one))


def scalar_control(mass, radius):
    # Unit inner radius and fixed normalized angular zero mode. The frequency of sin is one.
    if mass == 0:
        rho2 = radius**-2
    else:
        rho2 = (ive(1, mass)/kve(1, mass)) * (kve(1, mass*radius)/ive(1, mass*radius))
        rho2 *= exp(-2*mass*(radius-1))
    variance = exp(-1)*sinh(rho2)
    even_variance = 2*exp(-1)*sinh(rho2/2)**2
    nodes, weights = roots_hermitenorm(64)
    delta = 0.0
    for y, weight in zip(nodes, weights / sqrt(2*np.pi)):
        b = exp(-(1-rho2)/2)*sin(sqrt(rho2)*y)
        delta += weight*b*b/(1+sqrt(1-b*b))
    deficit = delta*(1-delta/2)
    if not variance*(0.5-1e-12) <= deficit <= (variance-variance**2/2)*(1+1e-12):
        raise ArithmeticError("one-bit bounds failed")
    return dict(radius=radius, odd_variance=variance, even_variance=even_variance,
                swap_deficit=deficit, deficit_to_odd=deficit/variance)


if __name__ == "__main__":
    print(json.dumps(dict(transfer=finite_transfer(),
                          gaussian={str(m): [scalar_control(m, r) for r in (2., 4., 8., 16.)]
                                    for m in (0., 1.)}), indent=2, allow_nan=False))
