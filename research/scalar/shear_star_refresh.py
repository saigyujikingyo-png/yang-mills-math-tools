"""Tests of partial star refreshment, a single nonzero Wilson field, and the 13 shifts."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import cos, exp, pi, sin
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ive
from scipy.stats import t as student


def product_check():
    """Direct endpoint summation on two independently refreshed unbiased bits."""
    states = list(product((-1, 1), repeat=2))
    rates = [F(1, 2), F(3, 4)]
    kernel = [[(rates[0]/2 + (1-rates[0])*(u[0] == v[0])) *
               (rates[1]/2 + (1-rates[1])*(u[1] == v[1])) for v in states] for u in states]
    # The three nonconstant orthonormal tensor coordinates.
    features = [(a,b,a*b) for a,b in states]
    trial = [[F(0) for _ in range(3)] for _ in range(3)]
    for row in kernel:
        for l, left in enumerate(features):
            for r, right in enumerate(features):
                weight = row[l]*row[r]/8
                delta = [left[i]-right[i] for i in range(3)]
                for i,j in product(range(3), repeat=2):
                    trial[i][j] += weight*delta[i]*delta[j]
    assert trial == [[F(3,4),0,0], [0,F(15,16),0], [0,0,F(63,64)]]
    return [str(trial[i][i]) for i in range(3)]


def tilted_star(strength):
    """Exact integral formula evaluated by quadrature on one active spatial pair."""
    # Under Haar the polar angle has density 2 sin(theta)^2 / pi.
    def haar(theta):
        return 2*sin(theta)**2/pi

    def tilted(theta):
        return haar(theta)*exp(strength*(cos(theta)-1))

    minorant = 2*ive(1, strength)/strength
    numerical, _ = quad(tilted, 0, pi, epsabs=1e-13)
    assert abs(minorant-numerical) < 1e-13

    def acceptance(theta):
        cap = (theta-sin(2*theta)/2)/pi
        rest, _ = quad(tilted, theta, pi, epsabs=1e-13)
        return cap + rest*exp(strength*(1-cos(theta)))

    def transverse(theta):
        return tilted(theta)*sin(theta)**2

    var, _ = quad(transverse, 0, pi, epsabs=1e-13)
    residual, _ = quad(lambda t: transverse(t)*(1-acceptance(t))**2, 0, pi, epsabs=1e-13)
    realized = 1 - residual/var
    worst = 1 - (1-minorant)**2
    assert 0 < worst <= realized <= 1
    return {"one_step_minorization": minorant, "uniform_variance_fraction": worst,
            "transverse_variance_fraction": realized}


def spatial_modes():
    axes = [(0,0,0), (1,0,0), (0,1,0), (0,0,1)]
    counts = Counter(tuple((x-y)%4 for x,y in zip(a,b)) for a,b in product(axes,repeat=2))
    assert counts[(0,0,0)] == 4 and len(counts) == 13
    roots = [(1,0),(0,1),(-1,0),(0,-1)]
    spectrum = Counter()
    for k in product(range(4),repeat=3):
        a, b = 1+sum(roots[j][0] for j in k), sum(roots[j][1] for j in k)
        modes = [roots[sum(x*y for x,y in zip(k,z))%4] for z in counts]
        value = sum(x for x,_ in modes)
        assert sum(y for _,y in modes)==0 and value == a*a+b*b-3
        spectrum[value] += 1
    assert spectrum == {-3:9,-1:24,1:16,5:6,7:8,13:1}
    return dict(sorted(spectrum.items()))


def nonlinear_lower():
    folder = Path(__file__).resolve().parents[1] / "math_tools/handoffs/2026-12-02/joint515-volume"
    design = json.loads((folder / "replica-design.json").read_text())
    with np.load(folder / "replicas.npz", allow_pickle=False) as replica:
        lo, hi = replica["table"][:, ::design["skip"], 1:3].mean(axis=1).T
    with np.load(folder / "signed-midpoint.npz", allow_pickle=False) as signed:
        spatial = signed["layered"].mean(axis=1)
    a = [(0,0,0), (1,0,0), (0,1,0), (0,0,1)]
    displacements = sorted({tuple((i-j)%4 for i,j in zip(x,y)) for x,y in product(a,repeat=2)})
    assert len(displacements) == 13 and len(lo) == len(hi) == len(spatial) == 32
    paired = 29*lo - 16*hi - sum(spatial[(slice(None), *z)] for z in displacements)
    se = paired.std(ddof=1) / np.sqrt(len(paired))
    lower = paired.mean() - student.isf(0.05/3, len(paired)-1)*se
    return {"mean": paired.mean(), "chain_se": se, "three_endpoint_lower": lower}


if __name__ == "__main__":
    print(json.dumps({"two_stars_exact": product_check(), "Wilson_single_field_2": tilted_star(2),
                      "spatial_fourier_multiplicities": spatial_modes(),
                      "nonlinear_thirteen_shifts": nonlinear_lower()}, indent=2))
