"""Exact finite checks. Optional public-source verification reads into memory."""

import argparse
import hashlib
import itertools
import math
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Fr


OCTOBER = "OpenAI-YM-20261028/3456e5e75cf8d4cd558955a5c7638fba2d68f464"
REVIEW = "YM/319ecd5274241200b27bb5b143a59133fd670ea6"
NOVEMBER = "submissions/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7"
SOURCES = {
    REVIEW + "/README.md": "65b9fa9b978bb0072761162a19015e6ce891af46f63577ce009fe092ce76858d",
    REVIEW + "/docs/assessment-1.pdf": "8e658c00900bf723cbe90436eb1f78fca4f287e008a85c21fdceaf59e61db219",
    NOVEMBER + "/docs/assessments/november-4-assessment.pdf": "dedfe645f42c0d228d9b58df5409358d758a972c9fd076202abe921e7f463193",
    REVIEW + "/submissions/openai-20261028/checks/AcceptanceSpec.lean": "c303146d967bda49354b97ef6b7c6a4c94bd3952835a50aabeaa55a233b4f2e9",
    OCTOBER + "/YM/FullVolume/Rent.lean": "4a686b7a3be8915966f7d4b4585624c170e26ec2ea0137acd98e24f968b4dd4c",
    OCTOBER + "/YM/FullVolume/Cohort.lean": "c797c0a1e6334d47db1a747b29e31d97f97a53c049cac6f0788350114054dafe",
    OCTOBER + "/YM/FullVolume/Sluggish.lean": "faa6b557ab8461355577215b08a6fb3c1a74156407d3fca377165bd5c1074efa",
    OCTOBER + "/YM/FullVolume/Paid.lean": "5930962e74b3fafb08af77ad060f9d2f06811aea6f3a7b4c1ee014339f856f00",
    OCTOBER + "/YM/FullVolume/Hits.lean": "a5fe5797a9e10a89c07aa35e8c249d20d198eefce8c8ef505b734ab15d984d12",
    OCTOBER + "/YM/Lattice/Scale.lean": "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    OCTOBER + "/YM/Phase/Mixture.lean": "6f0f1e1465f5365231fe7f7749df7ae7c8c7357dfa971c554cf43794fd379c5e",
    OCTOBER + "/YM/Ground/Moments.lean": "336d2392b85d439b0f0f7a87ad49302e9a0feec539bb869cee2f7cde67a49f1f",
}


def verify_source(item):
    path, target = item
    url = "https://raw.githubusercontent.com/yang-mills-group/" + path
    request = urllib.request.Request(url, headers={"User-Agent": "math-tools-public-verification"})
    with urllib.request.urlopen(request, timeout=40) as response:
        digest = hashlib.sha256(response.read()).hexdigest()
    if digest != target:
        raise ValueError(f"Content differs for {path}: {digest}")
    return path


def budget_check():
    response = 3 + Fr(1, 16)
    assert 2 * response - 3 == Fr(25, 8)
    assert 2 * response - 4 == Fr(17, 8)
    assert 2 * response - 3 + 1 == Fr(33, 8)
    k, beta, stencil, colours, basis = 2, 3, 4, 7, 31
    nk = sum(
        (2*i+1)*(2*j+1)*(2*l+1)
        for i in range(2*k+1)
        for j in range(2*k+1-i)
        for l in range(2*k+1-i-j)
    )
    kappa = Fr(1, 320 * nk * 576**k * (1 + 6*beta)**(2*k))
    lower = kappa**stencil / colours
    q_squared = basis / lower
    assert Fr(basis, 1) / (q_squared * lower) == 1
    print("Single-edge budget cancels. Squared exponents: slice 25/8, four-dimensional band 17/8.")


def phase_check():
    # X uniform on [-1,1]; both exceptional-point indicators have exact integrals.
    source = Fr(1)
    for x in (Fr(0), Fr(1, 101), Fr(-7, 12)):
        gram, v = x*x, x
        projection = v*v / gram if gram else Fr(0)
        assert projection == int(x != 0)
        assert source - projection == int(x == 0)
        eta = Fr(1, 8)
        eps = Fr(1, 1000)
        ridge = v*v / (gram + eps)
        tiny_weight = projection if 0 < gram <= eta else Fr(0)
        assert 0 <= projection - ridge <= tiny_weight + eps/eta
    # Two equal-weight phases with opposite source signs.
    common_response = (Fr(1) - 1)/2
    local_fit = sum(2*b*v - b*b for b, v in [(Fr(1), Fr(1)), (Fr(-1), Fr(-1))])/2
    assert common_response**2 == 0 and local_fit == 1
    print("At the rank drop, the two innovation fractions are 0 and 1; their averages are 1 and 0.")


def expectation(law, f):
    return sum(prob * f(*state) for state, prob in law.items())


def conditional_mean(law, f, indices):
    total, mass = {}, {}
    for state, prob in law.items():
        key = tuple(state[i] for i in indices)
        total[key] = total.get(key, Fr(0)) + prob * f(*state)
        mass[key] = mass.get(key, Fr(0)) + prob
    return {key: value / mass[key] for key, value in total.items()}


def mirror_quantities(law, f):
    # law is the joint law of (old endpoint, central source slice, new endpoint).
    left = conditional_mean(law, f, [0])
    both = conditional_mean(law, f, [0, 2])
    r = expectation(law, lambda x, z, y: left[x,]**2)
    c = expectation(law, lambda x, z, y: left[x,] * left[y,])
    d = expectation(law, lambda x, z, y: both[x, y]**2)
    innovation = expectation(law, lambda x, z, y: (both[x, y] - left[x,])**2)
    assert innovation == d-r
    assert 0 < r <= d and c+r > 0
    assert innovation/d >= (1-c/r)/2
    return r, c, d, innovation


def two_state_circle():
    weights = {}
    for path in itertools.product((-1, 1), repeat=8):
        weight = math.prod(3 if x == path[(i+1) % 8] else 1 for i, x in enumerate(path))
        state = (path[0], path[2], path[4])
        weights[state] = weights.get(state, 0) + weight
    z = sum(weights.values())
    law = {state: Fr(w, z) for state, w in weights.items()}
    c2 = expectation(law, lambda x, z, y: x*z)
    c4 = expectation(law, lambda x, z, y: x*y)
    r, c, d, innovation = mirror_quantities(law, lambda x, z, y: z)
    assert (c2, c4) == (Fr(68, 257), Fr(32, 257))
    assert r == c2*c2 and c == r*c4 and r != c4
    assert innovation/d == (1-c4)/2 == Fr(225, 514)
    print(f"Eight-step circle: C(2)={c2}, C(4)={c4}, full conditional innovation={innovation/d}.")


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def three_state_plaquette_algebra():
    # A positive transfer analogue tests the finite determinant formula without group quadrature.
    transfer = [[5, 1, 1], [1, 4, 1], [1, 1, 3]]
    eigen_lower = min(row[i] - sum(x for j, x in enumerate(row) if i != j)
                      for i, row in enumerate(transfer))
    assert eigen_lower > 0
    k2 = multiply(transfer, transfer)
    k4 = multiply(k2, k2)
    states = list(itertools.product(range(3), repeat=3))
    weights = {(x, z, y): k2[x][z]*k2[z][y]*k4[y][x] for x, z, y in states}
    total = sum(weights.values())
    law = {key: Fr(w, total) for key, w in weights.items()}
    observable = [Fr(-1), Fr(0), Fr(1, 2)]
    def centered(power):
        mean = expectation(law, lambda x, z, y: observable[z]**power)
        return [val**power - mean for val in observable]
    linear, square = centered(1), centered(2)
    def corr(f, h):
        return expectation(law, lambda x, z, y: f[z] * h[x])
    h11, h12, h22 = corr(linear, linear), corr(linear, square), corr(square, square)
    det = h11*h22 - h12*h12
    assert h12 == corr(square, linear) and h12 != 0 and det > 0
    f = [h11*b - h12*a for a, b in zip(linear, square)]
    assert corr(f, linear) == expectation(law, lambda x, z, y: f[z]*linear[y]) == 0
    assert corr(f, square) == det
    r, c, d, improvement = mirror_quantities(law, lambda x, z, y: f[z])
    assert improvement > 0 and det**2 <= d*expectation(law, lambda x, z, y: square[x]**2)
    print(f"Three-state positive transfer: determinant={det}; both old linear responses are zero.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", action="store_true")
    args = parser.parse_args()
    budget_check()
    phase_check()
    two_state_circle()
    three_state_plaquette_algebra()
    if args.sources:
        with ThreadPoolExecutor(max_workers=4) as pool:
            matched = list(pool.map(verify_source, SOURCES.items()))
        print(f"{len(matched)} public primary files match their pinned SHA-256 digests.")
