#!/usr/bin/env python3
"""WG4/WG5 original 4D seam checks, not Gibbs sampling or interval proof."""
import itertools
import json
import math
import platform
from collections import Counter
import numpy as np

SEED = 2026120835
rng = np.random.default_rng(SEED)
I = np.array([1., 0., 0., 0.])
QI = np.array([0., 1., 0., 0.])
QJ = np.array([0., 0., 1., 0.])
QK = np.array([0., 0., 0., 1.])
D = (0, 2, 3)
pairs = list(itertools.combinations(range(4), 2))

def mul(a, b):
    a, b = np.asarray(a), np.asarray(b)
    scalar = a[..., 0] * b[..., 0] - np.sum(a[..., 1:] * b[..., 1:], axis=-1)
    vector = a[..., 0, None] * b[..., 1:] + b[..., 0, None] * a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((scalar[..., None], vector), axis=-1)

def inv(a):
    return np.asarray(a) * np.array([1., -1., -1., -1.])

def comm(a, b):
    return mul(mul(mul(a, b), inv(a)), inv(b))

def word(p, q, r):
    return mul(comm(p, q), comm(p, r))

def random_q(n):
    q = rng.normal(size=(n, 4))
    return q / np.linalg.norm(q, axis=1)[:, None]

class Geometry:
    def __init__(self, dims):
        self.dims, self.V = dims, math.prod(dims)
        self.sites = list(itertools.product(*(range(n) for n in dims)))
        self.links = [(x, d) for x in self.sites for d in range(4)]
        self.li = {e: j for j, e in enumerate(self.links)}
        self.faces = [(x, a, b) for x in self.sites for a, b in pairs]
        self.edges = np.array([[self.li[(x, a)], self.li[(self.shift(x, a), b)],
                               self.li[(self.shift(x, b), a)], self.li[(x, b)]] for x, a, b in self.faces])
        self.private = np.array([d in D and x[d] == dims[d] - 1 for x, d in self.links])
        self.incidence = np.sum(self.private[self.edges], axis=1)
        self.incident = self.incidence > 0
        self.marks = np.array([[int((a, b) == pair and x[a] == dims[a] - 1 and x[b] == dims[b] - 1)
                               for x, a, b in self.faces] for pair in pairs])
        self.labels = np.array(list(itertools.product((0, 1), repeat=6)))
        self.signs = 1 - 2 * ((self.labels @ self.marks) % 2)
        self.target = self.marks[pairs.index((2, 3))].astype(bool)
        self.roots = {}
        for d in D:
            x = [0] * 4
            x[d] = dims[d] - 1
            self.roots[d] = self.li[(tuple(x), d)]

    def shift(self, x, d):
        y = list(x)
        y[d] = (y[d] + 1) % self.dims[d]
        return tuple(y)

    def face_words(self, U):
        z = U[self.edges]
        return mul(mul(mul(z[:, 0], z[:, 1]), inv(z[:, 2])), inv(z[:, 3]))

    def loops(self, U):
        out = {}
        for d in D:
            x, q = (0, 0, 0, 0), I.copy()
            for _ in range(self.dims[d]):
                q = mul(q, U[self.li[(x, d)]])
                x = self.shift(x, d)
            assert x == (0, 0, 0, 0)
            out[d] = q
        return out

    def uniform_sheets(self, p, q, r):
        vals = {0: q, 2: p, 3: r}
        U = np.tile(I, (len(self.links), 1))
        for j, (_, d) in enumerate(self.links):
            if self.private[j]:
                U[j] = vals[d]
        return U

    def phi(self, U):
        out = U.copy()
        for d, a in ((2, QI), (3, QJ)):
            idx = [j for j, (_, dd) in enumerate(self.links) if self.private[j] and dd == d]
            out[idx] = mul(a, out[idx])
        return out

g = Geometry((4, 4, 4, 4))
L = int(g.private.sum())
A = {p: g.V // (g.dims[p[0]] * g.dims[p[1]]) for p in pairs}
F4 = sum(A[p] for p in pairs if all(d in D for d in p))
F2, NI, C, M = 3 * L - 2 * F4, 3 * L - F4, 6 * L + 4 * F4, A[(2, 3)]
assert Counter(g.incidence) == Counter({0: 6 * g.V - NI, 2: F2, 4: F4})
assert np.all(g.incident[np.any(g.marks, axis=0)])
assert all(sum(e in face for face in g.edges) == 6 for e in np.flatnonzero(g.private))
report = {"scope": "Original finite identities and analytic bounds; no Gibbs draws or partition quadrature",
          "seed": SEED, "python": platform.python_version(), "numpy": np.__version__,
          "geometry": {"dims": g.dims, "V": g.V, "private_links": L,
                       "two_private_edge_faces": F2, "four_private_edge_faces": F4,
                       "incident_faces": NI, "quadratic_ball_constant": C,
                       "all_six_twist_stacks_covered": True, "target_faces": M}}

# Original coherent-exterior faces against the explicit seam network.
network_error = 0.
for _ in range(20):
    U = np.tile(I, (len(g.links), 1))
    U[g.private] = random_q(L)
    expected = []
    for x, a, b in g.faces:
        aon, bon = a in D and x[a] == g.dims[a] - 1, b in D and x[b] == g.dims[b] - 1
        if aon and bon:
            v = mul(mul(mul(U[g.li[(x, a)]], U[g.li[(g.shift(x, a), b)]]),
                        inv(U[g.li[(g.shift(x, b), a)]])), inv(U[g.li[(x, b)]]))
        elif aon:
            v = mul(U[g.li[(x, a)]], inv(U[g.li[(g.shift(x, b), a)]]))
        elif bon:
            v = mul(U[g.li[(g.shift(x, a), b)]], inv(U[g.li[(x, b)]]))
        else:
            v = I
        expected.append(v)
    network_error = max(network_error, float(np.max(np.abs(g.face_words(U) - expected))))
assert network_error < 1e-14
report["seam_network"] = {"random_configurations": 20, "faces_evaluated": 20 * len(g.faces),
                          "max_quaternion_error": network_error}

# Arbitrary outside links: prescribed based holonomies as exact coordinates.
loop_error = 0.
for _ in range(32):
    U = random_q(len(g.links))
    wanted = {d: random_q(1)[0] for d in D}
    for d in D:
        x, prefix = (0, 0, 0, 0), I.copy()
        for _ in range(g.dims[d] - 1):
            prefix = mul(prefix, U[g.li[(x, d)]])
            x = g.shift(x, d)
        assert g.li[(x, d)] == g.roots[d]
        U[g.roots[d]] = mul(inv(prefix), wanted[d])
    got = g.loops(U)
    loop_error = max(loop_error, max(float(np.linalg.norm(got[d] - wanted[d])) for d in D))
assert loop_error < 1e-14
report["arbitrary_exterior_coordinates"] = {"exteriors": 32, "prescribed_loops": 96, "max_error": loop_error}

# Entire four-dimensional actions, all 64 center labels retained.
action_error = 0.
triples = [tuple(random_q(3)) for _ in range(20)]
triples += [(I, I, I), (QI, I, QJ), (QI, I, (I + QJ) / math.sqrt(2)), (I, QI, QJ), (QK, QK, I)]
for p, q, r in triples:
    exact = g.signs @ g.face_words(g.uniform_sheets(p, q, r))[:, 0]
    vals, predictions = {0: q, 2: p, 3: r}, []
    for h in g.labels:
        score = 6 * g.V - F4
        for j, pair in enumerate(pairs):
            if 1 in pair:
                score -= 2 * h[j] * A[pair]
            else:
                score += (-1) ** int(h[j]) * A[pair] * comm(vals[pair[0]], vals[pair[1]])[0]
        predictions.append(score)
    action_error = max(action_error, float(np.max(np.abs(exact - predictions))))
assert action_error < 2e-12
report["all_label_actions"] = {"triples": len(triples), "labels_per_triple": 64,
                               "action_identities": 64 * len(triples), "max_error": action_error}

# Actual witnesses for the exact score maxima and sharp transformation price.
witnesses = []
for name, tri in (("plus_flat", (I, I, I)), ("minus_flat", (QI, I, QJ)),
                  ("midpoint", (QI, I, (I + QJ) / math.sqrt(2)))):
    rr = g.face_words(g.uniform_sheets(*tri))[:, 0]
    t, rest = float(np.sum(rr[g.target])), float(np.sum(rr[g.incident & ~g.target]))
    witnesses.append({"name": name, "T": t, "S_rest": rest, "S_plus": rest + t,
                      "S_minus": rest - t, "min_score": rest - abs(t)})
assert abs(witnesses[0]["S_plus"] - NI) < 1e-12
assert abs(witnesses[1]["S_minus"] - NI) < 1e-12
assert abs(witnesses[2]["min_score"] - (NI - M)) < 1e-12
report["maximizer_witnesses"] = witnesses
u = g.uniform_sheets(QK, QK, I)
before, after = g.face_words(u)[:, 0], g.face_words(g.phi(u))[:, 0]
loss = float(np.sum(before[g.incident]) - np.sum(after[g.incident & ~g.target]) + np.sum(after[g.target]))
assert abs(loss - 2 * F4) < 1e-12
assert np.max(np.abs(after[g.incidence == 2] - 1)) < 1e-12
after0 = g.face_words(g.phi(g.uniform_sheets(I, I, I)))[:, 0]
zero_loss = float(NI - np.sum(after0[g.incident & ~g.target]) + np.sum(after0[g.target]))
assert abs(zero_loss) < 1e-12
report["collective_map"] = {"sharp_raw_loss": loss, "raw_bound": 2 * F4, "zero_loss_control": zero_loss}

changed = np.array([g.private[j] and d in (2, 3) for j, (_, d) in enumerate(g.links)])
aff = np.any(changed[g.edges], axis=1)
Naff = 3 * (g.V // g.dims[2] + g.V // g.dims[3]) - M
assert int(aff.sum()) == Naff
max_generic_loss = 0.
for _ in range(50):
    U = random_q(len(g.links))
    pre, post = g.face_words(U)[:, 0], g.face_words(g.phi(U))[:, 0]
    diff = float(np.sum(pre) - np.sum(post[~g.target]) + np.sum(post[g.target]))
    assert abs(diff) <= 2 * Naff + 1e-12
    max_generic_loss = max(max_generic_loss, abs(diff))
report["generic_exterior_map"] = {"trials": 50, "affected_faces": Naff,
                                  "safe_raw_bound": 2 * Naff, "max_test_loss": max_generic_loss}

# The rooted 03 obstruction and the noncritical bad-point word map.
plane03 = np.array([a == 0 and b == 3 and x[1] == x[2] == 0 for x, a, b in g.faces])
n03 = g.dims[0] + g.dims[3] - 1
assert int(np.sum(plane03 & g.incident)) == n03
min_defect = float("inf")
for _ in range(100):
    U = np.tile(I, (len(g.links), 1))
    U[g.private] = random_q(L)
    U[g.roots[0]], U[g.roots[2]], U[g.roots[3]] = QI, I, QJ
    dd = float(np.sum(1 - g.face_words(U)[plane03, 0]))
    assert dd >= 2 / n03 - 1e-12
    min_defect = min(min_defect, dd)
eps, jac = 1e-6, []
for axis in np.eye(3):
    pp, pm = np.r_[math.cos(eps), math.sin(eps) * axis], np.r_[math.cos(eps), -math.sin(eps) * axis]
    jac.append((word(pp, QI, QJ)[1:] - word(pm, QI, QJ)[1:]) / (2 * eps))
jac = np.array(jac).T
jerr = float(np.max(np.abs(jac - np.diag([2., 2., 4.]))))
assert jerr < 2e-10
report["integrated_kernel_controls"] = {"stokes_trials": 100, "n03": n03,
                                        "proved_minimum_defect": 2 / n03, "minimum_test_defect": min_defect,
                                        "word_jacobian": jac.tolist(), "jacobian_error": jerr}

def logcap(e):
    if e < 0.05:
        correction = 1 - e * e / 5 + 2 * e ** 4 / 105 - e ** 6 / 945
        return math.log(2 / (3 * math.pi)) + 3 * math.log(e) + math.log(correction)
    return math.log((e - math.sin(e) * math.cos(e)) / math.pi)

def bounds(N, beta):
    l, m, f4 = 3 * N ** 3, N ** 2, 3 * N ** 2
    cq = 6 * l + 4 * f4
    e = min(1., math.sqrt(3 * l / (2 * beta * cq)))
    upper = -beta * m + beta * cq * e * e - l * logcap(e)
    lower = math.log(2) - float(np.logaddexp(0., 2 * beta * m))
    ep = min(1., math.sqrt(3 * (l - 3) / (2 * beta * cq)))
    point = -2 * beta / (2 * N - 1) + beta * cq * ep ** 2 - (l - 3) * logcap(ep)
    root = -beta / (2 * N - 1) + beta * cq * e ** 2 - l * logcap(e)
    return {"N": N, "beta": beta, "L": l, "M": m, "C": cq, "epsilon": e,
            "log_exposed_common_lower_guarantee": lower, "log_exposed_common_upper_bound": min(0., upper),
            "unclipped_upper_log": upper, "log_same_root_common_upper_bound": min(0., root),
            "log_bad_good_root_kernel_ratio_upper_bound": point,
            "coherent_map_log_ratio_price": 2 * beta * f4,
            "generic_map_log_ratio_price": 2 * beta * (6 * N ** 3 - N ** 2)}

report["fixed_geometry_paid_bounds"] = [bounds(4, b) for b in (16., 64., 256., 1024., 4096., 16384., 65536.)]
report["logarithmic_refinement_diagnostics"] = [bounds(n, math.log(n)) for n in (4, 8, 16, 32, 64)]
assert report["fixed_geometry_paid_bounds"][-1]["log_bad_good_root_kernel_ratio_upper_bound"] < -1000
assert all(x["log_exposed_common_upper_bound"] == 0 for x in report["logarithmic_refinement_diagnostics"])
print(json.dumps(report, indent=2, sort_keys=True))
print("PASS: full seam coverage, face network, labels, rate witnesses and paid comparisons checked.")
