"""Shared helpers for the COL-87-98 audit scripts (quaternions, charts, check registry); copy of the COL-81-86 helpers.

No code is shared with the audited packets. Quaternions are arrays (w, x, y, z).
"""
import json
import math
import os
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import numpy as np

RESULTS = []
INFO = {}
T0 = time.time()


def check(name, ok, detail=""):
    ok = bool(ok)
    RESULTS.append({"name": name, "ok": ok, "detail": detail})
    print(("PASS " if ok else "FAIL ") + name + ("   [" + detail + "]" if detail else ""), flush=True)
    return ok


def finish(script, scope):
    failed = [r["name"] for r in RESULTS if not r["ok"]]
    out = {"script": script, "checks": len(RESULTS), "failed": len(failed), "failed_names": failed,
           "results": RESULTS, "info": INFO, "seconds": round(time.time() - T0, 1), "scope": scope}
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), script.replace(".py", ".json"))
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print("\n%d checks, %d failed, %.0f s" % (len(RESULTS), len(failed), time.time() - T0), flush=True)
    return 1 if failed else 0


# ---------------------------------------------------------------- quaternions

def qmul(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    w = a[..., 0] * b[..., 0] - a[..., 1] * b[..., 1] - a[..., 2] * b[..., 2] - a[..., 3] * b[..., 3]
    x = a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0] + a[..., 2] * b[..., 3] - a[..., 3] * b[..., 2]
    y = a[..., 0] * b[..., 2] - a[..., 1] * b[..., 3] + a[..., 2] * b[..., 0] + a[..., 3] * b[..., 1]
    z = a[..., 0] * b[..., 3] + a[..., 1] * b[..., 2] - a[..., 2] * b[..., 1] + a[..., 3] * b[..., 0]
    return np.stack([w, x, y, z], axis=-1)


def qconj(a):
    a = np.asarray(a, float)
    return a * np.array([1.0, -1.0, -1.0, -1.0])


def qunit(rng, n=None):
    g = rng.standard_normal((4,) if n is None else (n, 4))
    return g / np.linalg.norm(g, axis=-1, keepdims=True)


def qexp(x):
    """exp of the imaginary quaternion x (array of shape (..., 3))."""
    x = np.asarray(x, float)
    rho = np.linalg.norm(x, axis=-1, keepdims=True)
    small = rho < 1e-12
    sinc = np.where(small, 1.0, np.sin(rho) / np.where(small, 1.0, rho))
    return np.concatenate([np.cos(rho), sinc * x], axis=-1)


def lmat(a):
    """4x4 matrix of p -> a p."""
    w, x, y, z = a
    return np.array([[w, -x, -y, -z], [x, w, -z, y], [y, z, w, -x], [z, -y, x, w]])


def rmat(b):
    """4x4 matrix of p -> p b."""
    w, x, y, z = b
    return np.array([[w, -x, -y, -z], [x, w, z, -y], [y, -z, w, x], [z, y, -x, w]])


def ad3(u):
    """3x3 rotation xi -> Im(u xi u^-1) for a unit quaternion u."""
    return (lmat(u) @ rmat(qconj(u)))[1:, 1:]


def ad4(u):
    return lmat(u) @ rmat(qconj(u))


def rot3(rng):
    return ad3(qunit(rng))


def near_identity_so4(rng, chord):
    """Random S in SO(4) with operator norm ||S - I|| equal to `chord` (two rotation planes)."""
    a = rng.standard_normal((4, 4))
    q, _ = np.linalg.qr(a)
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    t1 = 2 * math.asin(min(1.0, chord / 2))
    t2 = t1 * rng.uniform(-1, 1)
    blk = np.zeros((4, 4))
    blk[:2, :2] = [[math.cos(t1), -math.sin(t1)], [math.sin(t1), math.cos(t1)]]
    blk[2:, 2:] = [[math.cos(t2), -math.sin(t2)], [math.sin(t2), math.cos(t2)]]
    return q @ blk @ q.T


def plane_rotation_e0(rng, chord):
    """Rotation in a plane containing e0 with |P e0 - e0| = chord."""
    u = np.zeros(4)
    u[1:] = rng.standard_normal(3)
    u /= np.linalg.norm(u)
    t = 2 * math.asin(min(1.0, chord / 2))
    e0 = np.array([1.0, 0, 0, 0])
    p = np.eye(4) + (math.cos(t) - 1) * (np.outer(e0, e0) + np.outer(u, u)) + math.sin(t) * (np.outer(u, e0) - np.outer(e0, u))
    return p


# ---------------------------------------------------------------- graph chart Q(x) = (sqrt(1-|x|^2), x)

def gq(x):
    x = np.asarray(x, float)
    return np.concatenate([[math.sqrt(1.0 - x @ x)], x])


def gj(x):
    z = math.sqrt(1.0 - x @ x)
    return np.vstack([-x / z, np.eye(3)])


def gl(x):
    z = math.sqrt(1.0 - x @ x)
    return np.eye(3) / z + np.outer(x, x) / z ** 3


def haar_hess_graph(x):
    """Hessian of log z(x), the potential of the Haar density 1/z in the graph chart."""
    s = 1.0 - x @ x
    return -np.eye(3) / s - 2 * np.outer(x, x) / s ** 2


def graph_edge_blocks(x, y, rp):
    """Hessian blocks, per unit beta, of -Q(x).R'Q(y)."""
    qx, qy = gq(x), gq(y)
    a = (rp @ qy)[0] * gl(x)
    d = (rp.T @ qx)[0] * gl(y)
    b = -gj(x).T @ rp @ gj(y)
    return a, b, d


def rand_ball(rng, r, boundary=False):
    v = rng.standard_normal(3)
    v /= np.linalg.norm(v)
    return v * (r if boundary else r * rng.uniform() ** (1 / 3))


def num_hess(f, p, h=1e-4):
    n = len(p)
    hess = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            ei = np.zeros(n)
            ej = np.zeros(n)
            ei[i] = h
            ej[j] = h
            val = (f(p + ei + ej) - f(p + ei - ej) - f(p - ei + ej) + f(p - ei - ej)) / (4 * h * h)
            hess[i, j] = hess[j, i] = val
    return hess


def best_ell(m, c, kappa):
    """Largest ell in (0, c) with (c - ell)(m + c + ell) >= kappa^2, or None."""
    # (c - l)(m + c + l) - k^2 = -l^2 - m l + c(m + c) - k^2
    disc = m * m + 4 * (c * (m + c) - kappa * kappa)
    if disc < 0:
        return None
    ell = (-m + math.sqrt(disc)) / 2
    return ell if 0 < ell < c else None


# ---------------------------------------------------------------- von Mises-Fisher on S^3

def vmf_s3(rng, kappa, mean, n):
    """n samples of the law proportional to exp(kappa <mean, U>) on S^3 (Wood's algorithm, p = 4)."""
    mean = np.asarray(mean, float)
    if kappa < 1e-9:
        return qunit(rng, n)
    p = 4
    b = (-2 * kappa + math.sqrt(4 * kappa * kappa + (p - 1) ** 2)) / (p - 1)
    x0 = (1 - b) / (1 + b)
    c = kappa * x0 + (p - 1) * math.log(1 - x0 * x0)
    w = np.empty(n)
    todo = np.arange(n)
    while len(todo):
        z = rng.beta((p - 1) / 2, (p - 1) / 2, size=len(todo))
        u = rng.uniform(size=len(todo))
        cand = (1 - (1 + b) * z) / (1 - (1 - b) * z)
        acc = kappa * cand + (p - 1) * np.log(1 - x0 * cand) - c >= np.log(u)
        w[todo[acc]] = cand[acc]
        todo = todo[~acc]
    v = rng.standard_normal((n, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    s = np.concatenate([w[:, None], np.sqrt(np.clip(1 - w * w, 0, None))[:, None] * v], axis=1)
    return qmul(np.broadcast_to(mean, s.shape), s)


# ---------------------------------------------------------------- horizontal plane (torus L1 x L2)

LOOPS2 = ((1, 2, -1, -2), (-1, -2, 1, 2))
LOOPS4 = ((1, 2, -1, -2), (2, -1, -2, 1), (-1, -2, 1, 2), (-2, 1, 2, -1))


def big_loops(ell):
    """The two ell x ell square loops through a vertex (ell = 1 gives LOOPS2)."""
    return ((1,) * ell + (2,) * ell + (-1,) * ell + (-2,) * ell,
            (-1,) * ell + (-2,) * ell + (1,) * ell + (2,) * ell)


def cov_laplacian(o1, o2):
    """Matrix of E_cov(xi) = sum_x sum_mu |xi_x - O_mu(x) xi_(x+mu)|^2; o1, o2 have shape (L1, L2, 3, 3)."""
    l1, l2 = o1.shape[:2]
    m = np.zeros((3 * l1 * l2, 3 * l1 * l2))
    eye = np.eye(3)
    for x in range(l1):
        for y in range(l2):
            i = x * l2 + y
            for o, j in ((o1[x, y], ((x + 1) % l1) * l2 + y), (o2[x, y], x * l2 + (y + 1) % l2)):
                si, sj = slice(3 * i, 3 * i + 3), slice(3 * j, 3 * j + 3)
                m[si, si] += eye
                m[sj, sj] += eye
                m[si, sj] -= o
                m[sj, si] -= o.T
    return m


def path_holonomy(u1, u2, x, y, steps):
    """Ordered product of link quaternions along a lattice path (steps in {1, -1, 2, -2}) from (x, y)."""
    l1, l2 = u1.shape[:2]
    h = np.array([1.0, 0.0, 0.0, 0.0])
    for s in steps:
        if s == 1:
            h = qmul(h, u1[x % l1, y % l2])
            x += 1
        elif s == -1:
            x -= 1
            h = qmul(h, qconj(u1[x % l1, y % l2]))
        elif s == 2:
            h = qmul(h, u2[x % l1, y % l2])
            y += 1
        else:
            y -= 1
            h = qmul(h, qconj(u2[x % l1, y % l2]))
    return h


def loop_gram(hs):
    """sum_i (I - Ad H_i)^T (I - Ad H_i) on imaginary quaternions."""
    g = np.zeros((3, 3))
    for h in hs:
        m = np.eye(3) - ad3(h)
        g += m.T @ m
    return g


def plane_grams(u1, u2, loops):
    l1, l2 = u1.shape[:2]
    return np.array([[loop_gram([path_holonomy(u1, u2, x, y, lp) for lp in loops]) for y in range(l2)]
                     for x in range(l1)])


def adjoint_field(u):
    """Adjoint 3x3 rotations of an array of unit quaternions of shape (L1, L2, 4)."""
    l1, l2 = u.shape[:2]
    return np.array([[ad3(u[x, y]) for y in range(l2)] for x in range(l1)])


def blkdiag(blocks):
    n = len(blocks)
    m = np.zeros((3 * n, 3 * n))
    for i, b in enumerate(blocks):
        m[3 * i:3 * i + 3, 3 * i:3 * i + 3] = b
    return m
