#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
check_knabe_chain.py -- independent exact small-model tests of the chain

  (A) weighted Knabe-type criterion      H^2 >= gamma H,   gamma = (c_Sigma/c_0) lambda - B
  (B) detectability-lemma step           spec(Q*Q | centered) in [0, 1/(1+gamma/g^2)]
  (C) Chebyshev covariance bound         |Cov(F,G)| <= sech(2 m_s theta) sqrt(Var F Var G),
                                         m_s = floor((s-1)/(2K)), theta = asinh(sqrt(gamma)/g)

claimed in PROOF.md sections 1-2 (weighted finite-volume criterion), plus the exact 4D tent
constants (closed shell formulas, b = 34: B = 6391/75398, gamma >= 14/37699).

Everything is self-contained.  All operators act on L^2(mu); they are represented by the
D^{1/2}-conjugated matrices  A~ = D^{1/2} A D^{-1/2}  (D = diag(mu)), which are symmetric
exactly when A is self-adjoint in L^2(mu).  Pi_i is the conditional expectation given all
variables except i (verified three independent ways for every model).

Exactness: tent constants / coefficient identities use fractions.Fraction (exact rationals).
Spectral quantities are float64: full dense LAPACK diagonalisation for global dimension <= 2187
(<= 4096 with --dense-4096); above that gap(H) and the Knabe operator inequality use ARPACK Lanczos,
while R = Q*Q, the detectability inequality and all window problems stay dense via exact reductions.
Tolerance for every inequality: 1e-10 (times the operator scale for operator inequalities).

Strong coupling: on the Ising ring the criterion is applicable (gamma > 0) at J = 1.0 only for windows b >= 16.
That case is still done by brute force (ring N = 18 with 2^18 states, window 2^16 states x 4 exteriors, ARPACK),
but only for the end-to-end claims (A), (B), (C).  Beyond that, a clearly labelled SEMI-ANALYTIC scan uses the
exact one-particle formula for the Ising window gap (an independent anchor that is compared with the brute-force
lambda in every Ising-ring instance) together with Glauber's exact gap 1 - tanh 2|J| and transfer matrices.

Check kinds
  formula  : Part 1 (closed formulas, exact numbers)
  setup    : sanity of the construction (Pi_i is the true conditional expectation, colouring, ...)
  A, B, C  : the three claims exactly as stated
  A-step, B-step, C-step : intermediate inequalities/identities used in the packet's proof
  stress   : sharpened consequences NOT claimed in the packet (true gap instead of gamma, ...)
  control  : deliberately wrong variants that SHOULD fail (shows the test has teeth); never a violation
  info     : informational only

Run:  python3 -B check_knabe_chain.py   (options: --fast, --no-large, --dense-4096)
"""
import os

# single-threaded BLAS is the robust choice for the small matrices used here (and on a busy machine)
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import itertools
import json
import math
import sys
import time
from fractions import Fraction

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

TOL = 1e-10
DENSE_LIMIT = 2187          # full dense diagonalisation of global operators up to this dimension
                            # (--dense-4096 raises it to 4096; above the limit: Lanczos + exact reductions)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_JSON = os.path.join(HERE, "check_knabe_chain.json")
CLAIM_KINDS = ("formula", "setup", "A", "A-step", "B", "B-step", "C", "C-step")
T_START = time.time()


# --------------------------------------------------------------------------------------
# registry of checks
# --------------------------------------------------------------------------------------
class Registry:
    def __init__(self):
        self.items = []

    def add(self, kind, inst, name, ok, value=None, note=None):
        ok = bool(ok)
        self.items.append(dict(kind=kind, instance=inst, name=name, ok=ok, value=value, note=note))
        if not ok and kind not in ("control", "info"):
            print("   !!! FAILED [%s] %s :: %s  value=%r" % (kind, inst, name, value), flush=True)
        return ok

    def ge(self, kind, inst, name, lhs, rhs, scale=1.0, note=None):
        """lhs >= rhs up to TOL*max(1,scale)."""
        lhs = float(lhs)
        rhs = float(rhs)
        slack = lhs - rhs
        return self.add(kind, inst, name, slack >= -TOL * max(1.0, abs(scale)),
                        value=dict(lhs=lhs, rhs=rhs, slack=slack), note=note)

    def zero(self, kind, inst, name, val, tol=TOL, note=None):
        val = float(val)
        return self.add(kind, inst, name, abs(val) <= tol, value=val, note=note)

    def failures(self, kinds):
        return [it for it in self.items if it["kind"] in kinds and not it["ok"]]

    def count(self, kinds):
        return sum(1 for it in self.items if it["kind"] in kinds)


REG = Registry()


def fstr(fr):
    fr = Fraction(fr)
    return "%d/%d" % (fr.numerator, fr.denominator) if fr.denominator != 1 else "%d" % fr.numerator


def sech(x):
    return 1.0 / math.cosh(x)


# ======================================================================================
# PART 1 -- closed formulas for the 4D tent and the exact b = 34 numbers
# ======================================================================================
def shell_formulas(b, dim=4):
    """Closed formulas of PROOF.md sec. 1 (n_l = b+2-2l, l = 1..floor((b+1)/2))."""
    nl = [b + 2 - 2 * l for l in range(1, (b + 1) // 2 + 1)]
    cS = Fraction(2, b + 1) * sum(x ** dim for x in nl)
    c0 = Fraction(4, (b + 1) ** 2) * sum((2 * l - 1) * x ** dim for l, x in enumerate(nl, 1))
    d = {j: Fraction(4, (b + 1) ** 2) * sum(x ** dim - x ** (dim - j) * (x - 1) ** j for x in nl)
         for j in range(dim + 1)}
    return cS, c0, d


def brute_fraction(b, shifts, dim=4):
    """Definition-level brute force with Fractions over {1..b}^dim.
    d_delta = 1/2 sum_u (w(u)-w(u+delta))^2 is returned twice:
      'full'       : u ranges over all of Z^dim (w = 0 outside the box)   <- the packet's d_delta
      'restricted' : u ranges over the box {1..b}^dim only                (a wrong reading)"""
    pts = list(itertools.product(range(1, b + 1), repeat=dim))
    zero = Fraction(0)
    w = {u: Fraction(2 * min(min(x, b + 1 - x) for x in u), b + 1) for u in pts}
    cS = sum(w.values(), zero)
    c0 = sum((v * v for v in w.values()), zero)
    out = {}
    for delta in shifts:
        full = zero
        restricted = zero
        for u in pts:
            up = tuple(a + e for a, e in zip(u, delta))
            t = (w[u] - w.get(up, zero)) ** 2
            full += t
            restricted += t
            um = tuple(a - e for a, e in zip(u, delta))
            if um not in w:                 # the point u - delta lies outside the box, u inside
                full += w[u] ** 2
        out[delta] = (full / 2, restricted / 2)
    return cS, c0, out


def tent_int_array(b, dim=4):
    """Integer m(u) = min_j min(u_j, b+1-u_j) on the padded grid {0..b+1}^dim (0 on the border)."""
    ax = np.arange(b + 2, dtype=np.int64)
    m1 = np.minimum(ax, b + 1 - ax)
    m = None
    for a in range(dim):
        shp = [1] * dim
        shp[a] = b + 2
        g = m1.reshape(shp)
        m = g if m is None else np.minimum(m, g)
    return np.broadcast_to(m, (b + 2,) * dim).copy()


def brute_int(b, dim=4):
    """Exact integer brute force (numpy int64) for c_Sigma, c_0 and d_delta for ALL 3^dim unit shifts."""
    m = tent_int_array(b, dim)
    scale = Fraction(2, b + 1)
    cS = scale * int(m.sum())
    c0 = scale ** 2 * int((m * m).sum())
    d = {}
    for delta in itertools.product((-1, 0, 1), repeat=dim):
        sh = m
        for a, e in enumerate(delta):
            if e:
                sh = np.roll(sh, -e, axis=a)      # sh[u] = m[u + delta]; zero border makes the wrap harmless
        d[delta] = scale ** 2 * Fraction(int(((m - sh) ** 2).sum()), 2)
    return cS, c0, d


def wilson_shift_multiplicities():
    """Neighbour shifts of one raw spatial link (temporal gauge): spatial plaquettes + temporal link pair."""
    def add(u, axis):
        v = list(u)
        v[axis] += 1
        return tuple(v)

    anchor = ((0, 0, 0, 0), 1)                # (base point (t,x1,x2,x3), direction index 1..3)
    nb = set()
    for x in itertools.product((-1, 0, 1), repeat=3):
        base = (0,) + x
        for a in (1, 2, 3):
            for c in (1, 2, 3):
                if a < c:
                    plaq = {(base, a), (add(base, a), c), (add(base, c), a), (base, c)}
                    if anchor in plaq:
                        nb |= plaq - {anchor}
    nb |= {((1, 0, 0, 0), 1), ((-1, 0, 0, 0), 1)}
    counts = {}
    for (u, _) in nb:
        j = sum(1 for x in u if x != 0)
        counts[j] = counts.get(j, 0) + 1
    return counts, len(nb)


def part1():
    print("=" * 100)
    print("PART 1  closed tent formulas vs brute force (exact rationals), and the b = 34 numbers")
    print("=" * 100)
    res = dict(brute_vs_formula=[], b34={})
    rep_shifts = [(1, 0, 0, 0), (0, -1, 0, 0), (1, 1, 0, 0), (1, 0, -1, 0), (1, 1, 1, 0), (1, -1, 1, -1)]
    for b in range(3, 10):
        cS_f, c0_f, d_f = shell_formulas(b)
        cS_b, c0_b, d_b = brute_fraction(b, rep_shifts)
        cS_i, c0_i, d_i = brute_int(b)
        ok_cS = (cS_b == cS_f == cS_i)
        ok_c0 = (c0_b == c0_f == c0_i)
        ok_d_frac = all(d_b[s][0] == d_f[sum(1 for x in s if x)] for s in rep_shifts)
        ok_d_int = all(d_i[s] == d_f[sum(1 for x in s if x)] for s in d_i)        # all 81 shifts
        ok_cross = all(d_b[s][0] == d_i[s] for s in rep_shifts)
        restricted_differs = all(d_b[s][1] != d_b[s][0] for s in rep_shifts)
        inst = "tent4D b=%d" % b
        REG.add("formula", inst, "c_Sigma closed formula == brute force", ok_cS, fstr(cS_b))
        REG.add("formula", inst, "c_0 closed formula == brute force", ok_c0, fstr(c0_b))
        REG.add("formula", inst, "d_1,d_2 (and d_3,d_4) closed formula == brute force (Fractions, 6 shifts)",
                ok_d_frac, dict(d1=fstr(d_f[1]), d2=fstr(d_f[2])))
        REG.add("formula", inst, "d_delta depends only on #nonzero components, == formula for all 81 unit shifts",
                ok_d_int and ok_cross)
        REG.add("info", inst, "box-restricted sum for d_delta differs from the closed formula (as expected)",
                restricted_differs)
        res["brute_vs_formula"].append(dict(b=b, c_Sigma=fstr(cS_b), c_0=fstr(c0_b), d_1=fstr(d_f[1]),
                                            d_2=fstr(d_f[2]), d_3=fstr(d_f[3]), d_4=fstr(d_f[4]),
                                            d1_box_restricted=fstr(d_b[(1, 0, 0, 0)][1]),
                                            all_match=bool(ok_cS and ok_c0 and ok_d_frac and ok_d_int and ok_cross)))
        print("  b=%d  c_Sigma=%-12s c_0=%-14s d_1=%-10s d_2=%-10s  formula==brute: %s   "
              "(box-restricted d_1 would be %s)" % (b, fstr(cS_b), fstr(c0_b), fstr(d_f[1]), fstr(d_f[2]),
                                                   ok_cS and ok_c0 and ok_d_frac and ok_d_int and ok_cross,
                                                   fstr(d_b[(1, 0, 0, 0)][1])))

    # Wilson neighbour multiplicities behind B_b = (10 d_1 + 2 d_2)/c_0
    counts, deg = wilson_shift_multiplicities()
    REG.add("formula", "wilson graph", "neighbour shift multiplicities {0:2, 1:10, 2:2}, degree 14",
            counts == {0: 2, 1: 10, 2: 2} and deg == 14, value=dict(counts=counts, degree=deg))
    print("  raw Wilson link: neighbour shifts by #unit components = %s, degree g = %d" % (counts, deg))

    # b = 34 exact numbers (closed formula AND exact integer brute force over 34^4 points)
    b = 34
    cS_f, c0_f, d_f = shell_formulas(b)
    cS_i, c0_i, d_i = brute_int(b)
    ok34 = (cS_f == cS_i and c0_f == c0_i and all(d_i[s] == d_f[sum(1 for x in s if x)] for s in d_i))
    REG.add("formula", "tent4D b=34", "closed formulas == exact integer brute force over 34^4 points (81 shifts)", ok34)
    B34 = (10 * d_f[1] + 2 * d_f[2]) / c0_f
    ratio34 = cS_f / c0_f
    lam = Fraction(1, 35)
    gam34 = ratio34 * lam - B34
    REG.add("formula", "tent4D b=34", "B_34 == 6391/75398", B34 == Fraction(6391, 75398), fstr(B34))
    REG.add("formula", "tent4D b=34", "(c_Sigma/c_0)/35 - B_34 == 14/37699 exactly", gam34 == Fraction(14, 37699),
            fstr(gam34))
    # the packet's lambda_b = 2(1-14 tanh beta)/(b+1) at beta = 1/28 is strictly larger than 1/35
    lam_true = 2.0 * (1.0 - 14.0 * math.tanh(1.0 / 28.0)) / 35.0
    gam_true = float(ratio34) * lam_true - float(B34)
    # first b with (c_Sigma/c_0)/(b+1) - B_b > 0 (lambda = 2(1-14/28)/(b+1) = 1/(b+1))
    first_pos = None
    scan = []
    for bb in range(3, 61):
        cS_, c0_, d_ = shell_formulas(bb)
        g_ = (cS_ / c0_) * Fraction(1, bb + 1) - (10 * d_[1] + 2 * d_[2]) / c0_
        scan.append((bb, g_))
        if first_pos is None and g_ > 0:
            first_pos = bb
    REG.add("formula", "tent4D b=34", "b=34 is the first side with positive margin at lambda=1/(b+1)", first_pos == 34,
            first_pos)
    # crude bounds of sec. 1 for b+1 divisible by 4
    crude_ok = True
    for bb in range(3, 100, 4):
        cS_, c0_, d_ = shell_formulas(bb)
        crude_ok &= (c0_ >= Fraction((bb + 1) ** 4, 64)) and (max(d_.values()) / c0_ <= Fraction(128, (bb + 1) ** 2))
    REG.add("formula", "tent4D", "c_0 >= (b+1)^4/64 and max_delta d_delta/c_0 <= 128/(b+1)^2 for b+1 in 4Z, b<100",
            crude_ok)
    res["b34"] = dict(c_Sigma=fstr(cS_f), c_0=fstr(c0_f), d_1=fstr(d_f[1]), d_2=fstr(d_f[2]),
                      c_Sigma_over_c_0=fstr(ratio34), c_Sigma_over_c_0_float=float(ratio34),
                      B=fstr(B34), B_float=float(B34), gamma_at_lambda_1_35=fstr(gam34),
                      gamma_at_lambda_1_35_float=float(gam34),
                      equality_at_lambda_1_35=bool(gam34 == Fraction(14, 37699)),
                      lambda_packet_formula_float=lam_true, gamma_at_packet_lambda_float=gam_true,
                      strict_for_packet_lambda=bool(lam_true > 1.0 / 35.0),
                      first_side_with_positive_margin=first_pos,
                      margin_b33=fstr(dict(scan)[33]), margin_b35=fstr(dict(scan)[35]))
    print("  b=34: c_Sigma = %s, c_0 = %s, d_1 = %s, d_2 = %s" % (fstr(cS_f), fstr(c0_f), fstr(d_f[1]), fstr(d_f[2])))
    print("        c_Sigma/c_0 = %s = %.9f" % (fstr(ratio34), float(ratio34)))
    print("        B_34 = (10 d_1 + 2 d_2)/c_0 = %s   [claimed 6391/75398: %s]" % (fstr(B34), B34 == Fraction(6391, 75398)))
    print("        (c_Sigma/c_0)*(1/35) - B_34 = %s   [claimed 14/37699: %s]  -> EQUALITY at lambda = 1/35"
          % (fstr(gam34), gam34 == Fraction(14, 37699)))
    print("        with the packet's lambda_b = 2(1-14 tanh(1/28))/35 = %.10f > 1/35 = %.10f the margin is %.6e"
          " > 14/37699 = %.6e (strict)" % (lam_true, 1 / 35.0, gam_true, 14 / 37699.0))
    print("        first side with positive margin at lambda=1/(b+1): b = %s  (b=33: %.3e, b=35: %.3e)"
          % (first_pos, float(dict(scan)[33]), float(dict(scan)[35])))
    # model-independent cap (info, not a claim of the packet): a function of one corner link gives
    # lambda_b <= smallest weight = 2/(b+1), hence gamma <= (c_Sigma/c_0) * 2/(b+1) - B_b for every beta
    caps = {}
    for bb in range(3, 121):
        cS_, c0_, d_ = shell_formulas(bb)
        caps[bb] = (cS_ / c0_) * Fraction(2, bb + 1) - (10 * d_[1] + 2 * d_[2]) / c0_
    cap_first = min(bb for bb, v in caps.items() if v > 0)
    cap_best = max(caps, key=lambda bb: caps[bb])
    res["wilson_cap_lambda_le_min_weight"] = dict(first_b_with_positive_cap=cap_first, argmax_b=cap_best,
                                                  max_cap=fstr(caps[cap_best]), max_cap_float=float(caps[cap_best]))
    print("        cap from lambda_b <= 2/(b+1): gamma <= (c_Sigma/c_0)*2/(b+1) - B_b is <= 0 for b <= %d and maximal"
          " (%.5f) at b = %d" % (cap_first - 1, float(caps[cap_best]), cap_best))
    return res


# ======================================================================================
# PART 2 -- models, operators on L^2(mu)
# ======================================================================================
SPIN = np.array([1.0, -1.0])
ISING = np.outer(SPIN, SPIN)


def greedy_colouring(nbrs):
    n = len(nbrs)
    col = [-1] * n
    for v in range(n):
        used = {col[u] for u in nbrs[v] if col[u] >= 0}
        c = 0
        while c in used:
            c += 1
        col[v] = c
    return [[v for v in range(n) if col[v] == c] for c in range(max(col) + 1)]


def bfs_dist(nbrs):
    n = len(nbrs)
    D = np.full((n, n), -1, dtype=int)
    for s in range(n):
        D[s, s] = 0
        frontier = [s]
        while frontier:
            nxt = []
            for v in frontier:
                for u in nbrs[v]:
                    if D[s, u] < 0:
                        D[s, u] = D[s, v] + 1
                        nxt.append(u)
            frontier = nxt
    assert (D >= 0).all(), "interaction graph must be connected"
    return D


def embed(table, axes, ndim, q):
    """Reshape/transpose `table` (one axis per entry of `axes`, all distinct) so that it broadcasts inside an
    ndim-dimensional tensor with table axis k sitting on tensor axis axes[k]."""
    order = np.argsort(axes)
    shp = [1] * ndim
    for a in axes:
        shp[a] = q
    return np.transpose(table, order).reshape(shp)


class Model:
    """Finite Gibbs measure  mu(sigma) ~ exp( sum_terms t[sigma_{v_1},...,sigma_{v_k}] )  on [q]^n.
    Terms may be 1-body (fields / frozen neighbours), 2-body, or k-body (plaquettes).
    Each variable i has a lattice position pos[i] in Z^d; periods[a] = L (torus axis) or None (open axis).
    i ~ j iff they share an interaction term."""

    def __init__(self, name, q, pos, periods, pair_terms, site_terms=None, colours=None, symmetries=None,
                 family=None, terms=None, params=None):
        self.name = name
        self.family = family or name
        self.params = params or {}
        self.q = q
        self.pos = [tuple(p) for p in pos]
        self.n = len(self.pos)
        self.periods = tuple(periods)
        self.d = len(self.periods)
        self.terms = [((int(i), int(j)), np.asarray(t, dtype=float)) for (i, j, t) in pair_terms]
        self.terms += [((int(i),), np.asarray(f, dtype=float)) for i, f in (site_terms or {}).items()]
        self.terms += [(tuple(int(v) for v in vs), np.asarray(t, dtype=float)) for (vs, t) in (terms or [])]
        self.nbrs = [set() for _ in range(self.n)]
        for vs, t in self.terms:
            assert len(set(vs)) == len(vs) and t.shape == (q,) * len(vs)
            for a in vs:
                for c in vs:
                    if a != c:
                        self.nbrs[a].add(c)
        self.g = max(len(x) for x in self.nbrs)
        self.colours = [list(c) for c in (colours if colours is not None else greedy_colouring(self.nbrs))]
        self.K = len(self.colours)
        self.symmetries = symmetries or []          # axis permutations leaving mu invariant (translations)
        self.ti = bool(self.symmetries)
        self.dist = bfs_dist(self.nbrs)
        self.dim = q ** self.n

    def colouring_is_proper(self):
        col = {}
        for c, cls in enumerate(self.colours):
            for i in cls:
                if i in col:
                    return False
                col[i] = c
        if len(col) != self.n:
            return False
        return all(col[i] != col[j] for i in range(self.n) for j in self.nbrs[i])

    def log_weight_tensor(self):
        n, q = self.n, self.q
        lw = np.zeros((q,) * n)
        for vs, t in self.terms:
            lw = lw + embed(t, vs, n, q)
        return lw


# ---- model factories ------------------------------------------------------------------
def ising_ring(N, J):
    pair = [(i, (i + 1) % N, J * ISING) for i in range(N)]
    col = [[i for i in range(N) if i % 2 == c] for c in range(2)] if N % 2 == 0 else None
    return Model("Ising ring N=%d J=%g" % (N, J), 2, [(i,) for i in range(N)], (N,), pair, colours=col,
                 symmetries=[tuple((i + 1) % N for i in range(N))], family="ising_ring", params=dict(J=J))


def potts_ring(N, beta, q=3):
    pair = [(i, (i + 1) % N, beta * np.eye(q)) for i in range(N)]
    col = [[i for i in range(N) if i % 2 == c] for c in range(2)] if N % 2 == 0 else None
    return Model("Potts(q=%d) ring N=%d beta=%g" % (q, N, beta), q, [(i,) for i in range(N)], (N,), pair,
                 colours=col, symmetries=[tuple((i + 1) % N for i in range(N))], family="potts_ring")


def ising_ladder(Nc, Jleg, Jrung):
    def idx(x, y):
        return 2 * (x % Nc) + y
    pos = [(x,) for x in range(Nc) for _ in range(2)]
    pair = []
    for x in range(Nc):
        pair.append((idx(x, 0), idx(x, 1), Jrung * ISING))
        for y in range(2):
            pair.append((idx(x, y), idx(x + 1, y), Jleg * ISING))
    col = [[v for v in range(2 * Nc) if ((v // 2) + (v % 2)) % 2 == c] for c in range(2)] if Nc % 2 == 0 else None
    sym = [tuple(idx(x + 1, y) for x in range(Nc) for y in range(2))]
    return Model("Ising ladder 2x%d Jleg=%g Jrung=%g" % (Nc, Jleg, Jrung), 2, pos, (Nc,), pair, colours=col,
                 symmetries=sym, family="ising_ladder")


def ising_open_chain(N, J, left, right):
    """Open chain of N active spins at positions 1..N with FROZEN neighbours left/right in {+1,-1,0(free)}."""
    pair = [(i, i + 1, J * ISING) for i in range(N - 1)]
    site = {}
    if left:
        site[0] = J * left * SPIN
    if right:
        site[N - 1] = site.get(N - 1, 0.0) + J * right * SPIN
    lab = {1: "+", -1: "-", 0: "free"}
    return Model("Ising open chain N=%d J=%g bc=(%s,%s)" % (N, J, lab[left], lab[right]), 2,
                 [(i + 1,) for i in range(N)], (None,), pair, site_terms=site, family="ising_open_chain")


def ising_ring_disordered(N, seed, Jscale, hscale):
    rng = np.random.default_rng(seed)
    Js = rng.uniform(-Jscale, Jscale, N)
    hs = rng.uniform(-hscale, hscale, N)
    pair = [(i, (i + 1) % N, Js[i] * ISING) for i in range(N)]
    site = {i: hs[i] * SPIN for i in range(N)}
    col = [[i for i in range(N) if i % 2 == c] for c in range(2)]
    return Model("Ising ring N=%d random J_i in[-%g,%g], h_i in[-%g,%g], seed %d" % (N, Jscale, Jscale, hscale, hscale, seed),
                 2, [(i,) for i in range(N)], (N,), pair, site_terms=site, colours=col, family="ising_ring_disordered")


def ising_ring_nnn(N, J1, J2):
    pair = [(i, (i + 1) % N, J1 * ISING) for i in range(N)] + [(i, (i + 2) % N, J2 * ISING) for i in range(N)]
    return Model("Ising ring N=%d NN J1=%g + NNN J2=%g" % (N, J1, J2), 2, [(i,) for i in range(N)], (N,), pair,
                 symmetries=[tuple((i + 1) % N for i in range(N))], family="ising_ring_nnn")


def ising_torus(Lx, Ly, J):
    def idx(x, y):
        return (x % Lx) * Ly + (y % Ly)
    pos = [(x, y) for x in range(Lx) for y in range(Ly)]
    pair = []
    for x in range(Lx):
        for y in range(Ly):
            pair.append((idx(x, y), idx(x + 1, y), J * ISING))
            pair.append((idx(x, y), idx(x, y + 1), J * ISING))
    col = [[idx(x, y) for x in range(Lx) for y in range(Ly) if (x + y) % 2 == c] for c in range(2)] \
        if (Lx % 2 == 0 and Ly % 2 == 0) else None
    sym = [tuple(idx(x + 1, y) for x in range(Lx) for y in range(Ly)),
           tuple(idx(x, y + 1) for x in range(Lx) for y in range(Ly))]
    return Model("Ising torus %dx%d J=%g" % (Lx, Ly, J), 2, pos, (Lx, Ly), pair, colours=col, symmetries=sym,
                 family="ising_torus")


def ising_box(Lx, Ly, J, Jdiag, boundary, seed=0):
    """Open (Dirichlet) 2D box with frozen exterior spins: boundary in {'plus','free','random'}."""
    rng = np.random.default_rng(seed)
    inside = {(x, y): k for k, (x, y) in enumerate((x, y) for x in range(1, Lx + 1) for y in range(1, Ly + 1))}
    pos = list(inside)
    frozen = {}

    def ext_spin(p):
        if p not in frozen:
            frozen[p] = {"plus": 1.0, "free": 0.0}.get(boundary, None)
            if frozen[p] is None:
                frozen[p] = float(rng.choice([-1.0, 1.0]))
        return frozen[p]

    steps = [((1, 0), J), ((0, 1), J)]
    if Jdiag:
        steps += [((1, 1), Jdiag), ((1, -1), Jdiag)]
    pair = []
    site = {}
    for p, k in inside.items():
        for (dx, dy), c in steps:
            for sgn in (1, -1):
                p2 = (p[0] + sgn * dx, p[1] + sgn * dy)
                if p2 in inside:
                    if sgn == 1:
                        pair.append((k, inside[p2], c * ISING))
                else:
                    s = ext_spin(p2)
                    if s:
                        site[k] = site.get(k, 0.0) + c * s * SPIN
    return Model("Ising box %dx%d J=%g Jdiag=%g bc=%s" % (Lx, Ly, J, Jdiag, boundary), 2, pos, (None, None), pair,
                 site_terms=site, family="ising_box")


def ising_cylinder(Lx, Ly, J, boundary, seed=0):
    """Periodic in x (period Lx), open in y: active rows y = 1..Ly between two FROZEN rows y = 0 and y = Ly+1.
    This is the packet's geometry (periodic 'space', clipped 'time').  No symmetry is declared, so every clipped
    window shape and every window position is examined."""
    rng = np.random.default_rng(seed)

    def idx(x, y):
        return (x % Lx) * Ly + (y - 1)
    pos = [(x, y) for x in range(Lx) for y in range(1, Ly + 1)]
    pair = []
    site = {}
    for x in range(Lx):
        for y in range(1, Ly + 1):
            pair.append((idx(x, y), idx(x + 1, y), J * ISING))
            if y < Ly:
                pair.append((idx(x, y), idx(x, y + 1), J * ISING))
            for yy in (y - 1, y + 1):
                if yy in (0, Ly + 1):
                    sfro = 1.0 if boundary == "plus" else float(rng.choice([-1.0, 1.0]))
                    site[idx(x, y)] = site.get(idx(x, y), 0.0) + J * sfro * SPIN
    return Model("Ising cylinder %dx%d (x periodic, y frozen-%s) J=%g" % (Lx, Ly, boundary, J), 2, pos, (Lx, None), pair,
                 site_terms=site, family="ising_cylinder")


def z2_gauge_box(Px, Py, beta, kappa=0.0):
    """2D Z2 lattice gauge theory on an open box of Px x Py plaquettes (free boundary):
    weight exp(beta * sum_plaquettes s s s s + kappa * sum_links s).  Variables are the links; the position of a
    link is its base point (two link directions per base point), exactly like the raw links of the packet.
    A bulk link has 6 neighbours: 1 at the same base point, 4 at axial unit shifts, 1 at a two-component shift."""
    var = {}
    pos = []
    for x in range(Px + 1):
        for y in range(Py + 1):
            if x < Px:
                var[(x, y, 0)] = len(pos)
                pos.append((x, y))
            if y < Py:
                var[(x, y, 1)] = len(pos)
                pos.append((x, y))
    plaq = np.zeros((2, 2, 2, 2))
    for a, c, e, f in itertools.product(range(2), repeat=4):
        plaq[a, c, e, f] = beta * SPIN[a] * SPIN[c] * SPIN[e] * SPIN[f]
    terms = []
    for x in range(Px):
        for y in range(Py):
            terms.append(((var[(x, y, 0)], var[(x + 1, y, 1)], var[(x, y + 1, 0)], var[(x, y, 1)]), plaq))
    site = {v: kappa * SPIN for v in var.values()} if kappa else None
    return Model("Z2 gauge box %dx%d plaquettes beta=%g kappa=%g" % (Px, Py, beta, kappa), 2, pos, (None, None), [],
                 site_terms=site, terms=terms, family="z2_gauge")


# ---- weights ------------------------------------------------------------------------------
def tent(b, u):
    for x in u:
        if x < 1 or x > b:
            return Fraction(0)
    return Fraction(2 * min(min(x, b + 1 - x) for x in u), b + 1)


class Weight:
    """Nonnegative weight on the box {1..b}^d, zero outside.  Exact rational arithmetic."""

    def __init__(self, b, d, func=None, label=None):
        self.b, self.d = b, d
        f = func or (lambda u: tent(b, u))
        self.label = label or (("tent b=%d" % b) if d == 1 else ("tent%dD b=%d" % (d, b)))
        self.vals = {u: Fraction(f(u)) for u in itertools.product(range(1, b + 1), repeat=d)}
        assert all(v >= 0 for v in self.vals.values())
        self.c0 = sum((v * v for v in self.vals.values()), Fraction(0))
        self.cS = sum(self.vals.values(), Fraction(0))
        self._d = {}
        self._dres = {}

    def __call__(self, u):
        return self.vals.get(tuple(u), Fraction(0))

    def dshift(self, delta):
        """d_delta = 1/2 sum_{u in Z^d} (w(u) - w(u+delta))^2   (full sum, w extended by zero)."""
        delta = tuple(delta)
        if delta not in self._d:
            pts = set(self.vals) | {tuple(a - e for a, e in zip(u, delta)) for u in self.vals}
            self._d[delta] = sum(((self(u) - self(tuple(a + e for a, e in zip(u, delta)))) ** 2 for u in pts),
                                 Fraction(0)) / 2
        return self._d[delta]

    def dshift_restricted(self, delta):
        """WRONG variant (control): u restricted to the box."""
        delta = tuple(delta)
        if delta not in self._dres:
            self._dres[delta] = sum(((self(u) - self(tuple(a + e for a, e in zip(u, delta)))) ** 2
                                     for u in self.vals), Fraction(0)) / 2
        return self._dres[delta]


def window_table(model, weight):
    """All translates z of the box that meet the active set: list of (z, {variable: weight>0})."""
    d, b = weight.d, weight.b
    assert d == model.d
    ranges = []
    for a in range(d):
        L = model.periods[a]
        coords = [p[a] for p in model.pos]
        if L is None:
            ranges.append(range(min(coords) - b, max(coords)))
        else:
            assert L >= b, "torus period must be at least the window side"
            ranges.append(range(L))
    windows = []
    for z in itertools.product(*ranges):
        wts = {}
        for i, p in enumerate(model.pos):
            rel = []
            for a in range(d):
                r = p[a] - z[a]
                if model.periods[a] is not None:
                    r = ((r - 1) % model.periods[a]) + 1
                rel.append(r)
            wv = weight(tuple(rel))
            if wv > 0:
                wts[i] = wv
        if wts:
            windows.append((z, wts))
    return windows


def lift(model, i, j):
    """Minimal periodic lift of u_j - u_i."""
    out = []
    for a in range(model.d):
        r = model.pos[j][a] - model.pos[i][a]
        L = model.periods[a]
        if L is not None:
            r = (r + L // 2) % L - L // 2
        out.append(r)
    return tuple(out)


# ---- single-site conditional expectations ---------------------------------------------------
def site_projectors(sq, q, n):
    """Pi~_i = D^{1/2} Pi_i D^{-1/2} as sparse symmetric matrices, built from sqrt(mu) (flat, C order).
    Fibrewise  Pi~_i = |phi_i><phi_i|  with phi_i = sqrt(mu)/sqrt(sum over sigma_i of mu)."""
    dim = q ** n
    idx = np.arange(dim, dtype=np.int64)
    mu = sq * sq
    out = []
    for i in range(n):
        stride = q ** (n - 1 - i)
        digit = (idx // stride) % q
        base = idx - digit * stride
        fibre = np.bincount(base, weights=mu, minlength=dim)
        phi = sq / np.sqrt(fibre[base])
        cols = base[:, None] + stride * np.arange(q, dtype=np.int64)[None, :]
        data = phi[:, None] * phi[cols]
        rows = np.repeat(idx, q)
        out.append(sp.csr_matrix((data.ravel(), (rows, cols.ravel())), shape=(dim, dim)))
    return out


def cond_exp_tensor(mu_t, F_t, i):
    """E[F | all but i] by direct marginalisation of the joint law (independent of site_projectors)."""
    return np.broadcast_to((mu_t * F_t).sum(axis=i, keepdims=True) / mu_t.sum(axis=i, keepdims=True), F_t.shape)


def cond_exp_local(model, F_t, i):
    """E[F | all but i] from the LOCAL specification: p(s | neighbours) ~ exp(sum of the terms containing i)."""
    n, q = model.n, model.q
    shp_i = [1] * n
    shp_i[i] = q
    lw = np.zeros(shp_i)
    for vs, t in model.terms:
        if i in vs:
            lw = lw + embed(t, vs, n, q)
    p = np.exp(lw - lw.max(axis=i, keepdims=True))
    p = p / p.sum(axis=i, keepdims=True)
    return np.broadcast_to((p * F_t).sum(axis=i, keepdims=True), F_t.shape)


def block_keys(q, n, variables, dim):
    """Integer encoding of the configuration restricted to `variables` for every global state."""
    idx = np.arange(dim, dtype=np.int64)
    key = np.zeros(dim, dtype=np.int64)
    for i in variables:
        key = key * q + (idx // q ** (n - 1 - i)) % q
    return key


class Global:
    def __init__(self, model):
        self.model = model
        lw = model.log_weight_tensor()
        mu = np.exp(lw - lw.max())
        mu /= mu.sum()
        self.mu_t = mu
        self.mu = mu.ravel().copy()
        self.sq = np.sqrt(self.mu)
        self.dim = self.mu.size
        self.P = site_projectors(self.sq, model.q, model.n)
        I = sp.identity(self.dim, format="csr")
        self.h = [(I - P).tocsr() for P in self.P]
        H = self.h[0].copy()
        for x in self.h[1:]:
            H = H + x
        self.H = H.tocsr()
        self.dense = self.dim <= DENSE_LIMIT

    def apply_Q(self, V):
        for cls in self.model.colours:                 # colour 1 acts first
            for i in cls:
                V = self.P[i] @ V
        return V

    def apply_Qt(self, V):
        for cls in reversed(self.model.colours):
            for i in cls:
                V = self.P[i] @ V
        return V

    def apply_R(self, V):
        return self.apply_Qt(self.apply_Q(V))


def lanczos_extreme(matvec, dim, phi0, shift, which, k=2, tol=1e-12, seed=0):
    """Extreme eigenvalues of  A + shift*|phi0><phi0|  (deflation of the constant mode) by ARPACK."""
    rng = np.random.default_rng(seed)
    op = spla.LinearOperator((dim, dim), matvec=lambda v: matvec(v) + shift * phi0 * float(phi0 @ v), dtype=np.float64)
    converged = True
    try:
        vals = spla.eigsh(op, k=k, which=which, tol=tol, v0=rng.standard_normal(dim), ncv=max(4 * k + 30, 60),
                          maxiter=50000, return_eigenvectors=False)
    except spla.ArpackNoConvergence as exc:      # pragma: no cover
        vals = exc.eigenvalues
        converged = False
    return np.sort(np.asarray(vals)), converged


# ---- window (conditional) problem ---------------------------------------------------------------
def window_gaps(model, wts, drop_exterior=False):
    """For one window (dict variable -> weight) and EVERY configuration eta of the touching exterior:
    build the conditional law of the window from the interaction terms, the single-site conditional
    expectations under that law, and A_eta = sum_i w_i (I - Pi_i^eta); return its two lowest eigenvalues.
    lambda(eta) = second-smallest eigenvalue = inf <F, A F>/Var(F)."""
    q = model.q
    W = sorted(wts)
    loc = {v: a for a, v in enumerate(W)}
    k = len(W)
    bd = sorted({j for i in W for j in model.nbrs[i]} - set(W))
    dimW = q ** k
    wf = [float(wts[i]) for i in W]
    out = []
    etas = [()] if drop_exterior else itertools.product(range(q), repeat=len(bd))
    for eta in etas:
        eta_of = {} if drop_exterior else dict(zip(bd, eta))
        lw = np.zeros((q,) * k)
        for vs, t in model.terms:
            inside = [v for v in vs if v in loc]
            if not inside:
                continue
            if any((v not in loc) and (v not in eta_of) for v in vs):
                assert drop_exterior          # only possible when the coupling to the exterior is being dropped
                continue
            sub = t[tuple(slice(None) if v in loc else eta_of[v] for v in vs)]
            lw = lw + embed(sub, [loc[v] for v in inside], k, q)
        mu = np.exp(lw - lw.max())
        mu /= mu.sum()
        projs = site_projectors(np.sqrt(mu).ravel(), q, k)
        A = sp.identity(dimW, format="csr") * sum(wf)
        for a in range(k):
            A = A - wf[a] * projs[a]
        if dimW <= 4096:
            ev = np.linalg.eigvalsh(A.toarray())
            ev0, lam_eta = float(ev[0]), float(ev[1])
        else:
            # window too large for dense algebra (e.g. 2^16 states): A sqrt(mu) = 0 is checked directly and the
            # smallest eigenvalue on the orthogonal complement comes from ARPACK (constant mode deflated upwards)
            phi0 = np.sqrt(mu).ravel()
            A = A.tocsr()
            ev0 = float(np.abs(A @ phi0).max())
            vals, conv = lanczos_extreme(lambda v, A=A: A @ v, dimW, phi0, sum(wf) + 1.0, "SA", k=4, tol=1e-11)
            assert conv, "ARPACK did not converge on a window problem"
            lam_eta = float(vals[0])
        out.append(dict(eta=tuple(eta), ev0=ev0, lam=lam_eta, mu=mu))
    return W, bd, out


def ising_chain_one_particle_levels(wts, J, lowest_only=False):
    """Independent analytic anchor for the window gap of the nearest-neighbour Ising chain (NOT from the packet).
    For any frozen boundary  Pi_i sigma_i = (t/2)(sigma_{i-1} + sigma_{i+1}),  t = tanh 2J  (a frozen neighbour
    contributes a constant), and Pi_i sigma_j = sigma_j for j != i.  Hence A = sum_i w_i (I - Pi_i) is block
    triangular in the polynomial degree; on degree one it acts on the coefficients by  M = (I - (t/2) Adj) W,
    and the degree-k block is the k-particle free-fermion operator built from M.  The eigenvalues of M are those
    of the symmetric tridiagonal  W^(1/2) (I - (t/2) Adj) W^(1/2);  they are positive, so the smallest one is the
    window gap lambda -- for every exterior (which is why the 4 exteriors of an Ising window are degenerate)."""
    w = np.asarray(wts, dtype=float)
    t = math.tanh(2.0 * J)
    off = -(t / 2.0) * np.sqrt(w[:-1] * w[1:])
    if lowest_only:
        return sla.eigh_tridiagonal(w, off, eigvals_only=True, select="i", select_range=(0, 0))
    return sla.eigh_tridiagonal(w, off, eigvals_only=True)


def criterion(model, weight, all_windows=None):
    """Window-only part of the criterion: exact tent constants, lambda (min over windows and exteriors), gamma."""
    n = model.n
    windows = window_table(model, weight)
    c0, cS = weight.c0, weight.cS
    use_all = (not model.ti) if all_windows is None else all_windows
    win_list = windows if use_all else windows[:1]
    per_window = []
    for (z, wts) in win_list:
        W, bd, res = window_gaps(model, wts)
        per_window.append(dict(z=z, W=W, bd=bd, res=res, lam=min(r["lam"] for r in res),
                               lam_max=max(r["lam"] for r in res), ev0=max(abs(r["ev0"]) for r in res)))
    lam = min(p["lam"] for p in per_window)
    beta_formula = [sum((weight.dshift(lift(model, i, j)) for j in model.nbrs[i]), Fraction(0)) for i in range(n)]
    B = max(beta_formula) / c0
    gamma = float(cS / c0) * lam - float(B)
    return dict(windows=windows, per_window=per_window, lam=lam, B=B, ratio=cS / c0, gamma=gamma,
                beta_formula=beta_formula)


# ---- correlations ---------------------------------------------------------------------------------
def max_correlation(mu_t, A, B, q):
    """sup |Cov(F,G)|/sqrt(Var F Var G) over F = F(sigma_A), G = G(sigma_B): second singular value of
    P(a,b)/sqrt(P(a)P(b))."""
    n = mu_t.ndim
    A = list(A)
    B = list(B)
    keep = sorted(A + B)
    other = tuple(k for k in range(n) if k not in keep)
    P = mu_t.sum(axis=other) if other else mu_t
    P = P.transpose([keep.index(k) for k in A + B]).reshape(q ** len(A), q ** len(B))
    pa = P.sum(1)
    pb = P.sum(0)
    sv = np.linalg.svd(P / np.sqrt(np.outer(pa, pb)), compute_uv=False)
    return (float(sv[1]) if len(sv) > 1 else 0.0), float(sv[0])


def correlation_tests(model, glob):
    n, q = model.n, model.q
    if model.ti:
        bases = [[0], sorted([0, min(model.nbrs[0])])]
    else:
        bases = [[i] for i in range(n)] + [sorted([i, min(model.nbrs[i])]) for i in range(0, n, max(1, n // 3))]
    tests = []
    for A in bases:
        dA = model.dist[A].min(axis=0)
        for s in range(1, int(dA.max()) + 1):
            Bs = [j for j in range(n) if dA[j] >= s]
            rho, s0 = max_correlation(glob.mu_t, A, Bs, q)
            assert abs(s0 - 1.0) < 1e-9
            tests.append(dict(A=A, B=Bs, s=s, rho=rho, kind="block"))
        if len(A) == 1:
            for j in range(n):
                if j != A[0]:
                    rho, _ = max_correlation(glob.mu_t, A, [j], q)
                    tests.append(dict(A=A, B=[j], s=int(dA[j]), rho=rho, kind="site"))
    return tests


def locality_identity(model, glob, A, kmax=3):
    """dev[(k,s)] = max_{a,b} | <1{sigma_A=a}, R^k 1{sigma_B=b}>_mu - mu(a,b) |,  B = {j : dist(j,A) >= s}."""
    n, q = model.n, model.q
    shape = (q,) * n
    akey = block_keys(q, n, A, glob.dim)
    qa = q ** len(A)
    psiA = np.zeros((glob.dim, qa))
    psiA[np.arange(glob.dim), akey] = glob.sq
    dA = model.dist[A].min(axis=0)
    smax = int(dA.max())
    dev = {}
    X = psiA.copy()
    for k in range(1, kmax + 1):
        X = glob.apply_R(X)
        Dm = (X - psiA) * glob.sq[:, None]
        for s in range(1, smax + 1):
            Bs = [j for j in range(n) if dA[j] >= s]
            other = tuple(i for i in range(n) if i not in Bs)
            worst = 0.0
            for a in range(qa):
                worst = max(worst, float(np.abs(Dm[:, a].reshape(shape).sum(axis=other)).max()))
            dev[(k, s)] = worst
    return dev, smax


# ---- model-level analysis (independent of the weight) ------------------------------------------------
def model_level(model, rng, verbose=True, full_checks=False):
    t0 = time.time()
    inst = model.name
    q, n = model.q, model.n
    glob = Global(model)
    shape = (q,) * n
    out = dict(name=model.name, family=model.family, q=q, n=n, dim=glob.dim, g=model.g, K=model.K,
               path="dense" if glob.dense else "Lanczos+exact reductions")

    # --- setup: colouring, symmetry, Pi_i is the true conditional expectation -------------------------
    REG.add("setup", inst, "colouring is proper and covers every variable once (K=%d)" % model.K,
            model.colouring_is_proper())
    for perm in model.symmetries:
        REG.zero("setup", inst, "mu invariant under declared translation", np.abs(glob.mu_t.transpose(perm) - glob.mu_t).max(),
                 tol=1e-14)
    worst = dict(sym=0.0, idem=0.0, const=0.0, tensor=0.0, local=0.0, indep=0.0, orth=0.0, fix=0.0)
    for i in range(n):
        P = glob.P[i]
        worst["sym"] = max(worst["sym"], abs(P - P.T).max())
        worst["idem"] = max(worst["idem"], abs(P @ P - P).max())
        worst["const"] = max(worst["const"], np.abs(P @ glob.sq - glob.sq).max())
        F = rng.standard_normal(glob.dim)
        PF = (P @ (glob.sq * F)) / glob.sq                       # (Pi_i F) in the original representation
        worst["tensor"] = max(worst["tensor"], np.abs(PF - cond_exp_tensor(glob.mu_t, F.reshape(shape), i).ravel()).max())
        worst["local"] = max(worst["local"], np.abs(PF - cond_exp_local(model, F.reshape(shape), i).ravel()).max())
        T = PF.reshape(shape)
        worst["indep"] = max(worst["indep"], float((T.max(axis=i) - T.min(axis=i)).max()))
        G = rng.standard_normal(shape)
        G = np.broadcast_to(G.mean(axis=i, keepdims=True), shape).ravel()        # independent of sigma_i
        worst["orth"] = max(worst["orth"], abs(float(np.sum(glob.mu * (F - PF) * G))))
        worst["fix"] = max(worst["fix"], np.abs((P @ (glob.sq * G)) / glob.sq - G).max())
    REG.zero("setup", inst, "Pi_i symmetric in L2(mu)", worst["sym"], tol=1e-13)
    REG.zero("setup", inst, "Pi_i idempotent", worst["idem"], tol=1e-12)
    REG.zero("setup", inst, "Pi_i 1 = 1", worst["const"], tol=1e-12)
    REG.zero("setup", inst, "Pi_i F == E_mu[F | sigma_{-i}] by direct marginalisation (random F)", worst["tensor"], tol=1e-10)
    REG.zero("setup", inst, "Pi_i F == local-specification (DLR) kernel average (random F)", worst["local"], tol=1e-10)
    REG.zero("setup", inst, "Pi_i F does not depend on sigma_i", worst["indep"], tol=1e-10)
    REG.zero("setup", inst, "E_mu[(F - Pi_i F) G] = 0 for G independent of sigma_i", worst["orth"], tol=1e-11)
    REG.zero("setup", inst, "Pi_i G = G for G independent of sigma_i", worst["fix"], tol=1e-10)
    comm_non = 0.0
    comm_nb = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            c = abs(glob.P[i] @ glob.P[j] - glob.P[j] @ glob.P[i]).max()
            if j in model.nbrs[i]:
                comm_nb = max(comm_nb, c)
            else:
                comm_non = max(comm_non, c)
    REG.zero("A-step", inst, "[Pi_i, Pi_j] = 0 for all non-neighbour pairs", comm_non, tol=1e-12)
    out["max_commutator_neighbours"] = float(comm_nb)

    # --- spectrum of H ------------------------------------------------------------------------------
    REG.zero("setup", inst, "H sqrt(mu) = 0 (constants are in the kernel)", np.abs(glob.H @ glob.sq).max(), tol=1e-10)
    vals, conv = lanczos_extreme(lambda v: glob.H @ v, glob.dim, glob.sq, shift=float(n + 1), which="SA", k=3)
    gap_lanczos = float(vals[0])
    REG.add("setup", inst, "Lanczos for gap(H) converged", conv, [float(x) for x in vals])
    if glob.dense:
        ev = np.linalg.eigvalsh(glob.H.toarray())
        glob.H_ev = ev
        ev0, gap = float(ev[0]), float(ev[1])
        REG.zero("setup", inst, "H has eigenvalue 0 (constants)", ev0, tol=1e-9)
        REG.add("setup", inst, "kernel of H is one-dimensional (gap > 0)", gap > 1e-8, gap)
        REG.zero("setup", inst, "Lanczos gap(H) == dense gap(H) (validates the Lanczos path)", gap_lanczos - gap, tol=1e-9)
    else:
        gap = gap_lanczos
        glob.H_ev = None
    glob.gap = gap
    out["gap_H"] = gap
    out["gap_H_lanczos"] = gap_lanczos
    if model.family == "ising_ring" and n % 2 == 0:
        J = model.params["J"]
        exact = 1.0 - math.tanh(2.0 * abs(J))
        REG.zero("setup", inst, "gap(H) == 1 - tanh(2|J|) (Glauber's exact 1D solution; cross-validation)", gap - exact,
                 tol=1e-8)
        out["gap_H_glauber_exact"] = exact

    # --- sweep Q, R = Q*Q via the exact reduction to range(P_colour1) -------------------------------------
    c1 = set(model.colours[0])
    rest = [i for i in range(n) if i not in c1]
    key = block_keys(q, n, rest, glob.dim)
    m = q ** len(rest)
    marg = np.bincount(key, weights=glob.mu, minlength=m)
    E = np.zeros((glob.dim, m))
    E[np.arange(glob.dim), key] = glob.sq / np.sqrt(marg[key])     # orthonormal basis of range(P_1)
    QE = glob.apply_Q(E)
    Rred = QE.T @ QE
    QHQ = QE.T @ (glob.H @ QE)
    e0 = E.T @ glob.sq
    REG.zero("setup", inst, "reduction basis: E^T E = I, E e0 = sqrt(mu)", max(np.abs(E.T @ E - np.eye(m)).max(),
                                                                         np.abs(E @ e0 - glob.sq).max()), tol=1e-12)
    rv, rvec = np.linalg.eigh(Rred - np.outer(e0, e0))
    r_true = float(rv[-1])
    glob.R_centered_ev = rv                      # nonzero spectrum of R on centred functions (rest is 0)
    glob.r_true = r_true
    out["r_true"] = r_true
    REG.ge("B-step", inst, "R = Q*Q >= 0 on centred functions", rv[0], 0.0)
    g2 = float(model.g ** 2)
    mdl = np.linalg.eigvalsh(g2 * (np.eye(m) - Rred) - QHQ)
    REG.ge("B-step", inst, "detectability inequality  Q* H Q <= g^2 (I - Q*Q)  (min eigenvalue of the difference >= 0)",
           mdl[0], 0.0, scale=g2 * n)
    # effective detectability constant  sup <QF,HQF>/(|F|^2-|QF|^2)
    try:
        geff2 = float(sla.eigh(QHQ, np.eye(m) - Rred + np.outer(e0, e0), eigvals_only=True)[-1])
    except Exception:                               # pragma: no cover
        geff2 = float("nan")
    out["g_eff_sq"] = geff2
    REG.ge("stress", inst, "sharpened (B): r_true <= 1/(1+gap(H)/g^2)", 1.0 / (1.0 + gap / g2), r_true)
    out["r_bound_true_gap"] = 1.0 / (1.0 + gap / g2)

    # vector-level bookkeeping of the detectability proof along the sweep F_j = Pi_j F_{j-1}, v_j = |h_j F_{j-1}|:
    #   sum_j v_j^2 = |F|^2 - |QF|^2   and   |h_i QF| <= sum_{j after i, j ~ i} v_j
    order = [i for cls in model.colours for i in cls]
    tpos = {i: t for t, i in enumerate(order)}
    probes = [E @ rvec[:, -1]]                              # the extremal direction (top eigenvector of R, centred)
    for _ in range(3):
        F = rng.standard_normal(glob.dim)
        probes.append(F - glob.sq * float(glob.sq @ F))
    worst_loss = 0.0
    worst_site = -float("inf")
    worst_dl = -float("inf")
    for F in probes:
        F = F / np.linalg.norm(F)
        cur = F.copy()
        v = {}
        for j in order:
            hF = glob.h[j] @ cur
            v[j] = float(np.linalg.norm(hF))
            cur = cur - hF
        loss = sum(x * x for x in v.values())
        worst_loss = max(worst_loss, abs(loss - (1.0 - float(cur @ cur))))
        hq2 = 0.0
        for i in range(n):
            lhs = float(np.linalg.norm(glob.h[i] @ cur))
            hq2 += lhs * lhs
            worst_site = max(worst_site, lhs - sum(v[j] for j in model.nbrs[i] if tpos[j] > tpos[i]))
        worst_dl = max(worst_dl, hq2 - g2 * loss)
        worst_dl = max(worst_dl, gap * float(cur @ cur) - hq2)       # gap |QF|^2 <= <QF, H QF>
    REG.zero("B-step", inst, "sweep bookkeeping: sum_j v_j^2 == |F|^2 - |QF|^2 (extremal + random centred F)", worst_loss,
             tol=1e-11)
    REG.ge("B-step", inst, "|h_i QF| <= sum_{j after i, j~i} v_j for every site i (extremal + random centred F)", 0.0,
           worst_site)
    REG.ge("B-step", inst, "gap|QF|^2 <= <QF,H QF> <= g^2 (|F|^2 - |QF|^2) (extremal + random centred F)", 0.0, worst_dl)

    if glob.dim <= 1024 and (full_checks or glob.dim <= 512):
        # full-space cross-checks of the reduction, and arbitrary single-site update orders
        Q = glob.apply_Q(np.eye(glob.dim))
        R = Q.T @ Q
        phi = glob.sq
        full_ev = np.linalg.eigvalsh(R - np.outer(phi, phi))
        REG.zero("setup", inst, "reduced r_true == full-space top eigenvalue of R on centred functions",
                 full_ev[-1] - r_true, tol=1e-10)
        full_dl = np.linalg.eigvalsh(g2 * (np.eye(glob.dim) - R) - Q.T @ (glob.H @ Q))
        REG.ge("B-step", inst, "detectability inequality on the FULL space (dense)", full_dl[0], 0.0, scale=g2 * n)
        worst_r = 0.0
        for _ in range(2):
            order = rng.permutation(n)
            V = np.eye(glob.dim) - np.outer(phi, phi)
            for i in order:
                V = glob.P[i] @ V
            worst_r = max(worst_r, float(np.linalg.eigvalsh(V.T @ V)[-1]))
        REG.ge("stress", inst, "random single-site sweep orders: |Q_pi|^2 on centred <= 1/(1+gap/g^2)",
               1.0 / (1.0 + gap / g2), worst_r)
        out["r_random_orders_max"] = worst_r

    # --- correlations and the locality identity <F, R^k G> = <F, G> ---------------------------------------
    tests = correlation_tests(model, glob)
    glob.corr_tests = tests
    K = model.K
    A_sets = [[0], sorted([0, min(model.nbrs[0])])]
    sharp = {}
    worst_claimed = 0.0
    n_claimed = 0
    devs_all = {}
    for A in A_sets:
        dev, smax = locality_identity(model, glob, A, kmax=3)
        devs_all[tuple(A)] = dev
        for (k, s), v in dev.items():
            if 2 * K * k < s:
                worst_claimed = max(worst_claimed, v)
                n_claimed += 1
        for k in (1, 2, 3):
            ok_s = [s for s in range(1, smax + 1) if all(dev[(k, s2)] <= 1e-12 for s2 in range(s, smax + 1))]
            sharp.setdefault(tuple(A), {})[k] = (min(ok_s) if ok_s else None)
    glob.locality_dev = devs_all
    if n_claimed:
        REG.zero("C-step", inst, "locality identity <F,R^k G> = <F,G> whenever 2Kk < s (%d (k,s) cases)" % n_claimed,
                 worst_claimed, tol=1e-12)
    else:
        REG.add("info", inst, "locality identity: no (k,s) with 2Kk < s at this size (max distance %d, K=%d)"
                % (int(model.dist.max()), K), True)
    out["locality_cases_claimed"] = n_claimed
    out["locality_sharp_smin_by_k"] = {str(list(A)): {str(k): v for k, v in d.items()} for A, d in sharp.items()}
    out["max_graph_distance"] = int(model.dist.max())

    # --- stress (C): true gap, true r, and sharp locality ----------------------------------------------------
    th_gap = math.asinh(math.sqrt(gap) / model.g)
    worst1 = worst2 = worst3 = -1.0
    for t in tests:
        m_s = (t["s"] - 1) // (2 * K)
        worst1 = max(worst1, t["rho"] - sech(2 * m_s * th_gap))
        if 0 < r_true < 1:
            worst2 = max(worst2, t["rho"] - 1.0 / math.cosh(m_s * math.acosh(2.0 / r_true - 1.0)))
        # sharp locality: largest k with verified identity for this (A, s)
        dev = devs_all.get(tuple(t["A"]))
        if dev is not None and t["kind"] == "block":
            mk = 0
            for k in (1, 2, 3):
                if dev.get((k, t["s"]), 1.0) <= 1e-12:
                    mk = k
                else:
                    break
            t["m_sharp"] = mk
            worst3 = max(worst3, t["rho"] - sech(2 * mk * th_gap))
    REG.ge("stress", inst, "sharpened (C): rho <= sech(2 m_s asinh(sqrt(gap)/g)) for all tested pairs", 0.0, worst1)
    if worst2 > -1.0:
        REG.ge("stress", inst, "sharpened (C): rho <= 1/T_m(2/r_true - 1) (Chebyshev with the true r)", 0.0, worst2)
    if worst3 > -1.0:
        REG.ge("stress", inst, "sharpened (C): rho <= sech(2 m' theta_gap), m' = max verified locality degree", 0.0, worst3)
    out["time_s"] = time.time() - t0
    if verbose:
        print("  [model] %-58s dim=%-6d g=%d K=%d gap(H)=%.6f r_true=%.6f (DL bound w/ true gap %.6f, g_eff^2=%.3f)  %.1fs"
              % (model.name, glob.dim, model.g, model.K, gap, r_true, 1.0 / (1.0 + gap / g2), geff2, time.time() - t0),
              flush=True)
    return glob, out


# ---- instance-level analysis (model + weight) -----------------------------------------------------------
def bz_blocks(model, glob, wts, rng, max_blocks=None):
    """Spectrum of the GLOBAL operator B_z = sum_i w_i h_i through its exact block structure over the
    configurations of the complement of the window (block-diagonality is asserted from the sparsity pattern)."""
    q, n = model.q, model.n
    W = sorted(wts)
    Wc = [i for i in range(n) if i not in wts]
    Bz = None
    for i in W:
        term = float(wts[i]) * glob.h[i]
        Bz = term if Bz is None else Bz + term
    coo = Bz.tocoo()
    key = block_keys(q, n, Wc, glob.dim)
    wkey = block_keys(q, n, W, glob.dim)
    offdiag = float(np.abs(coo.data[key[coo.row] != key[coo.col]]).sum())
    m = q ** len(W)
    nb = glob.dim // m
    order = np.lexsort((wkey, key))
    Bp = Bz.tocsr()[order][:, order]
    blocks = list(range(nb))
    if max_blocks is not None and nb > max_blocks:
        blocks = sorted(rng.choice(nb, size=max_blocks, replace=False).tolist())
    lam_blocks = []
    ev0 = 0.0
    if max_blocks is None:
        arr = Bp.toarray().reshape(nb, m, nb, m)
        diag = arr[np.arange(nb), :, np.arange(nb), :]
        evs = np.linalg.eigvalsh(diag)
        ev0 = float(np.abs(evs[:, 0]).max())
        lam_blocks = evs[:, 1].tolist() if m > 1 else []
    else:
        for bi in blocks:
            evs = np.linalg.eigvalsh(Bp[bi * m:(bi + 1) * m, bi * m:(bi + 1) * m].toarray())
            ev0 = max(ev0, abs(float(evs[0])))
            lam_blocks.append(float(evs[1]))
    # which exterior configuration does each examined block carry (for the comparison with window_gaps)?
    return dict(offdiag=offdiag, ev0=ev0, lam_blocks=lam_blocks, blocks=blocks, nblocks=nb, block_dim=m,
                order=order, key=key)


def analyse_instance(model, glob, mout, weight, rng, rows, controls=False, hypothesis_note=None):
    t0 = time.time()
    q, n = model.q, model.n
    inst = "%s | %s" % (model.name, weight.label)
    c0, cS = weight.c0, weight.cS
    crit = criterion(model, weight)
    windows = crit["windows"]
    zero = Fraction(0)

    # ---------- exact coefficient identities ---------------------------------------------------------------
    col = [sum((w.get(i, zero) for _, w in windows), zero) for i in range(n)]
    sqs = [sum((w.get(i, zero) ** 2 for _, w in windows), zero) for i in range(n)]
    REG.add("A-step", inst, "sum_z w(u_i - z) == c_Sigma for every variable (exact)", all(x == cS for x in col))
    REG.add("A-step", inst, "sum_z w(u_i - z)^2 == c_0 for every variable (exact)", all(x == c0 for x in sqs))
    cij = {}
    for i in range(n):
        for j in range(i + 1, n):
            cij[(i, j)] = sum((w.get(i, zero) * w.get(j, zero) for _, w in windows), zero)
    REG.add("A-step", inst, "0 <= c_ij <= c_0 for all pairs (exact)", all(0 <= v <= c0 for v in cij.values()))
    pair_ok = all(c0 - cij[(min(i, j), max(i, j))] == weight.dshift(lift(model, i, j))
                  for i in range(n) for j in model.nbrs[i])
    REG.add("A-step", inst, "c_0 - c_ij == d_{u_j-u_i} for all neighbour pairs (exact)", pair_ok)
    beta_exact = [sum((c0 - cij[(min(i, j), max(i, j))] for j in model.nbrs[i]), zero) for i in range(n)]
    beta = crit["beta_formula"]
    B = crit["B"]
    lam = crit["lam"]
    gamma = crit["gamma"]
    ratio = crit["ratio"]

    # ---------- window certificates --------------------------------------------------------------------------
    pw = crit["per_window"]
    REG.zero("setup", inst, "window operators annihilate constants (smallest eigenvalue 0)", max(p["ev0"] for p in pw),
             tol=1e-10)
    REG.add("setup", inst, "window kernels are one-dimensional (lambda > 0)", lam > 1e-9, lam)
    cap_slack = min(float(min(dict(next(w for (z, w) in windows if z == p["z"])).values())) - p["lam"] for p in pw)
    REG.ge("stress", inst, "lambda(window) <= smallest weight in the window (one-site test function), every window",
           cap_slack, 0.0)
    if model.family == "ising_ring" and weight.d == 1:
        lam1 = float(ising_chain_one_particle_levels([float(weight((u,))) for u in range(1, weight.b + 1)],
                                                     model.params["J"], lowest_only=True)[0])
        REG.zero("stress", inst, "window gap lambda == exact one-particle value of the Ising chain, every exterior "
                 "(independent analytic anchor)", max(abs(r["lam"] - lam1) for p in pw for r in p["res"]), tol=1e-9)
    first = pw[0]
    lam_by_eta = {"".join(str(x) for x in r["eta"]): r["lam"] for r in first["res"]}
    lam_max_ext = max(p["lam_max"] for p in pw)
    lam_free = min(r["lam"] for r in window_gaps(model, windows[0][1], drop_exterior=True)[2])
    # conditional law of the window: interaction-built law == conditional of the global mu
    worst_law = 0.0
    for pi in sorted(set(np.linspace(0, len(pw) - 1, 4).astype(int).tolist())):
        p = pw[pi]
        z, wts = windows[pi]
        assert z == p["z"]
        Wc = [i for i in range(n) if i not in wts]
        for _ in range(3):
            omega = {i: int(rng.integers(q)) for i in Wc}
            sl = tuple(slice(None) if i in wts else omega[i] for i in range(n))
            cond = glob.mu_t[sl]
            cond = cond / cond.sum()
            eta = tuple(omega[j] for j in p["bd"])
            ref = next(r["mu"] for r in p["res"] if r["eta"] == eta)
            worst_law = max(worst_law, float(np.abs(cond - ref).max()))
    REG.zero("setup", inst, "window law built from interactions == conditional law of the global mu given the outside",
             worst_law, tol=1e-12)

    # ---------- (A1): global B_z^2 >= lambda B_z, kernel = functions of the complement ---------------------------
    a1_worst = 0.0
    a1_min = float("inf")
    a1_off = 0.0
    a1_eq = 0.0
    for p in pw:
        wts = dict(next(w for (z, w) in windows if z == p["z"]))
        blk = bz_blocks(model, glob, wts, rng, max_blocks=None if glob.dim <= 4096 else 6)
        a1_off = max(a1_off, blk["offdiag"])
        a1_worst = max(a1_worst, blk["ev0"])
        if blk["lam_blocks"]:
            a1_min = min(a1_min, min(blk["lam_blocks"]))
            if glob.dim <= 4096:
                a1_eq = max(a1_eq, abs(min(blk["lam_blocks"]) - p["lam"]))
    REG.zero("A-step", inst, "B_z is block diagonal over outside configurations; each block kills exactly the constants",
             max(a1_off, a1_worst), tol=1e-10)
    REG.ge("A-step", inst, "B_z^2 >= lambda B_z globally (smallest nonzero eigenvalue of every examined block >= lambda)",
           a1_min, lam)
    if glob.dim <= 4096:
        REG.zero("A-step", inst, "smallest nonzero eigenvalue of global B_z == min over exteriors of the window gap",
                 a1_eq, tol=1e-9)

    # ---------- (A2),(A3): sum_z B_z = c_Sigma H ;  sum_z B_z^2 <= c_0 H^2 + sum_i beta_i h_i -------------------
    S = None
    SB = None
    for (z, wts) in windows:
        Bz = None
        for i, wv in wts.items():
            term = float(wv) * glob.h[i]
            Bz = term if Bz is None else Bz + term
        Bz = Bz.tocsr()
        S = Bz @ Bz if S is None else S + Bz @ Bz
        SB = Bz if SB is None else SB + Bz
    H = glob.H
    REG.zero("A-step", inst, "sum_z B_z == c_Sigma H (operator identity)", abs(SB - float(cS) * H).max(), tol=1e-11)
    if not hasattr(glob, "H2"):
        glob.H2 = (H @ H).tocsr()
    H2 = glob.H2
    pen = None
    for i in range(n):
        term = float(beta[i]) * glob.h[i]
        pen = term if pen is None else pen + term
    M3 = (float(c0) * H2 + pen - S).tocsr()
    # PSD certificate: M3 = sum_{i~j} (c0-c_ij)(h_i+h_j)^2 + sum_{i!~j} 2(c0-c_ij) h_i h_j   (uses exact beta)
    cert = None
    pen_exact = None
    for i in range(n):
        term = float(beta_exact[i]) * glob.h[i]
        pen_exact = term if pen_exact is None else pen_exact + term
        for j in range(i + 1, n):
            cc = float(c0 - cij[(i, j)])
            if cc == 0.0:
                continue
            if j in model.nbrs[i]:
                hh = (glob.h[i] + glob.h[j]).tocsr()
                term = cc * (hh @ hh)
            else:
                term = 2.0 * cc * (glob.h[i] @ glob.h[j])
            cert = term if cert is None else cert + term
    M3_exact = (float(c0) * H2 + pen_exact - S).tocsr()
    REG.zero("A-step", inst, "c_0 H^2 + sum_i beta_i h_i - sum_z B_z^2 == sum of manifestly PSD pair terms (sparse identity)",
             abs(M3_exact - cert).max() if cert is not None else abs(M3_exact).max(), tol=1e-10)
    scale3 = float(c0) * n * n
    if glob.dense:
        m3_min = float(np.linalg.eigvalsh(M3.toarray())[0])
    else:
        vals, conv = lanczos_extreme(lambda v: M3 @ v, glob.dim, glob.sq, shift=scale3, which="SA", k=2, tol=1e-10)
        m3_min = float(vals[0])
        REG.add("setup", inst, "Lanczos for the Knabe operator inequality converged", conv)
    REG.ge("A-step", inst, "sum_z B_z^2 <= c_0 H^2 + sum_i h_i sum_{j~i} d_{u_j-u_i}  (min eigenvalue of difference >= 0)",
           m3_min, 0.0, scale=scale3)

    # ---------- (A): H^2 >= gamma H --------------------------------------------------------------------------
    gap = glob.gap
    applicable = gamma > 0
    if applicable:
        if glob.H_ev is not None:
            e = glob.H_ev[1:]
            REG.ge("A", inst, "H^2 - gamma H >= 0 on the centred space (min over the full spectrum of e^2 - gamma e)",
                   float(np.min(e * e - gamma * e)), 0.0, scale=float(n * n))
        REG.ge("A", inst, "gap(H) >= gamma", gap, gamma)

    # ---------- (B) ---------------------------------------------------------------------------------------------
    g = model.g
    K = model.K
    r_true = glob.r_true
    r_bound = 1.0 / (1.0 + gamma / g ** 2) if applicable else None
    if applicable:
        REG.ge("B", inst, "max eigenvalue of R=Q*Q on centred functions <= 1/(1+gamma/g^2)", r_bound, r_true)

    # ---------- (C) ---------------------------------------------------------------------------------------------
    c_summary = dict(nontrivial=0, worst_rho=None, bound_at_worst=None, max_ratio=None, examples=[])
    if applicable:
        theta = math.asinh(math.sqrt(gamma) / g)
        worst_slack = float("inf")
        for t in glob.corr_tests:
            m_s = (t["s"] - 1) // (2 * K)
            eps = sech(2 * m_s * theta)
            worst_slack = min(worst_slack, eps - t["rho"])
            if m_s >= 1:
                c_summary["nontrivial"] += 1
                ratio_c = t["rho"] / eps
                if c_summary["max_ratio"] is None or ratio_c > c_summary["max_ratio"]:
                    c_summary.update(max_ratio=ratio_c, worst_rho=t["rho"], bound_at_worst=eps)
                if t["kind"] == "site" and len(c_summary["examples"]) < 4:
                    c_summary["examples"].append(dict(i=t["A"][0], j=t["B"][0], s=t["s"], m_s=m_s,
                                                      normalised_cov=t["rho"], bound=eps))
        REG.ge("C", inst, "max-correlation(A,B) <= sech(2 m_s theta) for all tested supports (%d with m_s>=1)"
               % c_summary["nontrivial"], worst_slack, 0.0)
        # Chebyshev polynomial norm on the centred spectrum of R
        r = r_bound
        worst_p = -1.0
        spec = np.concatenate([glob.R_centered_ev, [0.0]])
        for mdeg in (1, 2, 3, 4):
            den = math.cosh(mdeg * math.acosh(2.0 / r - 1.0))
            x = np.clip(2.0 * spec / r - 1.0, -1.0, None)
            vals = np.where(x <= 1.0, np.cos(mdeg * np.arccos(np.clip(x, -1.0, 1.0))),
                            np.cosh(mdeg * np.arccosh(np.maximum(x, 1.0))))
            worst_p = max(worst_p, float(np.abs(vals).max() / den) - sech(2 * mdeg * theta))
        REG.ge("C-step", inst, "|p_m(R)| on centred functions <= sech(2 m theta), m=1..4", 0.0, worst_p)

    # ---------- controls (wrong variants that should fail) ---------------------------------------------------------
    ctrl = dict(lambda_max_exterior=lam_max_ext, lambda_free_window=lam_free)
    REG.add("control", inst, "WRONG: lambda = best exterior only; B_z^2 >= lambda_max B_z (fails iff exteriors differ)",
            not (lam_max_ext > lam + 1e-8), dict(lam_min=lam, lam_max=lam_max_ext))
    gam_best = float(ratio) * lam_max_ext - float(B)
    gam_free = float(ratio) * lam_free - float(B)
    ctrl["gamma_if_best_exterior_only"] = gam_best
    ctrl["gamma_if_free_window"] = gam_free
    REG.add("control", inst, "WRONG lambda (best exterior only): would gamma exceed the true gap(H)?", gam_best <= gap + TOL,
            dict(gamma_wrong=gam_best, gap=gap))
    REG.add("control", inst, "WRONG lambda (exterior dropped, free window): would gamma exceed the true gap(H)?",
            gam_free <= gap + TOL, dict(gamma_wrong=gam_free, gap=gap))
    kappa = None
    if controls and glob.dense and glob.dim <= 1024:
        Amat = (S - float(c0) * H2).toarray()
        nopen = -float(np.linalg.eigvalsh(Amat)[-1])
        ctrl["no_penalty_min_eig"] = nopen
        REG.add("control", inst, "WRONG: sum_z B_z^2 <= c_0 H^2 without the penalty term (expected to fail for J != 0)",
                nopen >= -1e-8, nopen)
        pen_res = None
        for i in range(n):
            bi = sum((weight.dshift_restricted(lift(model, i, j)) for j in model.nbrs[i]), zero)
            term = float(bi) * glob.h[i]
            pen_res = term if pen_res is None else pen_res + term
        mres = float(np.linalg.eigvalsh(pen_res.toarray() - Amat)[0])
        ctrl["box_restricted_d_min_eig"] = mres
        REG.add("control", inst, "WRONG: penalty with d_delta summed over the box only", mres >= -1e-8, mres)
        # smallest multiple kappa of the penalty for which the Knabe step still holds:
        #   sum_z B_z^2 <= c_0 H^2 + kappa * sum_i beta_i h_i   <=>  kappa >= kappa*
        Pmat = pen.toarray() + np.outer(glob.sq, glob.sq)
        kappa = float(sla.eigh(Amat, Pmat, eigvals_only=True)[-1])
        ctrl["kappa_star_fraction_of_penalty_needed"] = kappa
        REG.ge("A-step", inst, "penalty multiplier actually needed kappa* <= 1 (equivalent form of the Knabe step)", 1.0, kappa)

    status = "applicable" if applicable else "inapplicable (gamma<=0)"
    inst_fail = [it for it in REG.items if it["instance"] == inst and it["kind"] in CLAIM_KINDS and not it["ok"]]
    row = dict(instance=inst, model=model.name, family=model.family, weight=weight.label, b=weight.b,
               dim=glob.dim, n=n, g=g, K=K, path=mout["path"], window_size=max(len(p["W"]) for p in pw),
               n_exteriors=max(len(p["res"]) for p in pw), n_windows_examined=len(pw), n_windows=len(windows),
               n_window_exterior_pairs=sum(len(p["res"]) for p in pw),
               lam=lam, lam_by_exterior_first_window=lam_by_eta, lam_max_exterior=lam_max_ext, lam_free_window=lam_free,
               ratio=fstr(ratio), ratio_float=float(ratio), B=fstr(B), B_float=float(B),
               B_exact_periodic=fstr(max(beta_exact) / c0), gamma=gamma, gap=gap,
               gamma_over_gap=(gamma / gap if applicable else None), r_true=r_true, r_bound_gamma=r_bound,
               r_bound_true_gap=1.0 / (1.0 + gap / g ** 2), C=c_summary, m3_min_eig=m3_min, status=status,
               controls=ctrl, kappa_star=kappa, hypothesis_note=hypothesis_note,
               violations=[it["name"] for it in inst_fail],
               time_s=time.time() - t0)
    rows.append(row)
    print("    %-22s |W|=%-2d ext=%-3d lam=%.6f cS/c0=%-12s B=%-10s gamma=%+.6f gap=%.6f %s r=%.5f%s%s  [%s]%s"
          % (weight.label, max(len(p["W"]) for p in pw), max(len(p["res"]) for p in pw), lam, fstr(ratio), fstr(B),
             gamma, gap,
             ("g/gap=%.3f" % (gamma / gap)) if applicable else "g/gap= n/a ",
             r_true, (" <= %.5f" % r_bound) if applicable else " (no bound)",
             ("  C:%d nontrivial, max rho/bound=%.2e" % (c_summary["nontrivial"], c_summary["max_ratio"]))
             if (applicable and c_summary["nontrivial"]) else "",
             status, "  VIOLATION" if inst_fail else ""), flush=True)
    return row


# ---- (C) on large rings via transfer matrices ---------------------------------------------------------------
def ring_block_maxcorr(T, N, lenA, gap1, lenB):
    """Ring of N columns with symmetric positive transfer matrix T.  A = lenA consecutive columns, then gap1
    steps, then B = lenB consecutive columns.  Returns (max correlation between F(A), G(B), graph distance)."""
    q = T.shape[0]
    T = T / np.linalg.eigvalsh(T)[-1]
    gap2 = N - (lenA - 1) - gap1 - (lenB - 1)
    assert gap1 >= 1 and gap2 >= 1
    mp = np.linalg.matrix_power
    P = np.einsum("ab,bc,cd,da->abcd", mp(T, lenA - 1), mp(T, gap1), mp(T, lenB - 1), mp(T, gap2))
    P = (P / P.sum()).reshape(q * q, q * q)
    pa = P.sum(1)
    pb = P.sum(0)
    ka = pa > 1e-300
    kb = pb > 1e-300
    M = P[np.ix_(ka, kb)] / np.sqrt(np.outer(pa[ka], pb[kb]))
    sv = np.linalg.svd(M, compute_uv=False)
    return float(sv[1]), min(gap1, gap2)


def big_ring_tests(label, T, g, K, gamma, b, Ns):
    """(C) on rings of N columns (N even so that K = 2), exact correlations from the transfer matrix.
    gamma comes from the window certificate, which is the same for every N >= b+2."""
    inst = "%s | tent b=%d | large rings" % (label, b)
    theta = math.asinh(math.sqrt(gamma) / g)
    worst = float("inf")
    best = None
    ncase = 0
    max_m = 0
    for N in Ns:
        if N < b + 2 or N % 2:
            continue
        for s in range(2 * K + 1, N // 2 + 1):
            m_s = (s - 1) // (2 * K)
            eps = sech(2 * m_s * theta)
            tot = N - 2 * s + 2
            for lenA in sorted({1, max(1, tot // 2)}):
                lenB = tot - lenA
                if lenB < 1:
                    continue
                rho, dist = ring_block_maxcorr(T, N, lenA, s, lenB)
                assert dist == s
                ncase += 1
                max_m = max(max_m, m_s)
                worst = min(worst, eps - rho)
                if best is None or rho / eps > best["ratio"]:
                    best = dict(N=N, s=s, m_s=m_s, lenA=lenA, lenB=lenB, rho=rho, bound=eps, ratio=rho / eps)
    REG.ge("C", inst, "max-correlation of arcs at distance s <= sech(2 m_s theta) (%d cases, m_s up to %d)" % (ncase, max_m),
           worst, 0.0)
    return dict(instance=inst, gamma=gamma, cases=ncase, max_m_s=max_m, largest_ratio_case=best)


# ---- matrix-free test on rings too large for matrices -------------------------------------------------------
class TensorOps:
    """Single-site conditional expectations applied directly to the full tensor psi[sigma_0,...,sigma_{n-1}]
    (D^{1/2}-conjugated representation), for systems where no matrix is stored."""

    def __init__(self, model):
        lw = model.log_weight_tensor()
        mu = np.exp(lw - lw.max())
        mu /= mu.sum()
        self.model = model
        self.mu = mu
        self.sq = np.sqrt(mu)
        self.norm = [np.sqrt(mu.sum(axis=i, keepdims=True)) for i in range(model.n)]

    def P(self, i, psi):
        phi = self.sq / self.norm[i]
        return phi * (phi * psi).sum(axis=i, keepdims=True)

    def R(self, psi):
        for cls in self.model.colours:
            for i in cls:
                psi = self.P(i, psi)
        for cls in reversed(self.model.colours):
            for i in cls:
                psi = self.P(i, psi)
        return psi


def big_tensor_test(model, weights, rng, kmax=2):
    """Locality identity <F, R^k G> = <F, G> for k = 1..kmax and claim (C) by brute force on a 2^20-state ring."""
    t0 = time.time()
    inst = model.name + " (matrix-free)"
    ops = TensorOps(model)
    n, q, K, g = model.n, model.q, model.K, model.g
    shape = (q,) * n
    REG.add("setup", inst, "colouring is proper (K=%d)" % K, model.colouring_is_proper())
    worst = 0.0
    for i in rng.choice(n, size=3, replace=False):
        i = int(i)
        F = rng.standard_normal(shape)
        PF = ops.P(i, ops.sq * F) / ops.sq
        worst = max(worst, float(np.abs(PF - cond_exp_tensor(ops.mu, F, i)).max()),
                    float(np.abs(PF - cond_exp_local(model, F, i)).max()))
    REG.zero("setup", inst, "matrix-free Pi_i F == conditional expectation (marginalisation and local kernel)", worst,
             tol=1e-10)
    dA = model.dist[0]
    smax = int(dA.max())
    dev = {}
    for a in range(q):
        sl = [slice(None)] * n
        sl[0] = a
        psi = np.zeros(shape)
        psi[tuple(sl)] = ops.sq[tuple(sl)]              # sqrt(mu) * 1{sigma_0 = a}
        X = psi
        for k in range(1, kmax + 1):
            X = ops.R(X)
            Dm = (X - psi) * ops.sq
            for s in range(1, smax + 1):
                other = tuple(j for j in range(n) if dA[j] < s)
                dev[(k, s)] = max(dev.get((k, s), 0.0), float(np.abs(Dm.sum(axis=other)).max()))
    claimed = {ks: v for ks, v in dev.items() if 2 * K * ks[0] < ks[1]}
    REG.zero("C-step", inst, "locality identity <F,R^k G> = <F,G> whenever 2Kk < s (%d (k,s) cases, k up to %d)"
             % (len(claimed), max(k for k, _ in claimed)), max(claimed.values()), tol=1e-12)
    sharp = {}
    for k in range(1, kmax + 1):
        ok_s = [s for s in range(1, smax + 1) if all(dev[(k, s2)] <= 1e-12 for s2 in range(s, smax + 1))]
        sharp[k] = min(ok_s) if ok_s else None
    rhos = {}
    for s in range(2 * K + 1, smax + 1):
        Bs = [j for j in range(n) if dA[j] >= s]
        rhos[s] = max_correlation(ops.mu, [0], Bs, q)[0]
    out = dict(instance=inst, n=n, dim=q ** n, K=K, g=g, locality_cases=len(claimed), locality_sharp_smin_by_k=sharp,
               max_correlation_by_s=rhos, weights=[])
    for w in weights:
        c = criterion(model, w)
        rec = dict(weight=w.label, lam=c["lam"], gamma=c["gamma"], ratio=fstr(c["ratio"]), B=fstr(c["B"]))
        if c["gamma"] > 0:
            theta = math.asinh(math.sqrt(c["gamma"]) / g)
            slack = min(sech(2 * ((s - 1) // (2 * K)) * theta) - r for s, r in rhos.items())
            REG.ge("C", "%s | %s" % (inst, w.label),
                   "brute-force max-correlation(site 0, all sites at distance >= s) <= sech(2 m_s theta), s=%d..%d (m_s up to %d)"
                   % (2 * K + 1, smax, (smax - 1) // (2 * K)), slack, 0.0)
            rec["bounds_by_s"] = {s: sech(2 * ((s - 1) // (2 * K)) * theta) for s in rhos}
        out["weights"].append(rec)
    out["time_s"] = time.time() - t0
    print("  [matrix-free] %-50s 2^%d states: locality identity holds for %d (k,s) with 2Kk<s (sharp: k=1 from s=%s, k=2 from s=%s);"
          % (model.name, n, len(claimed), sharp.get(1), sharp.get(2)))
    for rec in out["weights"]:
        if "bounds_by_s" in rec:
            print("        %-10s gamma=%.5f  " % (rec["weight"], rec["gamma"]) +
                  "  ".join("s=%d: rho=%.2e<=%.4f" % (s, rhos[s], rec["bounds_by_s"][s]) for s in sorted(rhos)))
        else:
            print("        %-10s gamma=%.5f  (inapplicable)" % (rec["weight"], rec["gamma"]))
    return out


# ---- strong coupling: Ising ring with a window too large for dense algebra -----------------------------------
def big_window_ring_test(N, J, b, rng, rows):
    """Ising ring whose window has 2^b states with b = 16.  Needed for strong coupling: at J = 1.0 the criterion
    gives gamma > 0 only for b >= 16.  Still brute force: lambda by ARPACK on the 2^b-state conditional window
    problem for all 4 exteriors, gap(H) and lambda_max(Q*Q) by ARPACK on the 2^N-state ring, (C) from the exact
    joint law.  Only the end-to-end claims (A), (B), (C) are tested here; the intermediate steps of the proof
    are covered by the smaller instances."""
    t0 = time.time()
    model = ising_ring(N, J)
    weight = Weight(b, 1)
    inst = "%s | %s" % (model.name, weight.label)
    q, n, g, K = model.q, model.n, model.g, model.K
    assert N >= b + 2 and N % 2 == 0
    crit = criterion(model, weight)                     # one window (translation invariance), all 4 exteriors
    lam, gamma, ratio, B = crit["lam"], crit["gamma"], crit["ratio"], crit["B"]
    pw = crit["per_window"][0]
    REG.zero("setup", inst, "window operators annihilate constants", pw["ev0"], tol=1e-10)
    REG.add("setup", inst, "window kernels are one-dimensional (lambda > 0)", lam > 1e-9, lam)
    lam1 = float(ising_chain_one_particle_levels([float(weight((u,))) for u in range(1, b + 1)], J,
                                                 lowest_only=True)[0])
    REG.zero("stress", inst, "window gap lambda (ARPACK, 2^%d states) == exact one-particle value, every exterior" % b,
             max(abs(r["lam"] - lam1) for r in pw["res"]), tol=1e-9)

    lw = model.log_weight_tensor()
    mu_t = np.exp(lw - lw.max())
    mu_t /= mu_t.sum()
    sq = np.sqrt(mu_t).ravel()
    dim = sq.size
    P = site_projectors(sq, q, n)
    REG.add("setup", inst, "colouring is proper (K=%d)" % K, model.colouring_is_proper())
    F = rng.standard_normal(mu_t.shape)
    worst = 0.0
    for i in (0, n // 3, n - 1):
        PF = (P[i] @ (sq * F.ravel())) / sq
        worst = max(worst, float(np.abs(PF - cond_exp_tensor(mu_t, F, i).ravel()).max()),
                    float(np.abs(PF - cond_exp_local(model, F, i).ravel()).max()))
    REG.zero("setup", inst, "Pi_i F == conditional expectation (marginalisation and local kernel)", worst, tol=1e-10)
    S = P[0]
    for p in P[1:]:
        S = S + p
    S = S.tocsr()
    vals, conv1 = lanczos_extreme(lambda v: n * v - S @ v, dim, sq, n + 1.0, "SA", k=2, tol=1e-11)
    gap = float(vals[0])

    def Rmv(v):
        for cls in model.colours:
            for i in cls:
                v = P[i] @ v
        for cls in reversed(model.colours):
            for i in cls:
                v = P[i] @ v
        return v

    vals, conv2 = lanczos_extreme(Rmv, dim, sq, -1.0, "LA", k=2, tol=1e-11)
    r_true = float(vals[-1])
    REG.add("setup", inst, "ARPACK converged for gap(H) and lambda_max(Q*Q)", conv1 and conv2)
    REG.zero("setup", inst, "gap(H) == 1 - tanh 2|J| (Glauber's exact value)", gap - (1.0 - math.tanh(2 * abs(J))),
             tol=1e-8)
    REG.zero("stress", inst, "lambda_max(Q*Q | centred) == tanh^2 2J", r_true - math.tanh(2 * J) ** 2, tol=1e-8)

    dA = model.dist[0]
    smax = int(dA.max())
    rhos = {}
    for s in range(2 * K + 1, smax + 1):
        Bs = [j for j in range(n) if dA[j] >= s]
        rhos[s] = max_correlation(mu_t, [0], Bs, q)[0]
    applicable = gamma > 0
    r_bound = None
    c_summary = dict(nontrivial=0, max_ratio=None, rho_by_s=rhos)
    if applicable:
        REG.ge("A", inst, "gap(H) >= gamma  [<=> H^2 - gamma H >= 0 on centred functions]", gap, gamma)
        r_bound = 1.0 / (1.0 + gamma / g ** 2)
        REG.ge("B", inst, "lambda_max(Q*Q | centred) <= 1/(1+gamma/g^2)", r_bound, r_true)
        theta = math.asinh(math.sqrt(gamma) / g)
        bounds = {s: sech(2 * ((s - 1) // (2 * K)) * theta) for s in rhos}
        REG.ge("C", inst, "max-correlation(site 0, all sites at distance >= s) <= sech(2 m_s theta), s=%d..%d"
               % (2 * K + 1, smax), min(bounds[s] - rhos[s] for s in rhos), 0.0)
        c_summary.update(nontrivial=len(rhos), max_ratio=max(rhos[s] / bounds[s] for s in rhos), bound_by_s=bounds)
    REG.ge("stress", inst, "lambda_max(Q*Q | centred) <= 1/(1+gap/g^2) (detectability with the true gap)",
           1.0 / (1.0 + gap / g ** 2), r_true)
    status = "applicable" if applicable else "inapplicable (gamma<=0)"
    inst_fail = [it for it in REG.items if it["instance"] == inst and it["kind"] in CLAIM_KINDS and not it["ok"]]
    row = dict(instance=inst, model=model.name, family=model.family, weight=weight.label, b=b, dim=dim, n=n, g=g, K=K,
               path="ARPACK (window 2^%d states, ring 2^%d states); end-to-end claims only" % (b, n),
               window_size=len(pw["W"]), n_exteriors=len(pw["res"]), n_windows_examined=1, n_windows=len(crit["windows"]),
               lam=lam, lam_by_exterior_first_window={"".join(str(x) for x in r["eta"]): r["lam"] for r in pw["res"]},
               lam_one_particle=lam1, ratio=fstr(ratio), ratio_float=float(ratio), B=fstr(B), B_float=float(B),
               gamma=gamma, gap=gap, gamma_over_gap=(gamma / gap if applicable else None), r_true=r_true,
               r_bound_gamma=r_bound, r_bound_true_gap=1.0 / (1.0 + gap / g ** 2), C=c_summary, status=status,
               kappa_star=None, hypothesis_note=None, violations=[it["name"] for it in inst_fail],
               time_s=time.time() - t0)
    rows.append(row)
    print("  [big window] %-24s 2^%d states, window 2^%d x %d exteriors: lam=%.6f cS/c0=%s B=%s gamma=%+.6f gap=%.6f %s "
          "r=%.5f%s%s  [%s]%s  %.1fs"
          % (model.name, n, b, len(pw["res"]), lam, fstr(ratio), fstr(B), gamma, gap,
             ("g/gap=%.3f" % (gamma / gap)) if applicable else "g/gap= n/a ", r_true,
             (" <= %.5f" % r_bound) if applicable else " (no bound)",
             ("  C:%d nontrivial, max rho/bound=%.2e" % (c_summary["nontrivial"], c_summary["max_ratio"]))
             if applicable else "", status, "  VIOLATION" if inst_fail else "", time.time() - t0), flush=True)
    return row


# ======================================================================================
# main
# ======================================================================================
def main():
    global DENSE_LIMIT
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true", help="skip all models with more than 2187 states")
    ap.add_argument("--no-large", action="store_true", help="skip the models with >= 59049 states and the 2^20-state rings")
    ap.add_argument("--dense-4096", action="store_true",
                    help="full dense diagonalisation also for the 4096-state models (slow on a busy machine)")
    args = ap.parse_args()
    if args.dense_4096:
        DENSE_LIMIT = 4096
    rng = np.random.default_rng(20261205)
    summary = dict(script=os.path.basename(__file__), tolerance=TOL, python=sys.version.split()[0],
                   numpy=np.__version__, dense_limit=DENSE_LIMIT, options=vars(args))

    t0 = time.time()
    summary["part1"] = part1()
    summary["part1_time_s"] = time.time() - t0

    print()
    print("=" * 100)
    print("PART 2  exact operator tests of (A), (B), (C)")
    print("=" * 100)
    rows = []
    models_out = []

    def run(model, weights, controls=False, note=None):
        glob, mout = model_level(model, rng, full_checks=controls)
        models_out.append(mout)
        for w in weights:
            analyse_instance(model, glob, mout, w, rng, rows, controls=controls, hypothesis_note=note)
        return glob

    def tents(bs, d=1):
        return [Weight(b, d) for b in bs]

    # ---------------- Model 1: 1D Ising ring -------------------------------------------------------------------
    print("\n--- Model 1: 1D nearest-neighbour Ising ring (g=2, K=2), tent windows of b consecutive sites,")
    print("    exterior = the two boundary spins (all 4 exteriors) ---")
    for J in (0.0, 0.1, 0.2, 0.3, 0.6, 1.0, -0.3):
        run(ising_ring(10, J), tents((3, 4, 5, 6, 8)), controls=(J in (0.3, 1.0)))
    # other nonnegative weights on the same ring (claim (A) is stated for a general nonnegative weight)
    wr = np.random.default_rng(7)
    rand5 = {u: Fraction(int(wr.integers(1, 10)), 10) for u in itertools.product(range(1, 6), repeat=1)}
    extra = [Weight(3, 1, lambda u: 1, "flat b=3"), Weight(4, 1, lambda u: 1, "flat b=4"),
             Weight(5, 1, lambda u: rand5[u], "random b=5")]
    for J in (0.1, 0.3):
        m = ising_ring(10, J)
        m.name += " (other weights)"
        run(m, extra, controls=(J == 0.3))
    # N = b+1: outside the stated hypothesis L >= b+2
    m = ising_ring(10, 0.1)
    m.name += " (N=b+1)"
    run(m, tents((9,)), note="N = b+1 violates the packet's assumption L >= b+2 (one exterior site touches both ends)")
    if not args.fast:
        for J in (0.1, 0.3, 0.6, 1.0):
            run(ising_ring(12, J), tents((3, 5, 6, 10)))

    # ---------------- Model 2: 3-state Potts ring ------------------------------------------------------------------
    print("\n--- Model 2: 3-state Potts ring (q=3; N=7 is an odd cycle so K=3), 9 exteriors ---")
    for beta in (0.2, 0.5, 1.0):
        run(potts_ring(7, beta), tents((3, 4, 5)))

    # ---------------- Model 3: Ising ladder (two variables per lattice position) -----------------------------------
    if not args.fast:
        print("\n--- Model 3: Ising ladder 2x6 (g=3, K=2; two variables per position, same-position neighbour has d_0=0),")
        print("    16 exteriors ---")
        for (Jl, Jr) in ((0.1, 0.1), (0.2, 0.3)):
            run(ising_ladder(6, Jl, Jr), tents((3, 4)))

    # ---------------- Model 4: open chain with frozen boundary (clipped windows) ---------------------------------------
    print("\n--- Model 4: open Ising chain, 10 active spins, frozen/free ends; ALL clipped windows and their exteriors ---")
    for J in (0.1, 0.3):
        for (l, r) in ((1, 1), (1, -1), (0, 0)):
            run(ising_open_chain(10, J, l, r), tents((4, 5, 6)), controls=(J == 0.3 and (l, r) == (1, -1)))

    # ---------------- Model 5: disordered ring (no symmetry: every window position matters) ------------------------------
    print("\n--- Model 5: Ising ring with random couplings and fields (lambda = min over all 10 positions x 4 exteriors) ---")
    for seed in (1, 2):
        run(ising_ring_disordered(10, seed, 0.25, 0.3), tents((4, 5, 6)), controls=(seed == 1))

    # ---------------- Model 6: next-nearest-neighbour ring (shifts of size 2), 2D boxes (sup-norm tent, clipping) ---------
    print("\n--- Model 6: geometry variants where the criterion is expected to be inapplicable (gamma <= 0);")
    print("    the proof's operator inequalities are still tested ---")
    run(ising_ring_nnn(10, 0.2, 0.1), tents((5, 6)), controls=True)
    run(ising_box(3, 3, 0.2, 0.0, "plus"), tents((3,), d=2), controls=True)
    run(ising_box(3, 3, 0.2, 0.1, "random", seed=3), tents((3,), d=2), controls=True)
    run(ising_cylinder(5, 2, 0.2, "random", seed=4), tents((3,), d=2), controls=True)
    print("    (Z2 lattice gauge theory: 4-body plaquette terms, links as variables, positions = base points --")
    print("     the same neighbour-shift pattern {0, axial, two-component} as the packet's raw Wilson links)")
    run(z2_gauge_box(3, 1, 0.3, 0.0), tents((3,), d=2), controls=True)
    run(z2_gauge_box(3, 1, 0.3, 0.2), tents((3,), d=2), controls=True)
    if not args.fast:
        run(z2_gauge_box(2, 2, 0.3, 0.2), tents((3,), d=2))

    # ---------------- larger models (Lanczos for gap(H); exact reductions for everything else) ---------------------------
    tensor_out = []
    if not (args.fast or args.no_large):
        print("\n--- Larger models (59049-65536 states): gap(H) and the Knabe operator inequality by Lanczos,")
        print("    R=Q*Q and the detectability inequality by an exact reduction, window gaps dense ---")
        run(ising_ladder(8, 0.1, 0.1), tents((4, 5)))
        run(potts_ring(10, 0.3), tents((5, 6)))
        run(ising_torus(4, 4, 0.2), tents((3,), d=2),
            note="L = b+1 = 4 violates the packet's assumption L >= b+2; a 2D tent with b=3 can never give gamma>0")
        print("\n--- Rings with 2^20 states, matrix-free: locality identity for k=1,2 and (C) by brute force at m_s = 1, 2 ---")
        tensor_out.append(big_tensor_test(ising_ring(20, 0.3), tents((5, 6, 8)), rng))
        tensor_out.append(big_tensor_test(ising_ring_disordered(20, 5, 0.25, 0.3), tents((5, 6)), rng))
        print("\n--- Strong coupling by brute force: Ising ring N=18 (2^18 states), tent b=16 (window 2^16 states x 4")
        print("    exteriors), everything by ARPACK.  At J = 1.0 the criterion is applicable only for b >= 16.")
        print("    End-to-end claims (A), (B), (C) only ---")
        for J in (0.8, 1.0):
            big_window_ring_test(18, J, 16, rng, rows)

    # ---------------- (C) on large rings via transfer matrices ------------------------------------------------------------
    print("\n--- (C) on larger rings (transfer-matrix exact correlations; gamma from the same window certificate,")
    print("    which does not depend on N >= b+2) ---")
    big = []
    mval = ising_ring(12, 0.3)
    lw = mval.log_weight_tensor()
    muval = np.exp(lw - lw.max())
    muval /= muval.sum()
    Tis = np.exp(0.3 * ISING)
    rho_tm, _ = ring_block_maxcorr(Tis, 12, 2, 5, 2)
    rho_bf, _ = max_correlation(muval, [0, 1], [6, 7], 2)
    REG.zero("setup", "transfer-matrix routine", "arc max-correlation == brute force on the N=12 Ising ring", rho_tm - rho_bf,
             tol=1e-12)
    rho_tm, _ = ring_block_maxcorr(Tis, 12, 1, 5, 3)
    rho_bf, _ = max_correlation(muval, [0], [5, 6, 7], 2)
    REG.zero("setup", "transfer-matrix routine", "site-vs-arc max-correlation == brute force on the N=12 Ising ring",
             rho_tm - rho_bf, tol=1e-12)
    Ns = (12, 16, 24, 40, 64, 100)
    for J in (0.1, 0.3, -0.3, 0.6):
        for b in (4, 6, 8):
            c = criterion(ising_ring(b + 2, J), Weight(b, 1))
            if c["gamma"] > 0:
                big.append(big_ring_tests("Ising ring J=%g" % J, np.exp(J * ISING), 2, 2, c["gamma"], b, Ns))
    for beta in (0.2, 0.5):
        for b in (4, 6):
            c = criterion(potts_ring(b + 2, beta), Weight(b, 1))
            if c["gamma"] > 0:
                big.append(big_ring_tests("Potts(q=3) ring beta=%g" % beta, np.exp(beta * np.eye(3)), 2, 2, c["gamma"], b, Ns))
    for (Jl, Jr) in ((0.1, 0.1),):
        for b in (4,):
            c = criterion(ising_ladder(b + 2, Jl, Jr), Weight(b, 1))
            if c["gamma"] > 0:
                cols = [(a, c2) for a in (1.0, -1.0) for c2 in (1.0, -1.0)]
                T = np.array([[math.exp(0.5 * Jr * (x[0] * x[1] + y[0] * y[1]) + Jl * (x[0] * y[0] + x[1] * y[1]))
                               for y in cols] for x in cols])
                big.append(big_ring_tests("Ising ladder Jleg=%g Jrung=%g" % (Jl, Jr), T, 3, 2, c["gamma"], b, Ns))
    for rec in big:
        t = rec["largest_ratio_case"]
        print("    %-52s gamma=%.5f  %3d cases, m_s up to %2d; largest rho/bound: N=%d s=%d m_s=%d rho=%.3e <= %.6f"
              % (rec["instance"], rec["gamma"], rec["cases"], rec["max_m_s"], t["N"], t["s"], t["m_s"], t["rho"], t["bound"]))

    # ---------------- applicability range of the criterion on the Ising ring (info) -----------------------------------------
    thresholds = {}
    for b in (4, 5, 6, 8):
        lo, hi = 0.0, 1.0
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if criterion(ising_ring(b + 2, mid), Weight(b, 1))["gamma"] > 0:
                lo = mid
            else:
                hi = mid
        thresholds[b] = lo
    print("\n    Ising ring: the criterion gives gamma>0 only for |J| < J*(b):  " +
          ", ".join("b=%d: %.4f" % (b, v) for b, v in thresholds.items()))

    # ---------------- Ising ring, windows beyond brute force: semi-analytic scan of claims (A) and (C) ------------------------
    print("\n--- Ising ring, windows beyond brute force (SEMI-ANALYTIC, not an operator test): lambda_b from the exact")
    print("    one-particle formula (equal to the brute-force lambda in every Ising-ring instance above, b <= 16),")
    print("    gap(H) = 1 - tanh 2|J| (Glauber; equal to the computed gap in every Ising-ring model above) ---")
    consts1d = {}
    for b in range(3, 401):
        cS1, c01, d1 = shell_formulas(b, dim=1)
        if b <= 12:
            wb = Weight(b, 1)
            assert (cS1, c01, d1[1]) == (wb.cS, wb.c0, wb.dshift((1,)))
        consts1d[b] = (float(cS1 / c01), float(2 * d1[1] / c01))
    scan = []
    for J in (0.1, 0.3, 0.6, 0.8, 1.0, 1.5, 2.0):
        gapJ = 1.0 - math.tanh(2 * J)
        first = None
        best = (-float("inf"), None)
        for b in range(3, 401):
            u = np.arange(1, b + 1)
            lam1 = float(ising_chain_one_particle_levels(2.0 * np.minimum(u, b + 1 - u) / (b + 1), J,
                                                         lowest_only=True)[0])
            gam = consts1d[b][0] * lam1 - consts1d[b][1]
            if gam > 0 and first is None:
                first = b
            if gam > best[0]:
                best = (gam, b)
        REG.ge("A", "Ising ring J=%g | tent b=3..400 (semi-analytic)" % J,
               "Glauber gap 1 - tanh 2|J| >= gamma_b for every b in 3..400 (lambda_b from the one-particle formula)",
               gapJ, best[0])
        rec = dict(J=J, gap=gapJ, first_applicable_b=first, best_b=best[1], gamma_max=best[0], ratio=best[0] / gapJ)
        line = "    J=%-4g gap=%.6f  gamma>0 first at b=%-3s  max_b gamma=%.6f at b=%-3d gamma/gap=%.4f" % (
            J, gapJ, first, best[0], best[1], best[0] / gapJ)
        if J >= 0.8:
            cr = big_ring_tests("Ising ring J=%g (semi-analytic gamma)" % J, np.exp(J * ISING), 2, 2, best[0], best[1],
                                (40, 64, 100, 200, 400))
            big.append(cr)
            t = cr["largest_ratio_case"]
            rec["C_large_rings"] = cr
            line += "  | (C): %d cases, m_s up to %d, largest rho/bound: N=%d s=%d rho=%.4f <= %.5f" % (
                cr["cases"], cr["max_m_s"], t["N"], t["s"], t["rho"], t["bound"])
        scan.append(rec)
        print(line)

    # ---------------- table --------------------------------------------------------------------------------------------------
    print()
    print("=" * 100)
    print("TABLE (one line per instance; r_bound = 1/(1+gamma/g^2); C = largest max-correlation/bound among supports with m_s>=1)")
    print("=" * 100)
    hdr = "%-50s %-11s %9s %-8s %-8s %10s %9s %7s %8s %8s %9s  %s" % (
        "model", "weight", "lambda", "cS/c0", "B", "gamma", "gap(H)", "g/gap", "r_true", "r_bound", "C ratio", "status")
    print(hdr)
    print("-" * len(hdr))
    for r in rows:
        print("%-50s %-11s %9.6f %-8s %-8s %+10.6f %9.6f %7s %8.5f %8s %9s  %s%s" % (
            r["model"][:50], r["weight"], r["lam"], r["ratio"], r["B"], r["gamma"], r["gap"],
            ("%.4f" % r["gamma_over_gap"]) if r["gamma_over_gap"] is not None else "n/a",
            r["r_true"], ("%.5f" % r["r_bound_gamma"]) if r["r_bound_gamma"] is not None else "n/a",
            ("%.1e" % r["C"]["max_ratio"]) if r["C"]["max_ratio"] is not None else "n/a",
            r["status"], "  VIOLATION: " + "; ".join(r["violations"]) if r["violations"] else ""))

    # ---------------- verdict -------------------------------------------------------------------------------------------------
    claim_fail = REG.failures(CLAIM_KINDS)
    stress_fail = REG.failures(("stress",))
    controls = [it for it in REG.items if it["kind"] == "control"]
    fired = {}
    for it in controls:
        d = fired.setdefault(it["name"], [0, 0])
        d[1] += 1
        d[0] += (not it["ok"])
    counts = {k: REG.count((k,)) for k in CLAIM_KINDS + ("stress", "control", "info")}
    n_app = sum(1 for r in rows if r["status"] == "applicable")
    print()
    print("checks run: " + ", ".join("%s=%d" % kv for kv in counts.items()))
    print("instances: %d (criterion applicable, gamma>0, in %d; inapplicable in %d)" % (len(rows), n_app, len(rows) - n_app))
    if n_app:
        ratios = [r["gamma_over_gap"] for r in rows if r["gamma_over_gap"] is not None]
        print("gamma/gap over applicable instances: min %.4f, max %.4f" % (min(ratios), max(ratios)))
    kap = [r["kappa_star"] for r in rows if r.get("kappa_star") is not None]
    if kap:
        print("fraction kappa* of the penalty B actually needed in the Knabe step (instances with controls): min %.3f, max %.3f"
              % (min(kap), max(kap)))
    print("controls (deliberately wrong variants; 'fired' = the wrong statement was detected as false):")
    for name, (nf, nt) in fired.items():
        print("   fired %3d / %3d : %s" % (nf, nt, name))
    if stress_fail:
        print("STRESS-TEST FAILURES (sharpened statements beyond the packet's claims):")
        for it in stress_fail:
            print("   %s :: %s  %r" % (it["instance"], it["name"], it["value"]))
    else:
        print("stress tests (sharpened, not claimed in the packet): all %d passed" % counts["stress"])
    elapsed = time.time() - T_START
    print("total run time: %.1f s" % elapsed)

    summary.update(models=models_out, instances=rows, matrix_free_rings=tensor_out, large_ring_C_tests=big,
                   ising_ring_applicability_threshold_J=thresholds, ising_ring_large_window_scan_semi_analytic=scan,
                   check_counts=counts, control_summary={k: dict(fired=v[0], total=v[1]) for k, v in fired.items()},
                   claim_failures=claim_fail, stress_failures=stress_fail,
                   all_checks=[it for it in REG.items if it["kind"] != "info"],
                   verdict="ALL CHECKS PASSED" if not claim_fail else "VIOLATION FOUND",
                   run_time_s=elapsed)

    def default(o):
        if isinstance(o, Fraction):
            return fstr(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (set, tuple)):
            return list(o)
        return str(o)

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, float) and (math.isinf(o) or math.isnan(o)):
            return str(o)
        return o

    with open(OUT_JSON, "w") as fh:
        json.dump(clean(summary), fh, indent=1, default=default)
    print("JSON summary written to %s" % os.path.basename(OUT_JSON))
    print()
    if claim_fail:
        msg = "; ".join("[%s] %s :: %s" % (it["kind"], it["instance"], it["name"]) for it in claim_fail[:8])
        print("VIOLATION FOUND: %d failed check(s): %s" % (len(claim_fail), msg))
    else:
        print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
