"""MO. Deterministic checks with nonstationary inputs and unannounced initial labels."""
import math
from fractions import Fraction as Fr
from itertools import combinations, product
from pathlib import Path
import re
import numpy as np

COUNTS = {}


def audit(tag, b):
    a = np.asarray(b)
    if not a.all():
        raise AssertionError((tag, a))
    COUNTS[tag] = COUNTS.get(tag, 0) + a.size


def eq(tag, a, b):
    audit(tag, np.isclose(a, b, rtol=4e-11, atol=4e-12))


def kl(a, b):
    pos = a > 0
    assert (b[pos] > 0).all()
    return np.sum(a[pos] * np.log(a[pos] / b[pos]))


def normalized(a):
    return a / a.sum()


def conditional(w, mask):
    """Truth table of the individual heat-bath kernel."""
    ind = np.arange(len(w))
    fixed = ((ind[:, None] ^ ind[None, :]) & ~mask) == 0
    a = fixed * w
    return a / a.sum(axis=1, keepdims=True)


def comparison_paths():
    """Two competing Gibbs laws. Compare true products in both directions."""
    rng = np.random.default_rng(160)
    n = 5
    allbits = (1 << n) - 1
    Omega = np.arange(1 << n)
    X = ((Omega[:, None] >> np.arange(n)) & 1) * 2 - 1
    largest_gap = largest_skew = 0.
    for it in range(18):
        coupling = rng.uniform(-.85, 1.25, n)
        A = X * np.roll(X, 1, axis=1)
        q = normalized(np.exp(A @ coupling + .13 * X.sum(axis=1)))
        mu = normalized(np.exp(A @ (coupling + rng.normal(0, .4, n))
                               + .22 * X.sum(axis=1) + .2 * X.prod(axis=1)))
        p = normalized(np.exp(A @ (coupling + rng.normal(0, .65, n))
                              + .61 * X[:, 0] - .08 * X[:, 2]))
        P = [conditional(q, j) for j in range(1 << n)]
        S = [conditional(mu, j) for j in range(1 << n)]
        f = mu / q

        def d(a, k):
            return kl(a * q, (P[k] @ a) * q)

        local = np.array([d(f, j) for j in range(1 << n)])
        outside = lambda j: allbits ^ (j | ((j << 1) & allbits) | (j >> 1)
                                         | (j & 1) << (n-1) | (j >> (n-1)))
        for J, B in product(range(1 << n), repeat=2):
            v = P[B] @ f
            eq("chain", d(v, B | J), local[B | J] - local[B])
            audit("MO5", d(v, J) <= local[B | J] - local[B] + 1.e-11)
            if J & ~outside(B) == 0:
                eq("far", P[J] @ P[B], P[B] @ P[J])
                audit("far-energy", d(v, J) <= local[J] + 2.e-12)
                audit("tensor", local[J | B] <= local[J] + local[B] + 2.e-12)

        choices = rng.integers(0, 1 << n, (40, 7))
        for w in choices:
            a = normalized(rng.random(len(w)))
            fprime = sum(t*np.sqrt(P[i] @ f) for i, t in zip(w, a))**2
            audit("MO3", fprime @ q <= 1 + 1.e-13)
            audit("WT13", kl(p, q*fprime) <=
                  kl(p, mu) + sum(t*d(p/q, i) for i, t in zip(w, a)) + 1.e-12)
            j = rng.integers(1, 1 << n)
            b = sum(t*math.sqrt(max(0., d(P[i] @ f, j))) for i,t in zip(w,a))
            audit("WT5", d(fprime, j) <= 50*b*b + 1.e-12)

        steps = rng.integers(1, allbits, 11)
        D = np.zeros(len(steps))
        for k, i in enumerate(steps):
            eq("projection", P[i] @ P[i], P[i])
            eq("mu", mu @ S[i], mu)
            D[k] = kl(mu[:, None]*S[i], mu[:, None]*P[i])
            eq("MO11", D[k], local[i])

        G = (X[:, 0] == 1) & (X[:, 3] == -1)
        nu = normalized(p*G)
        b = .997 * (mu[G] / nu[G]).min()
        ent = -b*math.log(b) - (1-b)*math.log1p(-b)
        logcost = 0.
        success = G.astype(float)
        for word in [steps[:3], steps[3:8], steps[8:]]:
            F = np.linalg.multi_dot([P[i] for i in word])
            Frv = np.linalg.multi_dot([P[i] for i in word[::-1]])
            largest_skew = max(largest_skew, abs(F-Frv).max())
            largest_gap = max(largest_gap, abs(p @ F - p).sum()/2)
            eq("reverse", q[:,None]*Frv, q[None,:]*F.T)
            K = F @ Frv
            audit("PSD", np.linalg.eigvalsh(q[:,None]*K) >= -2.e-12)
            Kh = K @ success
            rhs = (2*sum(local[i] for i in word)+2*ent)/b - kl(nu,mu)
            lhs = nu[G] @ np.log(success[G]/Kh[G])
            audit("MO14", lhs <= rhs + 2.e-11)
            success = G * Kh
            logcost += rhs
            audit("MO12", -nu[G] @ np.log(success[G]) <= logcost + 2.e-11)
            labels = np.array([X[:,0] < 0, X[:,0] > 0], dtype=float)
            recovered = np.array([X[:,3] > 0, X[:,3] < 0], dtype=float)
            joint = (labels*p) @ F
            agree = sum(np.dot(row, Frv @ target) for row,target in zip(joint,recovered))
            eq("decode",agree, ((labels*p) @ K * recovered).sum())
            audit("MO13", joint.max(axis=0).sum() >= agree - 2.e-11)
        for first in range(len(steps)):
            Pa = Sa = np.eye(len(p))
            for last in range(first,len(steps)):
                Pa = Pa @ P[steps[last]]
                Sa = Sa @ S[steps[last]]
                eq("stationarity",mu @ Sa, mu)
                c = kl(mu[:,None]*Sa, mu[:,None]*Pa)
                audit("path-DPI", c <= D[first:last+1].sum()+2.e-11)
                orig = mu[G] @ (Pa @ G)[G]
                tilt = mu[G] @ (Sa @ G)[G]
                eta = nu[G] @ (Pa @ G)[G]
                audit("MO15", -tilt*math.log(orig) <= c+math.log(2)+1.e-11)
                audit("change-input", eta >= b*orig-1.e-11)
    audit("off-equilibrium", largest_gap > .25 and largest_skew > .1)
    print("P,Q max TV shift %.6f, max forward-reverse difference %.6f" %
          (largest_gap, largest_skew))

def packing_and_subwords():
    """Exhaust finite incidences, including dyadic wrap and rare event caps."""
    for size in range(8, 190):
        for rad in range(1, size//8 + 1):
            side = 2**((size//(2*rad)).bit_length()-1)
            edges = np.arange(side+1)*size//side
            audit("tiling", (np.diff(edges) >= 2*rad) & (np.diff(edges) <= 4*rad))
            room = np.repeat(np.arange(side), np.diff(edges))
            for length in [1,rad,rad+1,2*rad,5*rad]:
                step = 2+math.ceil(length/(2*rad))
                r = 1 << (step-1).bit_length()
                shifts = (room[(np.arange(size)+length-1)%size]-room)%side
                audit("cell-shift", shifts <= r)
                audit("degree", r <= 8*(length+rad)/rad)
                if 4*r+1 <= side:
                    loads = np.array([np.sum(np.diff(edges)[(np.arange(4*r+1)+i)%side])
                                      for i in range(side)])
                    audit("loads", loads <= (4*r+1)*4*rad)

    for k in range(3,17):
        words = np.arange(1 << k)
        H = np.array([int(i).bit_count() for i in words])
        counter = np.zeros(len(words),dtype=int)
        for i,j in combinations(range(k),2):
            counter += (words >> i) & (words >> j) & 1
        audit("two-hits", 2*counter == H*(H-1))
        p = 1 + words % 71
        h = Fr(int(H @ p), int(p.sum()))
        audit("Jensen", Fr(int(counter @ p), int(p.sum())) >= h*(h-1)/2)
    for k in range(12,301):
        for b in (Fr(1,2),Fr(1,3), Fr(1,4), Fr(1,7)):
            if k*b*b < 4:
                continue
            short = sum(k-i for i in range(1,k) if i*16<k*b*b)
            lo = ((k*b)**2-k)/2 - short - Fr(k*(k-1),2)*b*b/8
            audit("many-pairs", lo >= b*b*k*k/8)


def toy_clock():
    """Exact CF7 for polynomials, arbitrary superposition and no Poisson approximation."""
    for n in (2,4,7,8,13,19,20,25):
        p = Fr(1,n)
        moments = [Fr(1)]
        for k in range(1,22):
            rhs = sum(math.comb(k,i)*moments[i]/(k+1-i) for i in range(k))
            moments.append(rhs*p/(1-p))
            lhs = k*(moments[k-1]-(1-p if k == 1 else 0))
            audit("Y", lhs == p*sum(math.comb(k,i)*moments[i] for i in range(k)))
    for d in range(1,11):
        states = np.arange(1 << d)
        x = states[:,None] >> np.arange(d) & 1
        weights = 1 << (d - np.cumsum(x,axis=1))
        audit("speed", (weights*x).sum(axis=1) <= (1 << d))


def local_links():
    for part in ["modes","angle","clock","response"]:
        md = Path(__file__).resolve().parent.parent/("physical-"+part+"160")/"README.md"
        txt = md.read_text(encoding="utf-8")
        for link in re.findall(r'\]\(([^)#]+)(?:#[^)]*)?\)',txt):
            if '://' not in link:
                audit("crossref", (md.parent/link).is_file())


if __name__ == "__main__":
    comparison_paths()
    packing_and_subwords()
    toy_clock()
    local_links()
    print("MO checked", sum(COUNTS.values()), "comparisons", sorted(COUNTS.items()))
