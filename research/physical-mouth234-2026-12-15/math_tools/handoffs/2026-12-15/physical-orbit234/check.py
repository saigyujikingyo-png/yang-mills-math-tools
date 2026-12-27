"""ORB. Exhaustive finite checks using exact fractions. No production samples."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, prod
import os
from pathlib import Path
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here / "../../../../VerifiedCore")).resolve()
    release = (root / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libraries = sorted((root / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("Prebuilt Lean libraries required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    path = here / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    print(result.stdout, end="")
    result.check_returncode()
    proofs = re.findall(r"'Orbit234\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Orbit234\.(\w+)' does not depend on any axioms", result.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 37
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)


bits = range(2)
pairs = tuple(product(bits, repeat=2))
counts = Counter()


def pilot(p, a, b):
    """ORB10–12. Form the planted law independently by counting the exceptional slot."""
    z = p*a+(1-p)*b
    M = (p*a*a+(1-p)*b*b)/z**2
    j0 = 0
    while 2**j0 < 8*M:
        j0 += 1
    reach = Q(1)
    tries = plain = direct = inverse = Q(0)
    for j in range(8):
        n = 2**j

        def binom(m, i):
            return Q(0) if not 0 <= i <= m else comb(m, i)*p**i*(1-p)**(m-i)

        x = [(i*a+(n-i)*b)/(n*z) for i in range(n+1)]
        law = [binom(n, i) for i in range(n+1)]
        star = [(p*a*binom(n-1, i-1)+(1-p)*b*binom(n-1, i))/z for i in range(n+1)]
        assert sum(star) == sum(law) == 1
        assert star == [f*y for f, y in zip(law, x)]
        assert sum(f*(y-1)**2 for f, y in zip(law, x)) == (M-1)/n
        acc = up = down = Q(0)
        for i, k in product(range(n+1), repeat=2):
            hit = law[i]*star[k]*min(1, x[i]/x[k])
            assert hit == law[i]*law[k]*min(x[i], x[k])
            acc += hit
            up += hit*x[k]
            down += hit/x[k]
        counts["pilot pairs"] += (n+1)**2
        assert acc >= Q(7, 8)-(M-1)/n and up <= 1 and down <= 1
        if j >= j0:
            assert acc >= Q(3, 4) and reach <= Q(1, 4)**(j-j0)
        tries += reach
        plain += reach*n
        direct += reach*up
        inverse += reach*down
        assert max(direct, inverse) <= tries <= j0+Q(4, 3)
        assert plain < 3*2**j0 <= 48*M
        reach *= 1-acc
        counts["pilot prefixes"] += 1


def row_pool(n, delta):
    """ORB5–8. Two disjoint two-node pools. A removed node deletes both edges."""
    states = [(a, x, y) for a in bits for x, y in pairs]
    q = ((Q(1, 3), Q(3, 5)), (Q(2, 5), Q(1, 4)))
    # Each entry is a product of two edge factors bounded by H=2.
    weights = ((Q(1, 2), Q(4, 3), Q(5, 4), Q(2, 3)),
               (Q(15, 8), Q(3, 7), Q(1, 3), Q(5, 3)))
    H = 2

    def one(a, col, x):
        return q[a][col] if x else 1-q[a][col]

    def law(a, x, y):
        return one(a, 0, x)*one(a, 1, y)

    def w(a, x, y):
        return weights[a][2*x+y]

    eta = [sum(law(a, x, y)*w(a, x, y) for x, y in pairs) for a in bits]
    normal = sum(delta[a]*eta[a] for a in bits)
    pi = [delta[a]*law(a, x, y)*w(a, x, y)/normal for a, x, y in states]
    d = [sum(comb(2, s)*2**s*(n-1)**(2-s)*Q((H**2)**s, n**2)
             * (1 if not s else 1/eta[a]) for s in range(3)) for a in bits]
    weighted = sum(delta[a]*eta[a]*d[a] for a in bits)/normal
    assert sum(pi) == 1

    def zero():
        return [Q(0) for _ in states]

    kernel = [zero() for _ in states]
    failure = [zero() for _ in states]
    hit = zero()
    U = H**2*((n+1)**2-n**2)*sum(delta)
    eF = eFU = p = Q(0)
    terms = Counter()
    for fresh in product(bits, repeat=4*n):
        def slot(a, node, k):
            return fresh[(a*2+node)*n+k-1]
        p_new = prod(one(a, t, slot(a, t, k))
                     for a, t, k in product(bits, bits, range(1, n+1)))
        f = zero()
        new_paths = {}
        rivals = {}
        for a, i, j in product(bits, range(n+1), range(n+1)):
            if i == 0 or j == 0:
                rivals[a, i, j] = Q(H**2)
                continue
            s, t = slot(a, 0, i), slot(a, 1, j)
            new_paths[a, i, j] = rivals[a, i, j] = w(a, s, t)
            f[4*a+2*s+t] += delta[a]*w(a, s, t)
        F = sum(f)
        success = F/(F+U)
        p += p_new*success
        eF += p_new*F
        eFU += p_new*F*(F+U)
        for y in range(8):
            hit[y] += p_new*f[y]/(F+U)
        for (a, i, j), u in new_paths.items():
            for (b, k, l), v in rivals.items():
                special = ((k == 0 or k == i), (l == 0 or l == j))
                terms[a, b, special] += p_new*u*v
        counts["fresh pools"] += 1

        # The inactive column takes an independent dummy path at slot zero.
        for x, (a, s, t) in enumerate(states):
            for v, z in pairs:
                pr = p_new*law(1-a, v, z)
                old = [(s, t), (v, z)] if a == 0 else [(v, z), (s, t)]
                r = zero()
                for b, i, j in product(bits, range(n+1), range(n+1)):
                    if i and j:
                        continue
                    left = slot(b, 0, i) if i else old[b][0]
                    right = slot(b, 1, j) if j else old[b][1]
                    r[4*b+2*left+right] += delta[b]*w(b, left, right)
                R = sum(r)
                assert 0 < R <= U
                pn = F*(U-R)/(U*(F+R))
                po = R*(F+U)/(U*(F+R))
                assert pn + po == 1 and min(pn, po) >= 0
                for y in range(8):
                    transition = (f[y]+r[y])/(F+R)
                    rem = (1-success)*(pn*f[y]/F+po*r[y]/R)
                    assert transition == success*f[y]/F+rem
                    kernel[x][y] += pr*transition
                    failure[x][y] += pr*rem
                counts["old and dummy paths"] += 1

    for a, b, special in product(bits, bits, pairs):
        s = sum(special)
        routes = n**2*2**s*(n-1)**(2-s)
        limit = routes*eta[a]*(H**2)**s*(1 if s else eta[b])
        assert terms[a, b, special] <= limit
        if not s:
            assert terms[a, b, special] == limit
        counts["collision classes"] += 1
    assert 0 < p < 1 and sum(hit) == p and eF == n**2*normal
    assert 1/p <= eFU/eF**2 <= weighted
    assert all(sum(row) == 1 for row in kernel)
    assert all(sum(row) == 1-p for row in failure)
    for y in range(8):
        for x in range(8):
            assert kernel[x][y] == hit[y]+failure[x][y]
            assert pi[x]*kernel[x][y] == pi[y]*kernel[y][x]
        assert pi[y] == hit[y]+sum(pi[x]*failure[x][y] for x in range(8))
    v = zero()
    for i in range(1, 7):
        v = [hit[y]+sum(v[x]*failure[x][y] for x in range(8)) for y in range(8)]
        assert sum(v) == 1-(1-p)**i
        assert all(0 <= a <= b for a, b in zip(v, pi))
        counts["replay prefixes"] += 1
    assert any(hit[y] != p*pi[y] for y in range(8))



def charges(matrix, common, scales):
    """ORB15–17. Integrate against the original labels, then symmetrize independently."""
    ls, rs = range(len(matrix)), range(len(matrix[0]))
    mass = sum(sum(row) for row in matrix)
    g = {(l, r): Q(matrix[l][r], mass) for l, r in product(ls, rs)}
    z = {r: sum(g[l, r] for l in ls) for r in rs}
    A = {(l, r): 1+common*(1+l+2*r) for l, r in product(ls, rs)}
    mean = sum(g[t]*A[t] for t in g)
    assert sum(g.values()) == sum(p for p, _ in scales) == 1
    up = sum(p*u for p, u in scales)
    down = sum(p/u for p, u in scales)
    original = sym = Q(0)
    category = Counter()
    for L, R in product(product(ls, repeat=2), product(rs, repeat=2)):
        F = [[g[l, r] for r in R] for l in L]
        T = F[0][0]*F[1][1]+F[0][1]*F[1][0]
        for (p, u), (q, v) in product(scales, repeat=2):
            Qs = [z[R[0]]*u, z[R[1]]*v]
            S = [sum(row[j]/Qs[j] for j in bits) for row in F]
            w = [[F[i][j]/Qs[j]/S[i] for j in bits] for i in bits]
            hit = w[0][0]*w[1][1]+w[0][1]*w[1][0]
            assert hit == T/prod(S)/prod(Qs)
            assert w[0][0]*w[1][1]/hit == F[0][0]*F[1][1]/T
            pay = sum(w[i][j]*A[L[i], R[j]] for i, j in pairs)/hit
            expansion = Q(0)
            for j, t in pairs:
                term = (F[0][j]*F[1][t]*prod(Qs)/(Qs[j]*Qs[t]) *
                        (A[L[0], R[j]] + A[L[1], R[t]]))
                expansion += term
                category[j, t] += p*q*term/2
            assert pay == expansion/T
            original += p*q*F[0][0]*F[1][1]*pay
            sym += p*q*T/2*pay
            counts["row choices"] += 1
    assert original == sym == sum(category.values())
    assert category[0, 1] == category[1, 0] == mean
    assert category[0, 0] == category[1, 1] == mean*up*down
    assert original == 2*(1+up*down)*mean <= 2*(1+max(up, down)**2)*mean

    for l, r in product(ls, rs):
        lhs = sum(g[l, r]*g[j, r]*z[t]/z[r]*A[l, r] for j, t in product(ls, rs))
        assert lhs == g[l, r]*A[l, r]
        counts["repeated column cancellations"] += 1
    return mean, original


def shared_bottom():
    """Conditional mean costs can correlate through B. Check both a tiny and a common atom."""
    for scales in [((Q(1), Q(1)),),
                   ((Q(1, 3), Q(1, 7)), (Q(2, 3), Q(11, 5))),
                   ((Q(1, 2), Q(1, 10**9)), (Q(1, 2), Q(10**9)))]:
        for n in (10**5, 10**12):
            law = [1-Q(1, n), Q(1, n)]
            cases = [charges(((3, 5, 29), (13, 1, 2)), 1, scales),
                     charges(((1, 10**8, 9), (2, 4, 13)), n, scales)]
            first = sum(p*d for p, (d, _) in zip(law, cases))
            second = sum(p*d*d for p, (d, _) in zip(law, cases))
            actual = sum(p*c for p, (_, c) in zip(law, cases))
            K = max(sum(p*x for p, x in scales), sum(p/x for p, x in scales))
            assert first < 12 and second > n and second > 100*first**2
            assert actual <= 2*(1+K*K)*first
            counts["shared B mixtures"] += 1
    # With one left value, constant charge and equal divisors, the repeated-column
    # term for n right reports is n times the sum of the squared masses.
    for n in (8, 100, 10000):
        repeated = n*(Q(9, 10)**2+(n-1)*Q(1, 10*(n-1))**2)
        assert repeated > Q(4, 5)*n


def seams():
    """ORB3, ORB13–14. Exhaust both hidden exterior blocks and both seam bits."""
    fields = tuple(product(bits, repeat=4))
    perms = ((0, 1), (1, 0))

    def model(l, r, state):
        u, v, a, b = state
        base = ((1+l+3*u)*(3+2*r+v)*(1+l+a+5*(l == r == a)) *
                (1+r+2*b+9*(l != r and b == r)))
        ratio = (Q(40+l*u+u, 40)*Q(40+(1-r)*v+v, 40) *
                 Q(40+(l != r)+a, 40)*Q(40+b*(r == l)+l, 40))
        assert 1 <= ratio <= Q(4, 3)
        return Q(base), ratio

    info = {(l, r, s): model(l, r, s) for l, r in pairs for s in fields}
    F = {(l, r): sum(info[l, r, s][0] for s in fields) for l, r in pairs}
    G = {(l, r): sum(prod(info[l, r, s]) for s in fields) for l, r in pairs}
    for L, R in product(pairs, repeat=2):
        for divisors in ((Q(1), Q(1)), (Q(2), Q(7, 13)), (Q(1, 10**8), Q(10**7))):
            S = [sum(F[l, r]/x for r, x in zip(R, divisors)) for l in L]
            placed = Counter()
            raw = Counter()
            for a, perm in enumerate(perms):
                j, t = R[perm[0]], R[perm[1]]
                p = F[L[0], j]*F[L[1], t]/prod(divisors)/prod(S)
                raw[a] = p
                for u, v in product(fields, repeat=2):
                    wa, ca = info[L[0], j, u]
                    wb, cb = info[L[1], t, v]
                    accept = ca*cb/2
                    assert Q(1, 2) <= accept <= Q(8, 9)
                    placed[a, u[2:], v[2:]] += p*(wa/F[L[0], j])*(wb/F[L[1], t])*accept
                    counts["latent products"] += 1
            prob = sum(placed.values())
            assert sum(raw.values())/2 <= prob <= Q(8, 9)*sum(raw.values())
            placed = {key: h/prob for key, h in placed.items()}
            exact = [G[L[0], R[j]]*G[L[1], R[t]] for j, t in perms]
            assert sum(h for (a, _, _), h in placed.items() if not a) == exact[0]/sum(exact)

            for U, V in product(pairs, repeat=2):
                # Evaluate a signed observable using the ORIGINAL exterior values.
                frozen = {}
                observable = {}
                for a, x, y in placed:
                    j, t = perms[a]
                    h1 = prod(info[L[0], R[j], (U[0], V[j])+x])
                    h2 = prod(info[L[1], R[t], (U[1], V[t])+y])
                    frozen[a, x, y] = h1*h2
                    observable[a, x, y] = (3*x[1]+y[0]-4*y[1]*x[0]+V[j]*7-U[0]*x[0]+L[0]*R[t])
                norm = sum(frozen.values())
                assert all(h*norm == frozen[key] for key, h in placed.items())
                mass = [sum(h for (i, _, _), h in frozen.items() if i == a) for a in bits]
                g = [sum(frozen[k]*observable[k] for k in frozen if k[0] == a)/mass[a] for a in bits]
                r = mass[1]/mass[0]
                signed = sum((-1)**k[0]*h*observable[k] for k, h in placed.items())
                assert r == exact[1]/exact[0] and signed == (g[0]-r*g[1])/(1+r)
                counts["frozen exterior comparisons"] += 1


def main():
    for p, a, b in [(Q(1, 2), Q(1), Q(1)), (Q(1, 3), Q(5), Q(3, 10)),
                    (Q(1, 9), Q(100), Q(1, 11)), (Q(9, 10), Q(1, 100), Q(77))]:
        pilot(p, a, b)
    row_pool(1, (Q(3, 4), Q(4, 5)))
    row_pool(2, (Q(5, 8), Q(187, 5)))
    shared_bottom()
    seams()
    for key in sorted(counts):
        print(f"{key:35s} {counts[key]:8d}")
    print("ORB exact rational checks passed")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Use check.py [--lean]")
    main()
    if "--lean" in sys.argv:
        lean()
