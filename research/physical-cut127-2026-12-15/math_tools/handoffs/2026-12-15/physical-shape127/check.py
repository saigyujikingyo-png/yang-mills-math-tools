#!/usr/bin/env python3
"""Finite audit of SH1–31. No Wilson lattice or continuum data are simulated."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, fsum, gcd, isclose, log, sqrt
from random import Random

N = 32769
R = F(1, 8)
B0 = F(513, 512)
TEST_T = (48, 64, 96, 120)
counts = Counter()


def check(test, key):
    if not test:
        raise AssertionError(key)
    counts[key] += 1


def close(a, b, key):
    check(isclose(a, b, abs_tol=3e-11, rel_tol=3e-11), key)


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def check_change_of_basis():
    for q in range(2, 113):
        for j in range(1, q):
            g = gcd(j, q)
            b, p = j // g, q // g
            a = pow(b, -1, p)
            c = (1 - a * b) // p
            check(c * p + a * b == 1 and gcd(a, p) == 1, "unimodular")
            # Use q,x=4 as the old periods and j,4 as the shifted column.
            check((c * q + a * j, 4 * a) == (q // p, a * 4)
                  and (-b * q + p * j, 4 * p) == (0, 4 * p), "new periods")
        avg = F(sum(min(i, q-i)**2 for i in range(q)), q)
        check(avg == F(q*q + (2 if q % 2 == 0 else -1), 12),
              "residue moment")


def check_cycle_contraction():
    # Direct tensor trace without using the orbit formula.
    for m in range(2, 8):
        for n in (2, 3):
            for y in (1, 2):
                den = n * 8**y
                diag = 8**y + n - 1
                off = 8**y - 1
                for j in range(m):
                    p = m // gcd(j, m)
                    total = 0
                    for z in product(range(n), repeat=m):
                        h = sum(z[i] == z[(i-j) % m] for i in range(m))
                        total += diag**h * off**(m-h)
                    check(F(total, den**m) == (1+(n-1)*R**(p*y))**(m//p),
                          "direct twisted contraction")


def w(y):
    return (N-1) * R**y


def hot(t, x, B=B0, order=1):
    """Active trace along x. Requires tx divisible by four and order dividing t."""
    assert t*x % 4 == 0 and t % order == 0
    return B**(t*x//4) * (1+w(t))**x * (1+w(order*x))**(t//order)


def mobius(n):
    ans, p = 1, 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            ans = -ans
            if n % p == 0:
                return 0
        p += 1
    return -ans if n > 1 else ans


def ramanujan(p, l):
    return sum(d * mobius(p//d) for d in divisors(gcd(p, l)))


def check_residue_table(T, plateau):
    # Exact inverse finite Fourier transform, grouped by reduced denominator.
    active = {(p, y): hot(T, y, order=p)
              for p in divisors(T) for y in (4, 5, 6)}
    for p in divisors(T):
        for y in (4, 5, 6):
            check(active[p, y] == hot(p*y, T//p, order=p),
                  "swapped seam equality")
    raw = {p: plateau + active[p, 4] for p in divisors(T)}
    tilt = {p: active[p, 4]-2*active[p, 5]+active[p, 6]
            for p in divisors(T)}
    for q in divisors(T)[1:]:
        ds = divisors(q)
        for table, atom in ((raw, F(1, 2)), (tilt, F(0))):
            # The same class of l mod q has the same coefficient.
            by_gcd = {g: sum(ramanujan(p, g)*table[p] for p in ds)
                      / (q*table[1]) for g in ds}
            mass = [by_gcd[gcd(i, q)] for i in range(q)]
            target = [(atom if i == 0 else 0)+(1-atom)/q for i in range(q)]
            check(min(mass) >= 0 and sum(mass) == 1, "momentum probabilities")
            error = sum(abs(v-u) for v, u in zip(mass, target))/2
            check(error < F(1, 5**T), "SH10 exact TV")


def check_peaks():
    beta = log(float(B0))/4
    check(65*log(65)/64 < 3*log(8), "M2 slope margin")
    check(min(3*log(65/64), 49*beta+7*log(513/512)) > (1024/17)*beta,
          "M2 pressure margin")
    for T in TEST_T:
        plateau = int(hot(T, 4))
        H = plateau + 1
        Z1 = plateau + hot(1, 4)
        Z2 = plateau + hot(2, 4)
        ZT = plateau + hot(T, 4)
        for sign in (-1, 1):
            B = B0 + sign*F(10**19, H)
            z1, z2, zT = (plateau + hot(t, 4, B) for t in (1, 2, T))
            check(sign * (z1**(T-2)*zT - 2*z2**(T-1)) > 0,
                  "exact peak bracket")
            check(z2 / zT < 2 < z2/zT*(9*B)**(T-2)*((1-R**(T//2))/N)**8,
                  "D separates blocks")
        check(0 <= ZT-2*plateau < 1 and Z1*Z1/Z2 > H/2, "thermal scale")
        check_residue_table(T, plateau)
        # Independent derivation of the C test on the active block.
        # The two entries agree in h of T coordinates. The normalization
        # of each row is the diagonal element of the four-step kernel.
        diag = lambda v: (1+w(v))/N
        off = lambda v: (1-R**v)/N
        p = diag(2)**2/diag(4)
        check(1-p == (N-1)*off(2)**2/diag(4), "opposite-wall law")
        threshold = (plateau+hot(T, 5))/ZT
        prefactor = B0**(T//4)*(1+w(T))
        moment, leak = F(0), F(0)
        for h in range(T+1):
            prob = comb(T, h)*p**h*(1-p)**(T-h)
            ratio = prefactor*(diag(3)/diag(2))**h*(off(3)/off(2))**(T-h)
            moment += prob*ratio**2
            if ratio >= threshold:
                leak += prob
        check(moment == hot(T, 6)/hot(T, 4), "SH30 second moment")
        check(F(1, 3) < threshold < F(2, 3)
              and leak <= moment/threshold**2 < F(1, 6**T), "C leak")
        check(abs(2*plateau/ZT-1)+leak < F(1, 5**T), "SH31 mismatch")
        print(f"T={T:3d}  P(C=1 | active)={float(leak):.4e}"
              f"  E[ratio² | active]={float(moment):.4e}"
              f"  integer peak bracket ±{float(F(10**19, H)):.3g}")


def shift(seq, n=1):
    n %= len(seq)
    return seq[-n:]+seq[:-n]


def check_secret_readout():
    # Exact enumeration including all inactive classes and all erased positions.
    for m in (2, 3):
        n, H = 2, 3
        alphabet = list(product(range(H), product(range(n), repeat=m)))

        def decode(row):
            a = sum(r[0] for r in row) % H
            if a:
                return (a, ())
            z = [shift(r[1], i) for i, r in enumerate(row)]
            return (0, tuple(sum(col) % n for col in zip(*z)))

        projected = [Counter() for _ in range(m)]
        total = Counter()
        for row in product(alphabet, repeat=m):
            label = a, z = decode(row)
            total[label] += 1
            check(decode(shift(row)) == (a, shift(z) if z else ()),
                  "equivariant decode")
            for k, tab in enumerate(projected):
                tab[label, row[:k]+row[k+1:]] += 1
        check(len(total) == H-1+n**m, "all states visible")
        for tab in projected:
            denom = len(alphabet)**(m-1)
            check(len(tab) == len(total)*denom, "all projections")
            check(all(c*denom == total[label] for (label, _), c in tab.items()),
                  "uniform erasure")


def multiply(A, B):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)]
            for row in A]


def check_rotation():
    # Plateau size 4 and active size 3² give rational unit vectors.
    sizes = (4, 9)
    n = sum(sizes)
    active = list(product(range(3), repeat=2))
    u = [F(1, 2)]*4 + [F(0)]*9
    f = [F(0)]*4 + [F(1, 3)]*9
    c, s = F(4, 5), F(3, 5)
    O = [[int(i == j) + (c-1)*(u[i]*u[j]+f[i]*f[j])
          + s*(u[i]*f[j]-f[i]*u[j]) for j in range(n)] for i in range(n)]
    Ot = list(zip(*O))
    check(multiply(O, Ot) == [[int(i == j) for i in range(n)]
                              for j in range(n)], "orthogonal rotation")
    perm = list(range(4))+[4+active.index(shift(v)) for v in active]
    matrices = []
    for v in (1, 2):
        mat = [[F(int(i == j)) for i in range(n)] for j in range(n)]
        for i, a in enumerate(active):
            for j, b in enumerate(active):
                k = sum(x == y for x, y in zip(a, b))
                mat[i+4][j+4] = 3**v*((1+2*R**v)/3)**k*((1-R**v)/3)**(2-k)
        rotated = multiply(multiply(O, mat), Ot)
        check(min(map(min, rotated)) > 0, "strictly positive rotation")
        for pos in (list(range(n)), perm):
            check(sum(mat[i][j] for i, j in enumerate(pos))
                  == sum(rotated[i][j] for i, j in enumerate(pos)),
                  "preserved ordinary and twisted traces")
        matrices.append(rotated)
    check(multiply(matrices[0], matrices[0]) == matrices[1], "semigroup")

def marginal(table, coords):
    d = Counter()
    for row, prob in table.items():
        d[tuple(row[i] for i in coords)] += prob
    return d


def normalized(weights):
    mass = fsum(weights.values())
    return {row: prob/mass for row, prob in weights.items()}


def entropy(table, coords):
    return -fsum(x*log(x) for x in marginal(table, coords).values() if x > 0)


def mi(table, A, B, given=()):
    return (entropy(table, given+A)+entropy(table, given+B)
            -entropy(table, given+A+B)-entropy(table, given))


def kl(P, Q):
    return fsum(p*log(p/Q[k]) for k, p in P.items() if p)


def check_information():
    rng = Random(127)
    for _ in range(45):
        # U, Y1, Y2, Y3, W, and the erased part G. The censor depends on all.
        u, ys, remote, gap = (0,), (1, 2, 3), (4,), (5,)
        rows = list(product(range(3), *[range(2)]*5))
        mu = normalized({r: rng.random()**2+1e-7 for r in rows})
        Q = {r: mu[r]*rng.random()**3 for r in rows}
        a, tau = fsum(Q.values()), normalized(Q)
        joint = marginal(mu, ys+remote)
        y, b = marginal(mu, ys), marginal(mu, remote)
        coarse = {r: log(joint[r[1:4]+r[4:5]]/y[r[1:4]]/b[r[4:5]]) for r in rows}
        full = marginal(mu, ys+gap+remote)
        yg = marginal(mu, ys+gap)
        fine = {r: log(full[r[1:4]+r[5:]+r[4:5]]/yg[r[1:4]+r[5:]]/b[r[4:5]])
                for r in rows}
        close(fsum(mu[r]*(fine[r]-coarse[r]) for r in rows),
              mi(mu, gap, remote, ys), "SH2 chain rule")
        close(fsum(Q[r]*coarse[r] for r in rows)/a,
              mi(tau, ys, remote)+kl(marginal(tau, ys), y)
              +kl(marginal(tau, remote), b)
              -kl(marginal(tau, ys+remote), joint), "censored KL identity")

        def tc(given):
            return sum(entropy(tau, given+(i,)) for i in ys)-entropy(
                tau, given+ys)-(len(ys)-1)*entropy(tau, given)

        close(sum(mi(tau, (i,), remote, u) for i in ys),
              mi(tau, ys, remote, u)+tc(u)-tc(u+remote), "SH21 total correlation")
        check(a*mi(tau, ys, remote, u) <= mi(mu, ys, remote, u)+log(2),
              "screening bit")
        # Full-wall squared amplitude and the product envelope (SH22, SH24).
        X = [[rng.random() for _ in range(6)] for _ in range(6)]
        M = multiply(X, list(zip(*X)))
        z = sum(v*v for row in M for v in row)
        diag = [M[i][i] for i in range(6)]
        check(all(M[i][j]**2 <= diag[i]*diag[j]+1e-11
                  for i in range(6) for j in range(6)), "diagonal envelope")
        av = normalized({i: rng.random() for i in range(6)})
        bv = normalized({i: rng.random() for i in range(6)})
        aff = sum(M[i][j]*sqrt(av[i]*bv[j]/z) for i in av for j in bv)
        # Schur's bound on the operator norm gives a certified upper endpoint.
        check(aff <= max(map(sum, M))/sqrt(z)+1e-12, "product affinity")
        # Smaller finite table for the repeated sampling bound in SH20.
        for k in (4, 8, 16):
            p = rng.random()
            hi, lo = rng.random(), rng.random()
            mean = p*hi+(1-p)*lo
            upper = sum(comb(k, j)*p**j*(1-p)**(k-j)
                        * max(0, (j*hi+(k-j)*lo)/k-2*mean)
                        for j in range(k+1))
            check(upper <= 1/k+1e-12, "second sampling")


def check_layout():
    for q in range(128, 2000, 2):
        starts = [j*q//16 for j in range(8)]
        cuts = starts+[j+q//2 for j in starts]+[q]
        check(all(0 < y-x < q/8 for x, y in zip(cuts, cuts[1:])),
              "antipodal cuts")
        for k in (1, 2, 3, max(1, q//64)):
            n = (q+32*k-1)//(32*k)
            check(n*32*k >= q and 12*k*n < q, "compressed layout")


def check_disk_bound():
    # Disk interpolation at rational nodes, F chosen independently as
    # a polynomial. The l1 coefficient norm bounds F on the disk.
    from math import prod
    for m in range(2, 13):
        z = [F(m+j, 4*m) for j in range(m)]
        coeff = [F((-1)**j, j+1) for j in range(2*m)]

        def fun(v):
            return sum(w*v**j for j, w in enumerate(coeff))

        def kernel(v, j):
            return (v-z[j])/(1-z[j]*v)

        c = [fun(v)/prod(kernel(v, j) for j in range(m) if i != j)
             for i, v in enumerate(z)]

        def interp(v):
            return sum(c[i]*prod(kernel(v, j) for j in range(m) if i != j)
                       for i in range(m))

        norm_g = sum(map(abs, c))
        check(all(interp(v) == fun(v) for v in z), "disk interpolation")
        check(abs(fun(0)-interp(0))
              <= prod(z)*(sum(map(abs, coeff))+norm_g), "origin estimate")
        check(norm_g <= 44**m*max(abs(fun(v)) for v in z), "node cost")
    # Entropy variation after clipping. Use either sign and a diluted mean.
    from math import exp
    for T in (2, 8, 32):
        base = {k: 1/11 for k in range(-5, 6)}
        val = {k: min(0.34, max(-0.34, k/7)) for k in base}
        for bias in (-0.85, 0.85):
            w0 = {k: p*exp(T*bias*val[k]) for k, p in base.items()}
            weight = normalized(w0)
            avg = fsum(weight[k]*val[k] for k in base)
            close(bias*avg-kl(weight, base)/T, log(fsum(w0.values()))/T,
                  "truncated entropy duality")
            for mix in (0.01, 0.5, 1):
                user = {k: (1-mix)*p + mix*weight[k] for k, p in base.items()}
                check(kl(user, base)/T <= mix*bias*avg+1e-10, "entropy dilution")


def check_gaussian():
    # SH32 and SH34. The circumference pair is measured in a common mesh.
    from math import asinh, cos, exp, log1p, pi, sin

    mass = 0.38

    def omega(angle, mesh):
        return 2*asinh(0.5*sqrt((mass*mesh)**2 + 4*sin(angle/2)**2))

    def e0(p):
        return sqrt(mass**2 + p*p)

    def loss(arg):
        return -log1p(-exp(-arg))

    for mesh in (0.5, 0.25, 0.125):
        G = 4096
        band = [omega(2*pi*k/G, mesh) for k in range(G)]
        bar = fsum(band)/G

        def ground(M):
            return (M*bar - fsum(omega(2*pi*j/M, mesh)
                                  for j in range(M)))/(2*mesh)

        def logtrace(K, M, seam):
            correction = []
            for j in range(M):
                angle = 2*pi*j/M
                r = exp(-K*omega(angle, mesh))
                correction.append(-0.5*log1p(-2*r*cos(angle*seam)+r*r))
            return K*mesh*ground(M)+fsum(correction)

        def logdet_trace(K, M, seam):
            logs = []
            for j in range(M):
                angle = 2*pi*j/M
                for l in range(K):
                    phase = (2*pi*l + angle*seam)/K
                    logs.append(log((mass*mesh)**2 + 4*sin(angle/2)**2
                                    + 4*sin(phase/2)**2))
            return K*M*bar/2 - fsum(logs)/2

        for M in (8, 12, 16):
            close(ground(M), fsum(loss(M*z) for z in band)/(mesh*G),
                  "common area subtraction")
            K = 9
            for j in range(M):
                p = M//gcd(M, j)
                a = pow(j//gcd(M, j), -1, p) if p > 1 else 0
                v = logtrace(K, M, j)
                close(v, logdet_trace(K, M, j), "Gaussian independent determinant")
                close(v, logtrace(M//p, p*K, a*K), "Gaussian changed basis")
    # Limit pressure for a genuine unwrapped Gaussian spectrum.
    def bias_pressure(T, gamma):
        step = 2*pi/T
        return fsum(loss(4*e0(j*step)-gamma*j*step)
                    for j in range(-4*T, 4*T+1))/T

    p0 = bias_pressure(320, 0)
    positive = bias_pressure(320, 0.5)
    half = bias_pressure(320, 0.25)
    check(positive > half > p0 > 0, "Gaussian pressure gain")
    check(3.95 < (positive-p0)/(half-p0) < 4.15, "quadratic response")
    close(positive, bias_pressure(640, 0.5), "bias convergence")
    print(f"Gaussian  A(4)={p0:.9f}  pressure gain at 0.5={positive-p0:.9f}")


def check_adaptive_gap():
    rng = Random(8127)
    # One pre-existing column, four successive gap reports, one remote.
    rows = list(product(range(2), repeat=6))
    mass = normalized({r: 0.001+rng.random()**3 for r in rows})
    levels = []
    for j in range(1, 5):
        f = tuple(range(j))
        x, y = (j,), (5,)
        joint = marginal(mass, f+x+y)
        px = marginal(mass, f+x)
        py = marginal(mass, f+y)
        pf = marginal(mass, f)
        M = {k: p*pf[k[:-2]]/px[k[:-1]]/py[k[:-2]+k[-1:]]
             for k, p in joint.items()}
        levels.append((M, joint, pf))
    f = marginal(mass, (0,))
    by = marginal(mass, (0, 5))
    complete = marginal(mass, tuple(range(5)))
    for r in rows:
        vals = [log(M[r[:j+1]+r[-1:]]) for j, (M, _, _) in enumerate(levels, 1)]
        close(sum(vals), log(mass[r]*f[r[:1]]/complete[r[:5]]/by[r[:1]+r[-1:]]),
              "SH26a incremental likelihood")
        j = vals.index(max(vals))+1
        M, joint, pf = levels[j-1]
        given = r[:j]
        ref = r[j], r[5]
        costs = [0, 0, 0]
        for x, y in product(range(2), repeat=2):
            k1 = given+ref
            k2 = given+(x, y)
            k3 = given+(ref[0], y)
            k4 = given+(x, ref[1])
            prob = joint[k2]/pf[given]
            costs[0] += prob*M[k3]
            costs[1] += prob*M[k4]
            costs[2] += prob/M[k2]
            close(joint[k1]*joint[k2]/joint[k3]/joint[k4],
                  M[k1]*M[k2]/M[k3]/M[k4], "SH26b cross ratio")
        for cost in costs:
            close(cost, 1, "post-selection conditional mean")
    # Two binary sources coupled only through a hidden binary variable.
    # W(u,v) = 1+exp(u+v), mixed derivative = hidden variance.
    from math import exp
    n = 80
    def simpson(i):
        return (1 if i in (0, n) else (4 if i % 2 else 2))/(3*n)

    rhs = fsum(simpson(i)*simpson(j)*exp((i+j)/n)/(1+exp((i+j)/n))**2
               for i in range(n+1) for j in range(n+1))
    lhs = log(2*(1+exp(2))/(1+exp(1))**2)
    check(abs(lhs-rhs) < 1e-9, "SH26c mixed derivative integral")


def check_shared_binary():
    # Four iid given U reports. The event C depends on all four.
    d = {}
    for u, *bits in product(range(2), repeat=9):
        p = (0.29, 0.68)[u]
        y = tuple(2*bits[2*j]+bits[2*j+1] for j in range(4))
        c = int(sum(b >> 1 == (b & 1) for b in y) >= 3)
        d[(u, c)+y] = 0.5*p**sum(bits)*(1-p)**(8-sum(bits))
    total = sum(mi(d, (1,), (j,), (0,)) for j in range(2, 6))
    check(total <= log(2)+1e-12, "common binary cost")
    shifted = Counter()
    for (u, c, y, *_), prob in d.items():
        for j in (0, 1):
            shifted[(u, c, y ^ j, j)] += prob/2
    check(mi(shifted, (3,), (2, 0), (1,))
          <= mi(shifted, (3,), (2, 0))+mi(d, (1,), (2,), (0,))+1e-11,
          "conditional shift information")


def main():
    check_change_of_basis()
    check_cycle_contraction()
    check_peaks()
    check_secret_readout()
    check_rotation()
    check_information()
    check_layout()
    check_disk_bound()
    check_gaussian()
    check_adaptive_gap()
    check_shared_binary()
    print(f"PASS  {sum(counts.values())} assertions in {len(counts)} groups")


if __name__ == "__main__":
    main()
