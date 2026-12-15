"""Read-only finite algebra checks. Run with python3 -I -B, no dependencies."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, factorial
from pathlib import Path
import re


def check_lattices():
    """The time seam and the residual seam are the same lattice."""
    total = omitted = 0
    for q, x, t in product(range(2, 24), range(1, 8), range(1, 9)):
        # Coordinates (old time x, long direction t). Columns of the first
        # basis are (x,t/q) and (0,t), of the second (x,t/q) and (qx,0).
        # The latter change of basis has determinant -1.
        for a, b in product(range(-2, 3), repeat=2):
            u, v = a + q * b, -b
            assert (a * x + b * q * x, F(a * t, q)) == (
                u * x, F(u * t, q) + v * t)
            assert (u + q * v, -v) == (a, b)
            # Dropping the residual temporal shift in the new time direction.
            omitted += (a % q != 0)
            total += 1
    assert omitted > total // 2
    return total, omitted


def check_dilation():
    total = 0
    for k in range(17):
        q = 2**k
        for coeff, mass in product(range(-11, 12), range(1, 9)):
            a = F(1, 11 * q**5)
            lam = coeff * a
            shape_a = q**3 * a * F(mass, 8)
            new_a = q * shape_a
            assert new_a <= 16**k * a
            for m in (1, 3, 11):
                if abs(q * lam) <= m * new_a:
                    assert abs(lam) <= m * 8**k * a
                    assert (q * lam)**2 == 4**k * lam**2
                total += 1
    return total


def check_windows():
    """R2 with shifted exponents, including both endpoint inequalities."""
    total = 0
    for r, k, m in product((F(3, 2), F(2), F(4), F(7)), range(1, 4),
                           (4, 12, 25, 100)):
        R = 2 * r - 1
        if m <= k * R:
            continue
        for index in range(1, 23):
            B = F(1, 1000 * m)
            x = B * (m + F(index, 5))
            lo, hi = x / R - k * B, R * x + k * B
            eps = x
            for y in (lo, (lo + hi) / 2, hi):
                assert (m / R - k) * B < y <= 2 * R * eps
                assert y**2 >= (1 / R - F(k, m))**2 * x**2
                total += 1
    return total


def exp_bounds(v, n=35):
    """Rational Taylor enclosure on |v| <= 1. Geometric majorant for the tail."""
    assert abs(v) <= 1
    p = sum((v**i / factorial(i) for i in range(n + 1)), F(0))
    err = 2 * abs(v)**(n + 1) / factorial(n + 1)
    return p - err, p + err


def check_remainder():
    total = 0
    last_hi = F(0)
    for j in range(-80, 81):
        z = F(j, 80)
        low, high = exp_bounds(z)
        if z:
            low, high = ((p - 1 - z) / z**2 for p in (low, high))
        else:
            low = high = F(1, 2)
        assert low > last_hi
        if z < 0:
            assert high <= -1 / z
        last_hi = high
        total += 1
    # f(-v) <= 1/v for the large negative tail, via e^{-v} <= 1.
    for v in range(1, 101):
        assert F(1 - 1 + v, v**2) == F(1, v)
    return total


def check_thermal():
    """Use rational eigenvalues of A^2 and exact arithmetic for N1, N11, N12."""
    total = 0
    for weights in combinations_with_replacement(range(1, 10), 5):
        if weights[0] == weights[-1]:
            continue
        z1 = sum(weights)
        z2 = sum(w*w for w in weights)
        z3 = sum(w**3 for w in weights)
        p = [F(w, z1) for w in weights]
        X = F(z1**2, z2)
        d = [X*pi - 1 for pi in p]
        delta = max(d)
        assert delta == F(z1*max(weights), z2) - 1
        D = sum(pi*abs(di) for pi, di in zip(p, d))
        Q = sum(pi*di**2 for pi, di in zip(p, d))
        assert D == sum(abs(X*pi*pi - pi) for pi in p)
        assert Q == F(z1*z3, z2*z2) - 1
        assert D**2 <= Q
        eta = X * delta * D / 8
        K = 8 * Q / (delta * D)
        for sign in (-1, 1):
            side = [pi * sign * di for pi, di in zip(p, d) if sign*di > 0]
            assert sum(side) == D / 2
            band = [pi * sign * di for pi, di in zip(p, d)
                    if eta/(X*delta) <= sign*di <= K*delta]
            assert sum(band) >= D/4
            assert len(band)*K*delta*max(p) >= D/4
        for M in (1, 2, 4):
            assert sum(pi*di**2 for pi, di in zip(p, d)
                       if abs(di) <= M*delta) <= M*delta*D
        total += 1
    return total


def check_models():
    """The raw counterexample and the balanced critical comparison in section 6."""
    total = 0
    for k in (2, 4, 8, 16, 32, 64, 128, 256, 512):
        H = k**4
        a = F(1, k*k)
        rare = ((1, a), (k*k, -F(1, k)), (H-k*k-1, (k-a)/(H-k*k-1)))
        flat = ((H//2, a), (H//2, -a))
        for spec in (rare, flat):
            assert sum(m for m, _ in spec) == H
            assert sum(m*l for m, l in spec) == 0
            assert max(l for _, l in spec) == a
            second = sum(m*l*l for m, l in spec)
            assert 1 <= second <= 1 + 2*a
            absolute = sum(m*abs(l) for m, l in spec)
            assert a*absolute == (F(2, k) if spec == rare else F(1))
            for M in range(1, min(k, 12)):
                central = sum(m*l*l for m, l in spec if abs(l) <= M*a)
                if spec == rare:
                    assert central == second - 1 <= 2*a
                else:
                    assert central == 1
                total += 1
    return total


def check_rank_drop():
    """Compare direct heat powers to the covariance and endpoint estimates."""
    total = 0
    for weights in combinations_with_replacement(range(1, 8), 4):
        if weights[0] == weights[-1]:
            continue
        z1 = sum(weights)
        p = [F(w, z1) for w in weights]
        H = 1 / sum(pi**2 for pi in p)
        u = [H*pi for pi in p]
        delta = max(u)-1
        V = sum(pi*(ui-1)**2 for pi, ui in zip(p, u))
        c0 = delta**2 / (delta**2 + 4*V)
        bulk = sum(pi for pi, ui in zip(p, u) if ui <= 1+delta/2)
        assert bulk >= c0
        prev = F(0)
        for T in (2, 3, 4, 6, 9):
            r = T - 1
            L, B = (1+delta/2)**r, (1+delta)**r
            G = [ui**r for ui in u]
            mean = sum(pi*g for pi, g in zip(p, G))
            second = sum(pi*g*g for pi, g in zip(p, G))
            var = second - mean**2
            cov = sum(pi*(ui-1)*(g-1) for pi, ui, g in zip(p, u, G))
            assert var * V >= cov**2
            assert var >= c0*(B-L)**2/H
            assert mean <= 2*L or var >= c0*mean**2/4
            for ui, g in zip(u, G):
                d = ui-1
                assert d*(g-1) >= r*d*d/(1+r*abs(d))
            direct = F(sum(w**T for w in weights)**2, sum(w**(2*T) for w in weights))
            loss = H-direct
            assert loss >= prev
            prev = loss
            denom = sum(pi*ui*g*g for pi, ui, g in zip(p, u, G))
            assert loss/H == 1-mean**2/denom
            assert loss/H >= var/second
            assert loss/H >= (c0/8)*min(1, (B/L-1)**2/H)
            assert denom-1 <= 2*T*T*(1+delta)**(2*T)*V
            total += 1
    return total


def check_saturation():
    """TIME section 3, enclosing the logarithm-dependent factor using rationals."""
    total = 0
    for k in (16, 32, 64, 128, 256, 512, 1024, 4096):
        N = k**4
        m = N-k*k-1
        gamma = (k-F(1,k))/m
        # log k <= bit_length(k)-1 for the powers of two in this check.
        # e^x <= 1/(1-x), 0 <= x < 1.
        upper_v = 1/(1-k*(k.bit_length()-1)*gamma)
        lo = (m+2*k/upper_v)**2/(m+k*k+1)
        hi = (m+2*k)**2/(m+(k*k+1)/upper_v**2)
        assert N-2*k*k-10*k <= lo <= hi <= N-2*k*k+10*k
        total += 1
    return total


def check_pressure():
    """R2 directions, signed linear cancellation, model substitution in N22."""
    total = bad_sign = 0
    for tau, width, r, U, B in product((1, 2), (F(1, 2), 1, 3),
                                        (F(3, 2), F(2), F(4)),
                                        (F(0), F(1, 5), F(1, 2)), (1, 3)):
        t = tau + width
        u = tau + r*width
        beta = t*U + B
        beta2 = u*U + B
        a_tau = tau*U + B
        C = r*beta2 - beta
        assert C == (r-1)*(a_tau + (r+1)*width*U)
        for w, z in product((F(1, 4), F(1), F(4), F(8)), (1/r, F(1), r)):
            lam = beta - w
            mu = beta2 - z*w
            D = lam - r*mu + C
            a = beta
            assert D >= 0
            assert lam**2 - r**2 * mu**2 <= 2*lam*(lam-r*mu)
            assert 2*lam*(lam-r*mu) <= 2*a*D - 2*C*lam
            bad_sign += lam-r*mu-C < 0
            total += 1
    assert bad_sign > 0
    for tau in (F(1), F(2), F(5, 2), F(10)):
        t = F(9, 5)*tau
        assert t/tau*(-2*t**-6 + 6*(t-tau)*t**-7) == F(2, 3)*F(5, 9)**5*tau**-6
    return total, bad_sign


def check_sector():
    """Check the circular boundary map and moments of the displaced measure."""
    circles = powers = 0
    for num, den, R in product(range(1, 8), range(1, 12), range(1, 6)):
        if num > den:
            continue
        u = F(num, den)
        c, s = (1-u*u)/(1+u*u), 2*u/(1+u*u)
        assert c*c+s*s == 1
        # g = R*(c+i s)/(1-(c+i s)^2), on the upper-right quarter circle.
        real, imag = 1-c*c+s*s, -2*c*s
        assert c*real+s*imag == 0
        assert R*(s*real-c*imag)/(real**2+imag**2) == R/(2*s)
        circles += 1
    for u, v, eta in product(range(1, 7), range(1, 6), range(1, 5)):
        y = F(u, 8)
        g = y/(1-y*y)
        shift = F(eta, 10)*y
        weights = ((F(1, 3), F(0)), (F(2, 3), F(v, 7)))
        for j in range(9):
            direct = sum(p*(g*a+shift)**j for p, a in weights)
            expanded = sum(
                comb(j, l)*shift**(j-l)*g**l*sum(p*a**l for p, a in weights)
                for l in range(j+1))
            assert direct == expanded
            powers += 1
    return circles, powers


def check_future():
    total = 0
    for x, power, q in product(range(1, 5), range(1, 15), range(1, 8)):
        t = x * 2**power
        v = F(2048*x**4, t**3)*(1+F(q, 10))
        correction = F(384*x**4, t**3)
        assert (v-correction)/3 > v/4 > F(2048*x**4, (2*t)**3)
        assert F(16**power, 2**(6*power)) == F(1, 4**power)
        for k in (2, 16):
            W = q*q*x
            assert F(k*q*q, W) == F(k, x)
            total += 1
    return total


def check_discount():
    total = peaks = 0
    for j, step in product(range(4, 160), range(8)):
        ell = j+F(step, 8)
        r, M = 2+1/(ell-1), 2+2/ell
        assert 1-r/M == (ell-2)/(2*(ell-1)*(ell+1)) >= 1/(4*ell)
        assert (r-1)*32 <= 64
        assert 2 < r < M <= F(5, 2)
        assert 1/M == ell/(2*(ell+1))
        v = 1024/ell + 1/ell**2
        # Compare a tail with twice the limiting upper estimate for the cost.
        assert (v-128/ell**2)/r > v/M
        # ell = p/8.  ell - log_2(ell) >= ell/2 by integer powers.
        assert ell**16 <= 2**int(8*ell)
        total += 1
    for seq in product((1, 4, 23, 241), repeat=6):
        # gamma=3/2. Squaring makes the maximum comparison rational.
        m = max(range(len(seq)), key=lambda j: F(seq[j]**2, 8**j))
        for k, val in enumerate(seq[m:]):
            assert val**2 <= 8**k * seq[m]**2
            assert (F((k+1)**3*val, 4**k*seq[m]))**2 <= F((k+1)**6, 2**k)
        assert seq[0]**2 * 8**m <= seq[m]**2
        peaks += 1
    return total, peaks


def check_density():
    """Stationary laws on periodic words give exact finite gap probabilities."""
    count = intervals = 0
    for length in range(1, 11):
        for bits in product((0, 1), repeat=length):
            indices = [i for i, bit in enumerate(bits) if bit]
            if not indices:
                continue
            gaps = [(i, j-i) for i, j in zip(indices, indices[1:]+[indices[0]+length])]
            assert sum(d for _, d in gaps) == length
            for L in (1, 4, 7):
                # eta=1/2. For each gap starting at i, list the possible
                # centers that observe it at an offset j >= L with j <= 2*d.
                flagged = {(i-j) % length for i, d in gaps for j in range(L, 2*d+1)}
                bound = sum(1+2*d for _, d in gaps if 2*d >= L)
                assert len(flagged) <= bound
                intervals += 1
            count += 1
    return count, intervals


def check_markdown():
    links = 0
    tags = []
    for doc in Path(__file__).parent.glob("*.md"):
        body = doc.read_text(encoding="utf-8")
        for rel in re.findall(r"\]\(([^()]+\.md)\)", body):
            assert (doc.parent / rel).is_file(), rel
            links += 1
        assert body.count(r"\[") == body.count(r"\]")
        assert body.count(r"\(") == body.count(r"\)")
        tags.extend(int(m) for m in re.findall(r"\\tag\{N(\d+)\}", body))
    assert sorted(tags) == list(range(1, 51))
    return links, len(tags)


if __name__ == "__main__":
    for test in (check_lattices, check_dilation, check_windows, check_remainder,
                 check_thermal, check_models, check_rank_drop, check_saturation,
                 check_pressure, check_sector, check_future, check_discount,
                 check_density, check_markdown):
        print(test.__name__, test())
