"""Finite interval algorithms (E45) to (E50), with gamma = 1.

Only integers and rational numbers enter the certificate.  The formatters
at the end display rational endpoints rounded away from the interval.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import isqrt, prod


def require(test):
    if not test:
        raise ValueError("invalid parameter or failed interval check")


def ceildiv(a, b):
    return -((-a) // b)


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def sqrt_interval(x, bits=72):
    x = F(x)
    require(x >= 0)
    s = 1 << bits
    root = isqrt(floor(x * s * s))
    return F(root, s), F(root + 1, s)


class Angles:
    """Directed fixed-point enclosures at scale 2**bits."""

    def __init__(self, bits):
        require(bits >= 44)
        self.bits = bits
        self.s = s = 1 << bits

        def atan(q):
            total = F()
            power = q
            for j in range(bits):
                total += F((-1)**j, power * (2*j + 1))
                power *= q * q
            return total, F(1, power * (2*bits + 1))
        a, da = atan(5)
        b, db = atan(239)
        p, e = 16*a - 4*b, 16*da + 4*db
        self.pi = floor(s*(p-e)), ceil(s*(p+e))
        self.p = tuple(F(x, s) for x in self.pi)

    def laplace(self, j, m):
        """Four times sin(pi*j/m)^2, after folding."""
        j %= m
        j = min(j, m-j)
        s = self.s
        if j == 0:
            return 0, 0
        if 2*j == m:
            return 4*s, 4*s
        l = self.pi[0] * j // m
        h = ceildiv(self.pi[1] * j, m)
        x, y = l, h
        xsum, ysum = x, y
        for k in range(1, self.bits):
            d = s*s*2*k*(2*k+1)
            l, h = l*x*x//d, ceildiv(h*y*y, d)
            if h <= 1:
                xlo, xhi = xsum-1, ysum+1
                break
            if k % 2:
                xsum -= h
                ysum -= l
            else:
                xsum += l
                ysum += h
        else:
            raise ArithmeticError("sine truncation too short")
        return 4*max(0, xlo)**2//s, ceildiv(4*max(0, xhi)**2, s)

    def omega(self, v):
        """omega(v) = 2 log[(sqrt(v)+sqrt(4+v))/2] for 0 <= v <= 12."""
        s = self.s
        if v == 0:
            return 0, 0
        a = isqrt(s * v) + isqrt(s * (4*s + v))
        # a/(2s) <= exp(omega/2) <= (a+2)/(2s)
        lo = (a-2*s)*s//(a+2*s)
        hi = ceildiv((a+2-2*s)*s, a+2+2*s)
        require(0 <= lo <= hi and 5*hi <= 3*s)
        # Use 4*atanh(z).  Before the factor four the residual is <= 1/s.
        x = y = 0
        l, h = lo, hi
        for k in range(self.bits + 2):
            x += l//(2*k+1)
            y += ceildiv(h, 2*k+1)
            l, h = l*lo*lo//(s*s), ceildiv(h*hi*hi, s*s)
            if h <= 1:
                break
        return 4*x, 4*(y+1)


@lru_cache(maxsize=16)
def phi_table(box, M, bits=72):
    """Rational enclosures at pi*j/M for j=0,...,M.  Axis is first."""
    m, b, d = box
    require(min(box) >= 4 and M > 0)
    f = Angles(bits)
    # Group equal transverse eigenvalues using the exact cosine symmetries.
    transverse = {}
    for j in range(b):
        P = f.laplace(j, b)
        for k in range(d):
            Q = f.laplace(k, d)
            pair = (P[0]+Q[0], P[1]+Q[1])
            transverse[pair] = transverse.get(pair, 0) + 1
    cache = {}

    def total(j):
        a = b0 = 0
        for n in range(m):
            v = f.laplace(2*M*n+j, 2*M*m)
            for (l, h), count in transverse.items():
                key = (l+v[0], h+v[1])
                if key not in cache:
                    cache[key] = (f.omega(key[0])[0], f.omega(key[1])[1])
                low, high = cache[key]
                a += count*low
                b0 += count*high
        return a, b0

    base = total(0)
    result = [(F(0), F(0))]
    for j in range(1, M+1):
        a, b0 = total(j)
        lower = max(f.p[0]*j/(2*m*M), F(a-base[1], f.s))  # (C8)
        upper = F(b0-base[0], f.s)
        require(lower <= upper)
        result.append((lower, upper))
    return tuple(result)


def group(family, r):
    require(family in ("B", "C") and r >= 2)
    if family == "B":
        return 4*r-2, 4*r-2, (1, r-1), F(2*r-1, r)
    mult = (r//2, r//2) if r % 2 == 0 else (r//2, 1, r//2)
    return 4*(r+1), r*(r+1), mult, F(r+1, r)


def root_cost(family, values, table):
    m = len(table)-1
    def phi(k):
        k %= 2*m
        return table[min(k, 2*m-k)]
    shift = 1 if family == "B" else 2
    value = 0
    for j, a in enumerate(values):
        value += phi(a*shift)
        for b in values[:j]:
            value += phi(a+b) + phi(a-b)
    return value*2


def hull(values, coeff):
    """min_j [values[j]+coeff*(k-j)^2], infinity is None."""
    require(coeff >= 0)
    if coeff == 0:
        return [min((v for v in values if v is not None), default=None)]*len(values)
    lines = []
    for j, value in enumerate(values):
        if value is None:
            continue
        intercept = value + coeff*j*j
        while lines:
            i, a, start = lines[-1]
            cross = ceildiv(intercept-a, 2*coeff*(j-i))
            if cross > start:
                break
            lines.pop()
        lines.append((j, intercept, max(0, cross) if lines else 0))
    if not lines:
        return [None]*len(values)
    best = []
    n = 0
    for k in range(len(values)):
        while n+1 < len(lines) and lines[n+1][2] <= k:
            n += 1
        i, a, _ = lines[n]
        best.append(a+coeff*k*(k-2*i))
    return best


def step(cost, width, coeffs):
    n = len(cost)
    stride = 1
    for coeff in coeffs[::-1]:
        block = stride*width
        for i in range(0, n, block):
            for k in range(stride):
                indices = slice(i+k, i+block, stride)
                cost[indices] = hull(cost[indices], coeff)
        stride = block


def lattice_min(family, mult, N, M, half_table, speed):
    """Minimum of the trapezoidal grid action. Inputs are integers."""
    width = M+1
    cost = [None]*(width**len(mult))
    rows = []
    for zrev in combinations_with_replacement(range(width), len(mult)):
        z = zrev[::-1]
        flat = 0
        for j in z:
            flat = flat*width+j
        x = tuple(j for j, k in zip(z, mult) for _ in range(k))
        w = root_cost(family, x, half_table)
        rows.append((flat, w))
        fixed = x[0] == M if family == "B" else all(
            a+b == M for a, b in zip(x, x[::-1]))
        if fixed:
            cost[flat] = w
    for k in range(N):
        step(cost, width, tuple(speed*v for v in mult))
        result = [None]*len(cost)
        for idx, w in rows:
            result[idx] = cost[idx]+(1 if k+1 == N else 2)*w
        cost = result
    return min(v for v in cost if v is not None)


def action(family, r, box, u, N, M, bits=72):
    """Interval for I(u) via (E49), with u rational."""
    require(u > 0 and N >= 1 and M >= 2 and M % 2 == 0)
    cad, _, mult, _ = group(family, r)
    f = Angles(bits)
    phi = phi_table(box, M, bits)
    t = F(u)/2
    dt = t/N
    m = box[0]
    volume = prod(box)
    mu = F(volume, m*m)
    pmax = phi[-1][1]
    B = []
    for side, rounder in enumerate([floor, ceil]):
        table = [rounder(half[side]*dt*f.s/2) for half in phi]
        speed = rounder(mu*f.p[side]**2*f.s/(2*dt*M*M))
        B.append(F(lattice_min(family, mult, N, M, table, speed), f.s))
    H = 2*r*r*pmax
    C0 = 2*r*r*f.p[1]*pmax
    H2 = cad*max(pmax/2, F(volume*max(box), 4*m*m))
    eps2 = f.p[1]**2*r/(M*M)
    W2 = H2*dt*dt*t*(2*H/mu)/12
    W3 = C0*C0*t*dt*dt/(24*mu)+mu*N*eps2/(4*dt)+H2*t*eps2/8
    return 2*max(F(0), B[0]-W2-W3), 2*(B[1]+W2)


def anchors(family, r, box, M, bits=72):
    """Intervals for S, T, T# and T#/T, (E38),(E50)."""
    cad, Q, _, b = group(family, r)
    m = box[0]
    f = Angles(bits)
    p, q = f.p
    phi = phi_table(box, M, bits)
    c0, c1 = sqrt_interval(F(prod(box), cad*m*m), bits)
    c0 = max(c0, F(1, cad*m))
    g0 = p/(2*m)
    p0 = phi[-1][1]
    heights = [(max(2*a/(1+2*a), sqrt_interval(2*a, bits)[0]),
                sqrt_interval(2*z, bits)[1])
               for a, z in phi]
    lo = max(2*g0/(1+2*g0), sqrt_interval(2*g0, bits)[0])
    hi = heights[-1][1]
    require(min(x[0] for x in heights[1:]) > 0)
    j0 = max(lo*p*p/2, 2*p/M*sum(a for a, z in heights[:-1]))
    j1 = min(hi*q*q/2, 2*q/M*sum(z for a, z in heights[1:]))
    t0 = max(p*p/hi, 2*p/M*sum(1/z for a, z in heights[1:]))
    t1 = min(q*q/lo, 4*sqrt_interval(m*q/M, bits)[1]
             + 2*q/M*sum(1/a for a, z in heights[1:-1]))
    b0 = max(F(1), b*g0/p0) if family == "B" or r % 2 == 0 else F(1)
    return ((Q*c0*j0, Q*c1*j1), (c0*t0, c1*t1),
            (b0*c0*t0, b*c1*t1), (b0, b))


def refine(family, r, box, bracket, N, M, bits=72):
    """One conservative midpoint update (E39). May leave interval unchanged."""
    left, right = bracket
    require(0 < left <= right)
    if left == right:
        return bracket
    u = (left+right)/2
    (s0, s1), _, _, _ = anchors(family, r, box, M, bits)
    lo, hi = action(family, r, box, u, N, M, bits)
    if hi < s0:
        return u, right
    # If T# >= u+(right-left)/4 then d >= (right-left)/16 in (E39).
    d = (right-left)/16
    m = box[0]
    mu = F(prod(box), m*m)
    p = Angles(bits).p[0]
    sigma = p*p*mu/(64*s1)
    rs = sqrt_interval(r, bits)[1]
    lower = 2/(m*rs)*min(d**3/(24*m*mu), p*min(d, sigma)/8)
    if s1-lo < lower:
        return left, (left+3*right)/4
    return bracket


def threshold(family, r, box, tolerance):
    """Absolute time tolerance. Dense grids may require substantial memory."""
    require(tolerance > 0)
    N, bits = 4, 72
    _, _, interval, _ = anchors(family, r, box, 2, bits)
    while interval[1]-interval[0] > tolerance:
        new = refine(family, r, box, interval, N, 2*N*N, bits)
        if new == interval:
            N *= 2
            bits += 8
        else:
            interval = new
    return interval


def outward(pair, decimal_places=6):
    # All uses here are nonnegative.
    result = []
    for endpoint, rounder in zip(pair, [floor, ceil]):
        s = 10**decimal_places
        i, j = divmod(rounder(endpoint*s), s)
        result.append(f"{i}.{j:0{decimal_places}d}")
    return "["+", ".join(result)+"]"
