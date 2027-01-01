"""J1-J5. Standard library only. No Wilson Monte Carlo data."""
from fractions import Fraction as Q
from math import exp, log, sqrt, pi, isclose
from itertools import product


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rational(x):
    require(type(x) in (str, int, Q), "use integers, rational strings, or Fraction")
    return Q(x)


def bounds(m, beta, rows):
    """J4a k values including factor 1/4, rows = (u, lo, hi), both endpoints."""
    require(type(m) == int and m > 0, "positive number of links")
    beta = rational(beta)
    require(beta > 0, "positive beta")
    grid = []
    for row in rows:
        require(type(row) in (tuple, list) and len(row)==3, "three rational columns")
        grid.append(tuple(map(rational, row)))
    require(len(grid) >= 2 and all(len(row) == 3 for row in grid), "shape")
    require(grid[0][0] == 0 and grid[-1][0] == beta, "missing endpoints")
    require(all(0 <= lo <= hi and lo <= 32*m for _, lo, hi in grid), "k interval")
    lo = hi = Q(0)
    for (u, left, _), (v, _, right) in zip(grid, grid[1:]):
        h = v-u
        x = 32*m*h
        require(0 < x <= Q(1, 2), "need 0 < 32*m*step <= 1/2")
        lo += h*(1-x)*left
        hi += h*min(right, 32*m)/(1-x)
    require(lo <= hi, "inconsistent input")
    return lo, hi


def close(x, y, tol=1e-10):
    require(isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y))


def tr(a):
    return list(zip(*a))


def mul(a, *tail):
    for b in tail:
        a = [[sum(x*y for x, y in zip(row, col)) for col in tr(b)] for row in a]
    return a


def power(a, n):
    return mul([[int(i == j) for j in range(len(a))] for i in range(len(a))],
               *([a]*n))


def tensor(a):
    return [[x*y for x in u for y in v] for u in a for v in a]


def pair(a, b):
    return sum(x*y for u, v in zip(a, b) for x, y in zip(u, v))


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def algebra(b):
    # A positive rectangular G. Nonconstant magnetic weight breaks spin flip.
    beta = 0.7
    z = sqrt(exp(-beta)*0.6)
    q, r0 = sqrt(exp(beta)-z*z+0.4*exp(-beta)), sqrt(exp(beta)-z*z-0.4*exp(-beta))
    c, d = (q+r0)/2, (q-r0)/2
    g = [[c, z, d], [1.3*d, 1.3*z, 1.3*c]]
    t0 = mul(g, tr(g))
    a = tensor(t0)
    h = tensor(g)
    states = list(product([-1, 1], repeat=2))

    def seam(s):
        return [[a[i][j]*exp(-beta*s*(u-v)*(x-y)) for j, (x, y) in enumerate(states)]
                for i, (u, v) in enumerate(states)]

    r = (b-2)//2
    l = b-2-r
    prop = power(a, b-1)
    points = (0, 0.11, 0.23, 0.77, 0.89, 1)
    fs, ns, zs, ks = {}, {}, {}, {}
    for s in points:
        f = fs[s] = mul(tr(h), power(a, r), seam(s), power(a, l), h)
        ns[s] = pair(f, f)
    for s, t in product(points, repeat=2):
        z = zs[s, t] = trace(mul(seam(s), prop, seam(t), prop))
        close(z, pair(fs[s], tr(fs[t])))
        k = ks[s, t] = -log(z/sqrt(ns[s]*ns[t]))
        k1 = k2 = 0.0
        for f, ft in zip(fs[s], tr(fs[t])):
            for v, w in zip(f, ft):
                p = v*w/z
                k1 += p*log(p*ns[s]/(v*v))
                k2 += p*log(p*ns[t]/(w*w))
        close(k, (k1+k2)/2)
        if s == 0 and t == 1:
            close(k1, k2)
        if s == t and (b % 2 == 0 or s in (0, 1)):
            close(k, 0)
    if b % 2:
        require(ks[0.23, 0.23] > 1e-9, "odd shift should matter here")
    close(ks[0, 1], 2*log(trace(power(t0, 2*b)))-log(trace(power(t0, 4*b))))
    for i, j, k, l in product(points, repeat=4):
        if i < j and k < l:
            close(log(zs[i, k]*zs[j, l]/(zs[i, l]*zs[j, k])),
                  ks[i, l]+ks[j, k]-ks[i, k]-ks[j, l])
    close(log(zs[0.11, 0.11]/zs[0.11, 0.89]), ks[0.11, 0.89]-ks[0.11, 0.11])
    close(log(zs[0.11, 1]*zs[0, 0]/(zs[0, 1]*zs[0.11, 0])),
          ks[0, 1]+ks[0.11, 0]-ks[0.11, 1])


def gaussian():
    # F_a(x)=sum_{i=+/-1} exp(i*a+sqrt(beta)*i*x), wrt Gaussian measure.
    # True terminal output F_a F_b, reference outputs F_a^2 and F_b^2.
    beta, a, b = 0.57, 0.71, -0.33

    def prior(a, b):
        w = (exp(-a-b+2*beta), exp(a-b)+exp(b-a), exp(a+b+2*beta))
        return sum(w), tuple(x/sum(w) for x in w)

    z, p = prior(a, b)
    n1, q = prior(a, a)
    n2, r = prior(b, b)
    expected = -log(z/sqrt(n1*n2))
    ey = 2*(q[2]-q[0])
    resolution = 192
    dt = beta/resolution
    ksum = fisher = kprev = 0
    for j in range(resolution+1):
        u = j*dt
        shift = 2*sqrt(u)
        km = fm = end = 0
        for i in range(-160, 161):
            x = i/12
            ga, gb, gc = (exp(-(x+y)**2/2)/(12*sqrt(2*pi)) for y in (shift, 0, -shift))

            def posterior(w):
                l, m, r = ga*w[0], gb*w[1], gc*w[2]
                total = l+m+r
                mean = 2*(r-l)/total
                return total, mean, 4*(l+r)/total-mean*mean

            mass, mp, _ = posterior(p)
            mqmass, mq, vq = posterior(q)
            _, mr, _ = posterior(r)
            km += mass*((mp-mq)**2+(mp-mr)**2)/4
            fm += mqmass*vq**2/4
            end += mqmass*(mq-ey)**2/4
        # Signal norm at most 2. Verify one-sided differential bound for grid.
        require(km+1e-11 >= kprev*exp(-8*dt), "J4a")
        kprev = km
        weight = dt/3*(1 if j in (0, resolution) else 4 if j % 2 else 2)
        ksum += km*weight
        fisher += fm*weight
    close(ksum, expected, 2e-8)
    close(fisher, end, 2e-8)
    print("J2 J4 Gaussian PASS | cost %.10g Fisher/4 %.10g" % (ksum, fisher))


def incident_parity():
    # Any nonzero gauge-averaged moment must have even incidences at
    # all seven vertices, by independent central signs. Up to degree 3
    # the chosen edge can occur only twice, with no other edge.
    for side in (4, 5, 8):
        a = (0, 0, 0)
        b = (1, 0, 0)
        seven = [a] + [tuple(d % side if j == i else 0 for j in range(3))
                       for i in range(3) for d in (1, -1)]
        seven_ids = {v: 1 << i for i, v in enumerate(seven)}
        masks = []
        for u in product(range(side), repeat=3):
            for i in range(3):
                v = tuple((x+(i == j)) % side for j, x in enumerate(u))
                if u in seven_ids or v in seven_ids:
                    masks.append(seven_ids.get(u, 0) ^ seven_ids.get(v, 0))
        target = seven_ids[a] ^ seven_ids[b]
        require(len(masks) <= 42 and masks.count(target) == 1, "star size")
        require(all(target ^ x ^ y for x in masks for y in masks), "degree 3")
    print("J5 low-end PASS | seven gauge vertices on side lengths 4,5,8")


def tests():
    for b in range(2, 8):
        algebra(b)
    print("J1 J3 PASS | positive noncommuting transfer, b=2..7, 1350 rectangles")
    gaussian()
    incident_parity()
    for m in (1, 2, 4):
        n = 64*m
        grid = [(Q(i, n), Q(i, n), Q(i, n)) for i in range(n+1)]
        lo, hi = bounds(m, 1, grid)
        require(lo <= Q(1, 2) <= hi, "rational linear response")
    for bad in (['000','111'], [(0, 0, 0), (1, 1, 1)], [(1, 0, 0)], [(0, 2, 1), (1, 1, 1)]):
        try:
            bounds(1, 1, bad)
        except ValueError:
            continue
        raise AssertionError("bad grid accepted")
    print("J4a PASS | rational interval inputs, order and endpoint checks")


if __name__ == "__main__":
    tests()
