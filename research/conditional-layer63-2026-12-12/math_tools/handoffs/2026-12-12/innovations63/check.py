"""Offline finite checks of (5)–(37). Python 3.10+, standard library only."""

from itertools import product
from math import cosh, erf, exp, expm1, fsum, log, log1p, pi, sin, sqrt, tanh


def close(x, y, tol=4e-11):
    assert abs(x - y) <= tol * max(1, abs(x), abs(y)), (x, y)


def leq(x, y):
    assert x <= y + 4e-11 * max(1, abs(x), abs(y)), (x, y)


def matmul(a, b):
    cols = tuple(zip(*b))
    return [[fsum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def power(a, n):
    if not n:
        return [[float(i == j) for j in range(len(a))] for i in range(len(a))]
    return matmul(a, power(a, n - 1))


def trace(a):
    return fsum(row[i] for i, row in enumerate(a))


def prod2(values):
    x, y = values
    return x * y


def finite_ring():
    # The magnetic weight couples the two positions. No product prior.
    beta, n, l = 0.83, 18, 6
    states = list(product((1, -1), repeat=2))
    ids = range(len(states))
    pairs = list(product(ids, repeat=2))
    magnetic = [exp(0.18*x*y + 0.07*y - 0.04*x) for x, y in states]
    jump = exp(-2*beta)

    def mismatch(i, j):
        return sum(s != t for s, t in zip(states[i], states[j]))

    t = [[magnetic[i]*magnetic[j]*jump**mismatch(i, j) for j in ids] for i in ids]
    k = [power(t, u) for u in range(2*n + 1)]
    z = trace(k[n])
    marginal = [k[n][i][i] / z for i in ids]
    c = n-l-1
    jmid = log(trace(k[2*l+1])*trace(k[2*c+1]) / z**2)
    step = {(i, j): t[i][j]*k[n-1][j][i]/z for i, j in pairs}
    four = [0.0, 0.0]
    common = 0.0
    peak = 0.0
    bessel = 0.0
    b = (0.62, -0.43)
    for x in ids:
        mu = {(i, j): k[l][x][i]*t[i][j]*k[c][j][x]/(z*marginal[x]) for i, j in pairs}
        eta = {(i, j): sqrt(mu[i, j]*mu[j, i]) for i, j in pairs}
        h2 = fsum((sqrt(mu[i, j])-sqrt(mu[j, i]))**2 for i, j in pairs)
        loss = fsum(mu[e]*log(mu[e]/eta[e]) for e in pairs)
        mass = fsum(eta.values())
        close(fsum(mu.values()), 1)
        close(h2, 2-2*mass)
        leq(h2, loss)
        common += marginal[x]*h2
        # g_i(W)=a_i(x) sign(W_i), so its two Gaussian moments are exact.
        obs = erf(sqrt(beta/2))

        def cm(i, d, sign):
            prob = (1+states[i][d]*obs)/2
            a = b[d]*states[x][d]
            mean = a*(2*prob-1)
            m = prob*exp(sign*(a-mean)) + (1-prob)*exp(sign*(-a-mean))
            return mean, log(m)

        def psi(i, j):
            out = 0.0
            for d in range(2):
                mi, pi0 = cm(i, d, -1)
                mj, pj0 = cm(j, d, 1)
                out += mi-mj-(pi0+pj0)/2
            return out

        leq(fsum(eta[e]*exp(psi(*e)) for e in pairs), mass)
        leq(fsum(mu[e]*psi(*e) for e in pairs), loss)
        for copies in (2, 4):
            kap = jump**(1/copies)
            side = {1: (1.0, 0.0), -1: (kap, sqrt(1-kap**2))}

            def score(i, j, d):
                s = side[states[i][d]]
                u = side[states[j][d]]
                overlap = s[0]*u[0]+s[1]*u[1]
                close(overlap**copies, jump**int(states[i][d] != states[j][d]))
                return (s[0]*u[1]-s[1]*u[0])/overlap

            r = {e: [score(*e, d) for d in range(2)] for e in pairs}
            lam = [states[x][d]*b[d] for d in range(2)]

            def poly(e):
                val = [a*z0 for a, z0 in zip(lam, r[e])]
                return prod2(1 + 2*y + 2*y*y for y in val)

            leq(fsum(eta[e]*poly(e) for e in pairs),
                mass*prod2(1+2*a*a for a in lam))
            leq(fsum(mu[e]*log(poly(e)) for e in pairs),
                loss + 2*sum(a*a for a in lam))
            cost = []
            correction = []
            for d in range(2):
                # Single-share reduced matrix B, computed from the other overlaps.
                matrix = [[fsum(mu[i, j]*side[states[j][d]][s]*side[states[i][d]][u]
                                /kap**int(states[i][d] != states[j][d]) for i, j in pairs)
                           for u in range(2)] for s in range(2)]
                close(trace(matrix), 1)
                mean = fsum(mu[e]*r[e][d] for e in pairs)
                close(mean, matrix[1][0]-matrix[0][1])
                peak = max(peak, abs(mean))
                if copies == 4:
                    m4 = fsum(mu[e]*r[e][d]**4 for e in pairs)
                    four[d] += marginal[x]*m4
                    leq(m4, sqrt(k[2*l+1][x][x]*k[2*c+1][x][x])/(z*marginal[x]))
                cost.append(mass + fsum(eta[e]*r[e][d]**2 for e in pairs))
                # A^*A=I, so ||A z||^2 equals the mass of eta.
                correction.append(fsum(mu[i, j]*r[i, j][d]*2*sqrt(eta[i, j])
                                       /(sqrt(mu[i, j])+sqrt(mu[j, i])) for i, j in pairs))
                leq(cost[d], 2*mass)
            lhs = fsum(y*y/c0 for y, c0 in zip(correction, cost))
            leq(lhs, h2)
            bessel = max(bessel, lhs/h2)
            for law in (eta, step):
                norm = fsum(law.values())
                square = fsum(law[e]*sum(a*y for a, y in zip(b, r[e]))**2 for e in pairs)
                diag = fsum(b[d]**2*(norm+fsum(law[e]*r[e][d]**2 for e in pairs))
                            for d in range(2))
                # Here the mixed Gram entry uses <s_i,A^*s_j> on block one.
                gram = norm*sum(a*a for a in b) - 2*prod2(b)*fsum(
                    law[e]*prod2(r[e]) for e in pairs)
                close(square, diag-gram)
                leq(square, diag)
            aop = [[t[i][j]*sum(a*y for a, y in zip(b, r[i, j])) for j in ids] for i in ids]
            cov = [trace(matmul(matmul(aop, k[j-1]), matmul(aop, k[n-j-1])))/z
                   for j in range(1, n)]
            leq(max(cov), 0.0)
            leq(fsum(abs(y) for y in cov), square)
    for m4 in four:
        leq(m4, exp(jmid/2))
    # Posterior P for the binary observation sign(W), correlated prior retained.
    cobs = [[prod2((1+u*v*obs)/2 for u, v in zip(x, y)) for y in states] for x in states]
    prior = [fsum(marginal[i]*cobs[i][j] for i in ids) for j in ids]
    adj = [[marginal[i]*cobs[i][j]/prior[j] for i in ids] for j in ids]
    p = matmul(cobs, adj)
    h = [[(x+y)/2] for x, y in states]
    for m in range(6):
        g = matmul(adj, matmul(power(p, m), h))
        pred = matmul(cobs, g)
        var = fsum(marginal[i]*cobs[i][j]*(g[j][0]-pred[i][0])**2 for i, j in pairs)
        lhs = matmul(power(p, 2*m+1), h)
        rhs = matmul(p, lhs)
        close(var, fsum(marginal[i]*h[i][0]*(lhs[i][0]-rhs[i][0]) for i in ids))
        leq(var*(2*m+2), fsum(marginal[i]*h[i][0]**2 for i in ids))
    print(f"coupled ring H2={common:.10g} peak={peak:.10g} Bessel ratio={bessel:.10g}")


def midpoint(f, lo, hi, n=20000):
    h = (hi-lo)/n
    return h * fsum(f(lo+(i+0.5)*h) for i in range(n))


def su2():
    # L=beta_0=1. Integrate the Weyl angle after z=sqrt(beta)*theta.
    prev = 1.0
    for d in (8, 32, 128, 512):
        def weight(z):
            return exp(-2*(d*sin(z/(2*d)))**2) * (d*sin(z/d))**2

        total = midpoint(weight, 0, 15)
        loss = midpoint(lambda x: weight(x)*2*sin(x/(2*d))**2, 0, 15)/total
        e = -d*d*log1p(-loss)
        var = expm1(d*log1p(4/(d*d)))
        assert abs(e-1.5) < prev
        prev = abs(e-1.5)
        leq(var*d, 4*exp(4/d))
    assert prev < 4e-6
    print(f"SU(2) D={d} E1={e:.10g} single noise bound/a={d*var:.10g}")


def binary():
    e, total, u = 0.7, 16, 3

    def q(t):
        return (exp(-e*t)+exp(-e*(total-t)))/(1+exp(-e*total))

    def limit(t):
        return e/2*((exp(-e*t)-exp(-e*(total-t)))/(1+exp(-e*total)))**2

    target = midpoint(limit, u, u+1)
    curvature = (log1p(exp(-e*(2*u-2))) + log1p(exp(-e*(2*total-2*u+2)))
                 - 2*log1p(exp(-e*total)))
    prev = 0.0
    for d in (32, 256, 2048, 16384):
        a = 1/d
        r = tanh(e*a/2)
        beta = -log(r)/2
        mmse = (2*exp(-beta/2)/sqrt(2*pi*beta)
                * midpoint(lambda z: exp(-z*z/(2*beta))/cosh(z), 0, 35))
        log_remain = d*log1p(-mmse)
        assert log_remain < prev
        prev = log_remain
        diff = fsum((q(u+j/d)-q(u+(j+1)/d))**2 for j in range(d))
        score2 = (1-r)/(4*r)*diff
        score4 = (1-sqrt(r))/(4*sqrt(r))*diff
        leq(score2, 1.25*curvature)
    assert abs(score2/target-1) < 4e-5
    assert score4/score2 < 0.006 and prev < -100
    print(f"binary D={d} log retention={prev:.9g} two={score2:.10g} four={score4:.10g}")


def tensor():
    # Exact integer enumeration with A multiplied by 2 and z=1/2.
    n = 3
    ids = list(range(n))
    pair = list(product(ids, repeat=2))

    def a(i, j, k, l):
        return 2*(i == j)*(k == l) + 2*(i == l)*(j == k) + (i == k)*(j == l)

    p = [[a(i, j, l, k) for k, l in pair] for i, j in pair]
    g = [[sum(a(i, b, k, d)*a(j, d, l, b) for b, d in pair)
          for k, l in pair] for i, j in pair]
    for s, (i, j) in enumerate(pair):
        for t, (k, l) in enumerate(pair):
            ident = int(i == k and j == l)
            swap = int(i == l and j == k)
            rank = int(i == j and k == l)
            assert p[s][t] == 2*(ident+rank)+swap
            assert g[s][t] == (8+n)*ident+8*(swap+rank)
    square = diamond = 0
    for w in product(ids, repeat=8):
        u, v = w[:4], w[4:]
        left = right = 1
        for j in range(4):
            left *= a(u[j], v[j], u[j ^ 1], v[j ^ 2])
            right *= a(u[j], v[j], u[j-1], v[(j+1) % 4])
        square += left
        diamond += right
    assert square == sum(x*x for row in g for x in row)
    p2 = [[sum(p[i][k]*p[k][j] for k in range(n*n)) for j in range(n*n)]
          for i in range(n*n)]
    assert diamond == sum(x*x for row in p2 for x in row)
    print(f"tensor exact square={square} diamond={diamond}")
    prev_j, prev_gamma = 10.0, 0.0
    for d in (16, 64, 256, 1024):
        n = d**8
        z = 1/d
        b = 4*z+n*z*z
        plus, minus = n*(n+1)//2-1, n*(n-1)//2
        # Subtract the common affine term before taking logarithms.
        def excess(u):
            return log1p(((1+2*(n+1)/b)**u - 1 +
                          plus*expm1(u*log1p(2/b)) +
                          minus*expm1(u*log1p(-2/b)))/(n*n))

        j = excess(0.5)+excess(3.5)-2*excess(2)
        gamma = (log((1+n+z)**4+plus*(1+z)**4+minus*(1-z)**4)
                 - 2*log(n*b)-excess(2))
        assert 0 < j < prev_j and gamma > prev_gamma
        leq(abs(gamma-4*log(d)), 1e-6)
        prev_j, prev_gamma = j, gamma
    print(f"tensor n=2^80 J={j:.9g} Gamma={gamma:.9g}")


def barrier():
    # A finite positive semigroup, distinct from its small-interior-mass limit.
    k, m = 7, 0.05
    ids = range(k+1)
    prior = [(1-m)/2]+[m/(k-1)]*(k-1)+[(1-m)/2]
    rate = 2/min(prior)
    p = []
    for i in ids:
        row = [int(abs(i-j) == 1)/(rate*prior[i]) for j in ids]
        row[i] = 1-fsum(row)
        p.append(row)

    def heat(s):
        theta = rate*s
        boosts = 0
        while theta > 0.25:
            theta /= 2
            boosts += 1
        # Uniformization at a short time followed by squaring.
        term = power(p, 0)
        value = [[0.0 for _ in ids] for _ in ids]
        coeff = exp(-theta)
        for order in range(18):
            for i, j in product(ids, repeat=2):
                value[i][j] += coeff*term[i][j]
            term = matmul(term, p)
            coeff *= theta/(order+1)
        for _ in range(boosts):
            value = matmul(value, value)
        for i in ids:
            close(fsum(value[i]), 1.0)
        return [[value[i][j]/prior[j] for j in ids] for i in ids]

    def det2(f, g, i, j):
        return (sqrt(f[i]*g[j])-sqrt(f[j]*g[i]))**2

    l = 3.5
    total = heat(16)
    z = fsum(prior[i]*total[i][i] for i in ids)
    w, f, g = heat(1), heat(l), heat(15-l)
    target = 2/z*fsum(prior[x]*prior[y]*w[x][y]*det2(f[x], g[y], i, i+1)
                       for x, y, i in product(ids, ids, range(k)))
    prev = 1.0
    for j in (12, 16, 20):
        a = 2.0**(-j)
        micro, moved = heat(a), heat(15-l-a)
        val = fsum(prior[x]*prior[y]*w[x][y]*prior[i]*prior[r]*micro[i][r]
                   * det2(f[x], moved[y], i, r)
                   for x, y, i, r in product(ids, repeat=4))/(a*z)
        err = abs(val/target-1)
        assert err < prev
        prev = err
    assert err < 0.0002
    print(f"path finite H2/a={val:.10g} limit={target:.10g}")

    # Opposite endpoint contribution alone, after m decreases to zero.
    prev = 0.0
    for k in (128, 512, 2048, 8192, 32768):
        r = [1-2*i/k for i in range(k+1)]
        f = [1+exp(-4*l/k)*x for x in r]
        g = [1-exp(-4*(15-l)/k)*x for x in r]
        val = (-expm1(-4/k)/(1+exp(-64/k))
               * fsum(det2(f, g, i, i+1) for i in range(k)))
        leq(log1p((k//4)/25)/(8*k*k), val)
        assert prev < k*k*val
        prev = k*k*val
    print(f"path k={k} opposite contribution*k^2={prev:.9g}")


if __name__ == "__main__":
    finite_ring()
    su2()
    binary()
    tensor()
    barrier()
    print("PASS")
