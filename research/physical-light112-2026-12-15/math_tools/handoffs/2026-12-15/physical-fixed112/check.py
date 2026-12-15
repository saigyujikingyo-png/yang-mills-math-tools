"""Read-only checks for physical-fixed112. Python 3, standard library."""
from fractions import Fraction as F
from itertools import product
from math import exp, expm1, log, hypot


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def matvec(A, x):
    return tuple(dot(row, x) for row in A)


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y))


def wall_counts():
    count = 0
    for l in (16, 24, 32, 64, 96):
        for w in range(1, l//8+1):
            for start in range(l):
                times = {(start+i) % l for i in range(w)}
                hits = 0
                for a in range((l+15)//16, l//8+1):
                    # Taking both edge types at each origin maximizes contacts.
                    inner = {(i % l, 0) for i in range(1-a, a)}
                    inner.update((i % l, 1) for i in range(-a, a))
                    closed = inner | {((-a) % l, 0), (a, 0)}
                    block = set(product(times, (0, 1)))
                    touches = bool(closed & block) and not block <= inner
                    if touches:
                        assert (a in times) or ((-a) % l in times)
                        hits += 1
                    count += 1
                assert hits <= 2*w
    return count


def observation_checks():
    # K below represents T^(l/2). Its label and sign eigenvalues are 1/2 and 2/3.
    points = list(product((0, 1), (-1, 1)))
    K = tuple(tuple(F(3 if i == j else 1, 4)*F(5 if s == t else 1, 6)
                    for j, t in points) for i, s in points)
    psi = tuple(F(s, 2) for _, s in points)
    b = tuple(map(abs, psi))
    val = F(2, 3)
    assert matvec(K, psi) == tuple(val*p for p in psi)
    d = dot(b, matvec(K, b))
    count = 0
    for amplitudes in product((F(i, 2) for i in range(-2, 3)), repeat=2):
        f = tuple(s*amplitudes[i] for i, s in points)
        v = tuple(a*b for a, b in zip(f, psi))
        corr = sum(f[i]*f[j]*K[i][j]**2 for i, j in product(range(4), repeat=2))
        ell = dot(v, matvec(K, b))
        assert corr >= 2*val*dot(v, matvec(K, v)) >= 2*val*ell**2/d
        count += 1
    # F6 with two coordinates and counting measure. The optimizer changes a sign.
    S = ((1, 1), (0, 1))
    f, w = (1, F(-1, 4)), (1, F(1, 2))
    z = matvec(S, f)
    B2 = dot(z, z)
    residual = minus(w, matvec(tuple(zip(*S)), z))
    assert max(map(abs, f)) == 1
    assert dot(f, w) == sum(map(abs, residual)) + B2 == F(7, 8)
    assert B2 == F(5, 8)
    return count


def spin_ring():
    l = 8
    r = tuple(F(i, i+2) for i in (2, 3, 1, 4, 0, 1, 3, 5))
    xs = list(product((-1, 1), repeat=l))
    size = len(xs)
    raw = []
    for x in xs:
        mass = F(1)
        for i in range(l):
            mass *= 1+r[i]*x[i]*x[(i+1) % l]
        raw.append(mass)
    loop = F(1)
    for v in r:
        loop *= v
    assert sum(raw) == 2**l*(1+loop)
    mu = tuple(p/sum(raw) for p in raw)
    spins = tuple(tuple(x[i] for x in xs) for i in range(l))

    def inner(x, y):
        return sum(p*a*b for p, a, b in zip(mu, x, y))

    def Q(i, f):
        k = 1 << (l-1-i)
        return tuple((f[j]-f[j ^ k])*raw[j ^ k]/(raw[j]+raw[j ^ k])
                     for j in range(size))

    def step(indices, f):
        q = [Q(i, f) for i in indices]
        return tuple(a-sum(g)/l for a, g in zip(f, zip(*q)))

    c = tuple(2*a/(1-a*a) for a in r)
    d = tuple((1+a*a)/(1-a*a) for a in r)
    for i in range(l):
        next_i = (i+1) % l
        b = d[i-1]+d[i]
        assert c[i-1]+c[i] <= b
        expect = tuple((c[i-1]*x[i-1]+c[i]*x[next_i])/b for x in xs)
        assert minus(spins[i], Q(i, spins[i])) == expect
        assert inner(spins[i], spins[next_i]) >= r[i]
        v = Q(i, spins[i])
        assert inner(v, v) <= 2*(1-r[i])
        assert Q(i, v) == v

    # Exact telescoping for the discrete contractions P = I - H/l.
    # The discrete integrated constant is 1. The continuous integral gives 1/2.
    F0 = spins[0]
    test = tuple(x[2]+x[7]*x[3]*x[4]-x[6] for x in xs)
    assert Q(1, Q(0, F0)) != Q(0, Q(1, F0))
    widths = (1, 2, 3)
    omega = F(1, len(widths))
    steps = 5
    tests = [test]
    full = F0
    for _ in range(steps):
        tests.append(step(range(l), tests[-1]))
        full = step(range(l), full)
    lhs = rhs = J = F(0)
    for a in widths:
        inside = tuple(i % l for i in range(1-a, a))
        walls = ((-a) % l, a)
        outside = set(range(l))-set(inside)-set(walls)
        f = F0
        for k in range(steps):
            assert all(not any(Q(j, f)) for j in outside)
            for j in walls:
                qf = Q(j, f)
                rhs += omega*inner(qf, Q(j, tests[steps-1-k]))/l
                J += omega**2*inner(qf, qf)/l
            f = step(inside, f)
        lhs += omega*inner(test, minus(f, full))
    assert lhs == rhs and lhs != 0
    assert lhs**2 <= J*inner(test, test)
    return size, steps


def solve_tridiagonal(diag, edges, rhs):
    b, v = list(diag), list(rhs)
    for i, c in enumerate(edges):
        assert b[i] > 0
        b[i+1] -= c*c/b[i]
        v[i+1] += c*v[i]/b[i]
    out = [v[-1]/b[-1]]
    for i in range(len(edges)-1, -1, -1):
        out.append((v[i]+edges[i]*out[-1])/b[i])
    return out[::-1]


def absorption():
    count = 0
    for l in (32, 64, 128):
        for n in range(1, 8):
            for choices in product((F(1, 2), F(2)), repeat=n-1):
                r = [F(0)] + [1-a/l for a in choices] + [F(0)]
                c = [2*a/(1-a*a) for a in r]
                d = [(1+a*a)/(1-a*a) for a in r]
                b = [d[i]+d[i+1] for i in range(n)]
                gamma = [b[i]-c[i]-c[i+1] for i in range(n)]
                u = solve_tridiagonal(b, c[1:-1], b)
                assert gamma[0] >= 1 and gamma[-1] >= 1
                assert min(u) > 0 and max(u) <= 20*l*n
                assert dot(gamma, u) == sum(b) <= 4*l*n
                for j in range(1, n):
                    flux = c[j]*(u[j-1]-u[j])
                    assert flux == sum(b[:j])-dot(gamma[:j], u[:j])
                    assert abs(flux) <= 4*l*n
                count += 1
    return count


def plateau():
    # One label and one run as in M3. Uniformly translating the run
    # changes the single-site overlap into the overlap with the time average.
    l, k = 8, 2
    amplitude, other = F(-1, 3), F(4, 5)
    r = [1-F(1, l)]*(k-1) + [F(0)] + [F(1, 3)]*(l-k-1) + [F(0)]
    xs = list(product((-1, 1), repeat=l))
    weights = []
    for x in xs:
        weight = F(1, 2**l)
        for i in range(l):
            weight *= 1+r[i]*x[i]*x[(i+1) % l]
        weights.append(weight)
    assert sum(weights) == 1
    z = [amplitude*sum(x[:k])/l for x in xs]
    norm = sum(p*u*u for p, u in zip(weights, z))
    single = []
    for i in range(l):
        a = amplitude if i < k else other
        single.append(sum(p*u*a*x[i] for p, u, x in zip(weights, z, xs)))
    assert sum(single)/l == norm >= amplitude**2*k*k/(2*l*l)
    assert all(v == 0 for v in single[k:])
    energy = F(0)
    for i in range(l):
        bit = 1 << (l-1-i)
        for j, p in enumerate(weights):
            q = weights[j ^ bit]
            energy += p*((z[j]-z[j ^ bit])*q/(p+q))**2
    assert 0 < energy <= amplitude**2*k*4/l**3
    return norm, energy


def model_values():
    # Even two-by-two block on a label direction with eigenvalue u of tau(I-P).
    count = 0
    for N in (2, 7, 30, 113):
        tau = (1+log(N))**3
        h = 1/(8*10**6)
        # For R_U = [[1+u,-1],[-1,1]], (R_U^2)_AA - (1+u)^2 is 1.
        for u in (F(0), F(7, 3)):
            row = (1+u, -1)
            assert dot(row, row)-(1+u)**2 == 1

        def aa_minus_one(u):
            theta = 2/(hypot(u, 2)+u)
            return (theta**2*expm1(-h*(1-theta)) +
                    expm1(-h*(1+u+theta)))/(1+theta**2)

        v, w = aa_minus_one(0), aa_minus_one(tau)
        for same in (0, 1):
            M = same*(1+w)+(v-w)/N
            No = exp(-2*h)*(same*exp(-h*tau)-expm1(-h*tau)/N)
            assert 0.5*h < 1-No/M < 2*h
            count += 1

    # Logarithmic coordinates avoid constructing huge matrices or exp(logN).
    t, constant = 1/16, log(2)/5120
    for logN in (10**6, 10**8, 10**10):
        delta = min(1/32, constant*t/(2*logN))
        tau = (1+logN)**3
        assert tau*delta > 2*logN
        assert constant*t/delta >= (2-1e-14)*logN
        assert logN-3*log(tau) > logN/2
    return count


if __name__ == '__main__':
    print("cyclic_wall_cases", wall_counts())
    print("real_observations_and_one_dual_pair", observation_checks())
    print("spin_states_telescope_steps", *spin_ring())
    print("absorbing_walks", absorption())
    print("plateau_norm_squared_energy", *plateau())
    print("floating_transfer_ratios", model_values())
    print("physical-fixed112 checks passed")
