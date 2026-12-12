"""Offline checks for FISHER, DOUBLE and SUBSET. Only Python's standard library."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import comb, exp, fsum, log, log1p, sqrt


def near(x, y, tol=2e-11):
    if abs(x - y) > tol * max(1, abs(x), abs(y)):
        raise AssertionError((x, y, tol))


R, T, S, B, H = 64, 2, 3, 4, 22
states = range(4)
pairs = list(product(states, repeat=2))
triples = list(product(states, repeat=3))
energies = (0.0, 0.039, 0.26, 0.039 + 0.26)
mean = fsum(e * exp(-R*e) for e in energies) / fsum(exp(-R*e) for e in energies)
z_star = fsum(exp((mean-e)*R) for e in energies)


def z(u, order=0):
    return fsum((mean-e)**order * exp((mean-e)*(R+u)) for e in energies) / z_star


def one_basis(prob, k, state):
    return ((sqrt(prob), sqrt(1-prob)),
            (-sqrt(1-prob), sqrt(prob)))[k][state]


basis = [[one_basis(0.36, k % 2, x % 2) * one_basis(0.77, k // 2, x // 2)
          for x in states] for k in states]


def matrix(entry):
    return tuple(tuple(entry(x, y) for y in states) for x in states)


def times(A, B):
    return matrix(lambda i, j: fsum(A[i][k]*B[k][j] for k in states))


@lru_cache(None)
def C(l, order=0):
    w = [(mean-e)**order * exp((mean-e)*l) for e in energies]
    return matrix(lambda x, y: fsum(w[k]*basis[k][x]*basis[k][y] for k in states))


def check_model(a, sigma):
    @lru_cache(None)
    def W(l, order=0):
        X, Y = C(l, order), C(l+sigma, order)
        return matrix(lambda x, y: (X[x][y] + Y[x][y]) / 2)

    @lru_cache(None)
    def f(l):
        X, Y, U = C(l), C(l+sigma), W(l)
        return matrix(lambda x, y: (Y[x][y]-X[x][y])/(sigma*U[x][y]))

    N = (z(-sigma) + 2 + z(sigma)) / 4
    Z = N*z_star
    V = (z(sigma, 1) - z(-sigma, 1))/(2*sigma*N)
    baseline = (z(sigma) - 2 + z(-sigma))/(sigma*sigma*N)

    @lru_cache(None)
    def p(l):
        c = R-sigma-l
        return matrix(lambda x, y: W(l)[x][y]*W(c)[x][y]/Z)

    def quadratic(l):
        return fsum(p(l)[x][y]*f(l)[x][y]**2 for x, y in pairs)

    D, err, inverse, cumulative = 0., 0., 0., 0.
    for i in range(round(1/a)):
        l, c = S+i*a, R-sigma-S-i*a
        omega = {(x, y, u): W(l)[x][y]*C(a)[y][u]*W(c-a)[u][x]/Z
                 for x, y, u in triples}
        for x, y in pairs:
            near(fsum(omega[x, y, u] for u in states), p(l)[x][y])
            near(fsum(omega[x, u, y] for u in states), p(l+a)[x][y])
            near(fsum(omega[x, u, y]*f(l)[x][u] for u in states),
                 p(l+a)[x][y]*f(l+a)[x][y])
        drop = quadratic(l)-quadratic(l+a)
        if drop < 0:
            raise AssertionError("projection lost monotonicity")
        near(drop, fsum(w*(f(l)[x][y]-f(l+a)[x][u])**2
                        for (x, y, u), w in omega.items()))
        h2 = fsum((sqrt(w)-sqrt(omega[x, u, y]))**2
                  for (x, y, u), w in omega.items())
        D += h2
        score_step = fsum(f(l)[x][y]*(p(l+a)[x][y]-p(l)[x][y])
                          for x, y in pairs)
        score_flow = fsum(w*(f(l)[x][u]-f(l)[x][y])
                          for (x, y, u), w in omega.items())
        near(score_step, score_flow)
        same = fsum(p(l+a)[x][y]*(f(l+a)[x][y]-f(l)[x][y])**2 for x, y in pairs)
        if abs(score_step) > sqrt(h2)*(sqrt(drop)+sqrt(same))+2e-13:
            raise AssertionError("F13")
        miss = abs(score_step/a - (quadratic(l)-V))
        err = max(err, miss)
        exact_long = fsum(W(l)[x][y]*f(l)[x][y]*W(c, 1)[y][x]/Z for x, y in pairs)
        near(exact_long, V)
        if quadratic(l) <= V:
            raise AssertionError("inverse test requires positive excess")
        inverse += drop/(quadratic(l)-V)**2
        cumulative += sqrt(h2)*(sqrt(drop)+sqrt(same))/(quadratic(l)-V)
    if inverse > 1/(quadratic(B)-V)-1/(quadratic(S)-V)+2e-10:
        raise AssertionError("F14")
    if cumulative < 1 - err/(quadratic(B)-V) - 1e-12:
        raise AssertionError("inverse lower bound")
    J = log(z(T-R))+log(z(R-T))
    if D > J/2 or quadratic(B)-V > D + err:
        raise AssertionError("F4 or F15 test")

    # Local readout u(x); D has copies based at times -2H, -H, 0.
    u = (1.0, -0.3, -0.75, 0.9)
    d = R-sigma-2*H-2-B
    if d < B:
        raise AssertionError("negative long band")
    offset = (0, 1, 1+B, H+1, H+1+B, 2*H+1, 2*H+1+B, 2*H+2+B)
    gaps = [C(y-x) for x, y in zip(offset, offset[1:])] + [C(d+sigma)]
    mixed = list(gaps)
    mixed[5], mixed[7] = W(B), W(d)
    shifted = list(gaps)
    shifted[5], shifted[7] = C(B+sigma), C(d)

    def trace(kernels, copies=(), tb=0, td=0):
        monomial = [0] * 8
        for j in copies:
            monomial[1+2*j] += 1
            monomial[2+2*j] += 1
        acc = matrix(lambda x, y: float(x == y))
        for i, kernel in enumerate(kernels):
            def entry(x, y):
                factors = ((f(B)[x][y]**tb if i == 5 else 1.) *
                           (f(d)[x][y]**td if i == 7 else 1.))
                return kernel[x][y]*u[x]**monomial[i]*factors
            acc = times(acc, matrix(entry))
        return fsum(acc[x][x] for x in states)

    near(trace(mixed), Z)
    near(trace(gaps), z_star)
    near(trace(shifted), z_star)
    near(trace(mixed, tb=1, td=1)/Z, baseline)
    near(trace(mixed, tb=2)/Z, quadratic(B))
    near(trace(mixed, td=2)/Z, quadratic(d))
    near(trace(mixed, tb=1), trace(mixed, td=1))
    cost = quadratic(B)+quadratic(d)-2*baseline
    if cost > 2*(quadratic(B)-V)+2*abs(baseline-V)+1e-12:
        raise AssertionError("F16")

    terms = list(enumerate((1., -2., 1.)))

    def average(kernels):
        return fsum(w*trace(kernels, [j]) for j, w in terms)/z_star

    def second(kernels, normalizer):
        return fsum(w*v*trace(kernels, [i, j])
                    for i, w in terms for j, v in terms) / normalizer

    near(average(gaps), 0)
    derivative = (average(shifted)-average(gaps))/(sigma*N)
    brute_score = fsum(w*(trace(mixed, [j], tb=1)-trace(mixed, [j], td=1))
                       for j, w in terms)/Z
    near(derivative, brute_score)
    near(derivative, (trace(shifted, [2])-trace(gaps, [2]))/(sigma*Z))
    ms = second(mixed, Z)
    delta = abs(ms-second(gaps, z_star))
    if derivative**2 > ms*cost+1e-12:
        raise AssertionError("D4")
    return D, quadratic(B)-V, cost, err, delta, derivative


def check_subsets():
    # Exact four-point law compared with the common-label submeasure.
    k, d = 2, 6
    objects = list(combinations(range(d), k))
    count = comb(d, k)
    overlap = {(x, y): len(set(x).intersection(y)) for x in objects for y in objects}
    lam = Fraction(d-k, d-1)
    lengths = (1, 2, 2, 3)
    N = sum(lengths)
    weights = {j: {m: (lam**(j-1)*Fraction(d*m, k*count) +
                        ((k+1)**j-k*lam**(j-1))/count) for m in range(k+1)}
               for j in set(lengths)}
    total = 0
    kept = 0
    for v in product(objects, repeat=4):
        mass = 1
        for i, j in enumerate(lengths):
            mass *= weights[j][overlap[v[i], v[(i+1) % 4]]]
        common = len(set(v[0]).intersection(*v[1:]))
        sub = lam**(N-4)*Fraction(d, k*count)**4*common
        if mass < sub:
            raise AssertionError("invalid subset submeasure")
        total += mass
        kept += sub
    if total != (k+1)**N + (d-1)*lam**N or kept != d*lam**(N-4):
        raise AssertionError("subset weights")
    for j in (6, 10, 20, 40):
        d = 3**(8*j)
        q = Fraction(3*(d-1), d-2)
        rho = q**j / (d-1)
        r = q**(j//2)
        lhs = (1+rho/r)*(1+rho*r)/(1+rho)**2 - 1
        rhs = rho*r*(1-1/r)**2/(1+rho)**2
        if lhs != rhs:
            raise AssertionError("S2")
        print("subset", j, "N*rho/J", format(j*float(rho)/log1p(float(rhs)), ".8g"))


def main():
    print("a sigma H2 excess cost F12_error D3_error D2_signal")
    previous = None
    for j in range(2, 5):
        sigma, a = 2.**(-j), 2.**(-3*j)
        result = check_model(a, sigma)
        print(" ".join(format(x, ".9g") for x in (a, sigma, *result)))
        if previous is not None and (result[3] > .65*previous[3] or
                                     result[4] > .65*previous[4]):
            raise AssertionError("refinement checks")
        previous = result
    check_subsets()
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
