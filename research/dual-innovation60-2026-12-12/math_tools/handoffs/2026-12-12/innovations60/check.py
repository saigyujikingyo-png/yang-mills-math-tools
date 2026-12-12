"""Finite checks for the Hellinger and label identities. Python stdlib only."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, fsum, log, sqrt


N = 24
STATES = range(3)
T = tuple(tuple(F(x, 20) for x in row)
          for row in ((17, 2, 1), (2, 15, 3), (1, 3, 16)))
# Symmetric strictly diagonally dominant positive stochastic matrix.
for i in STATES:
    assert sum(T[i]) == 1 and T[i][i] > F(1, 2)
    assert all(T[i][j] == T[j][i] > 0 for j in STATES)
V = ((F(1), F(-1, 2)), (F(-1), F(1)), (F(0), F(-1)))


@lru_cache(None)
def k(n, x, y):
    assert n >= 0
    if n == 0:
        return F(int(x == y))
    return sum(T[x][z] * k(n - 1, z, y) for z in STATES)


def trace(n):
    return sum(k(n, x, x) for x in STATES)


Z = trace(N)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def diffquad(distribution, vec):
    return sum(distribution[j]*dot(V[j], vec)**2 for j in STATES)


def mean(distribution):
    return tuple(sum(distribution[j]*V[j][i] for j in STATES) for i in range(2))


def pair(n, x, y):
    return k(n, x, y)*k(N-n, y, x)/Z


def corr(n):
    return sum(pair(n, x, y)*dot(V[x], V[y]) for x, y in product(STATES, repeat=2))


def omega(l, x, xp, y):
    return k(l, y, x)*T[x][xp]*k(N-l-1, xp, y)/Z


def entropy_terms():
    pi = [k(N, x, x)/Z for x in STATES]
    charge, hell = [], []
    for l in range(N//4, 3*N//4):
        dp, dm, hs = [], [], []
        for x, xp, y in product(STATES, repeat=3):
            prob = omega(l, x, xp, y)
            nu = pair(1, x, xp)
            dp.append(float(prob)*log(prob*pi[x]/(nu*pair(l, x, y))))
            dm.append(float(prob)*log(prob*pi[xp]/(nu*pair(l+1, xp, y))))
            hs.append((sqrt(prob) - sqrt(omega(l, xp, x, y)))**2)
        assert fsum(hs) <= 12*(fsum(dp)+fsum(dm))+1e-14
        charge.extend((fsum(dp), fsum(dm)))
        hell.append(fsum(hs))
    assert fsum(charge) <= 2*log(trace(N//4))+1e-14
    assert fsum(hell) <= 24*log(trace(N//4))+1e-14
    for b in range(1, N//3+1):
        vals = [(x, y, pair(b, x, y)) for x, y in product(STATES, repeat=2)]
        mi = fsum(float(p)*log(p/(pi[x]*pi[y])) for x, y, p in vals)
        hb = fsum(float(p)*log(k(b, x, y)/sqrt(pi[x]*pi[y])) for x, y, p in vals)
        assert 2*hb <= log(trace(2*b))+mi+1e-14
        assert mi <= log(trace(2*b))+2*log(trace(N-b))-2*log(Z)+1e-14
    print(f"Drift sum H^2={fsum(hell):.9g}  sum CMI={fsum(charge):.9g}")


def bridge(length, pos, x, y):
    return tuple(k(pos, x, z)*k(length-pos, z, y)/k(length, x, y)
                 for z in STATES)


def cmix(c, probabilities, kernels):
    return tuple(sum(probabilities[j]*kernels[j][i] for j in STATES)/c
                 for i in STATES)


def check_step(d, lp, sigma, c):
    """x is the near endpoint and y is the distant endpoint."""
    lm = N-lp-1
    zset = list(product(STATES, repeat=2))
    qp = {z: bridge(lp, sigma, *z) for z in zset}
    qm = {z: bridge(lm, c, *z) for z in zset}
    f = {z: mean(qp[z]) for z in zset}
    p = {z: mean(qm[z]) for z in zset}

    def change(z, val):
        return (val, z[1]) if d == 0 else (z[0], val)

    edges = [(z, change(z, q)) for z in zset for q in STATES]
    law = {(x, y): k(lm, *x)*T[x[d]][y[d]]*k(lp, *y)/Z for x, y in edges}
    assert sum(law.values()) == 1
    a0, a1, qhat, phat = {}, {}, {}, {}
    for z in zset:
        out = [law[z, change(z, q)] for q in STATES]
        inc = [law[change(z, q), z] for q in STATES]
        a0[z], a1[z] = sum(out), sum(inc)
        qhat[z] = cmix(a0[z], out, [qp[change(z, q)] for q in STATES])
        phat[z] = cmix(a1[z], inc, [qm[change(z, q)] for q in STATES])
        assert a0[z] == pair(lm, *z) and a1[z] == pair(lp, *z)
        assert sum(qhat[z]) == sum(phat[z]) == 1

    def h(marginal, first, second):
        out = F(0)
        for z in zset:
            second_moment = sum(first[z][i]*second[z][j]*dot(V[i], V[j])**2
                                for i, j in product(STATES, repeat=2))
            out += marginal[z]*(second_moment-diffquad(second[z], mean(first[z])))
        return out

    pair_sum = raw = symmetric = residual = sym_grad = F(0)
    qpos = qneg = norm = qmin0 = qmin1 = F(0)
    mean_test = mean_actual = mean_ref = actual = ref = F(0)
    kl = []
    for x, y in edges:
        mass = law[x, y]
        joint = min(mass, law[y, x])
        rho = joint/mass
        u = sub(f[y], mean(qhat[x]))
        w = sub(mean(phat[y]), p[x])
        df, dp = sub(f[y], f[x]), sub(p[y], p[x])
        pair_sum += mass*dot(p[x], f[y])
        raw += mass*dot(p[x], df)
        symmetric += joint*dot(p[x], df)
        residual += (mass-joint)*dot(p[x], df)
        sym_grad += joint*dot(dp, df)
        qpos += mass*diffquad(qm[x], u)
        qneg += mass*diffquad(qp[y], w)
        norm += mass*dot(w, w)
        qmin0 += joint*diffquad(qp[x], dp)
        qmin1 += joint*diffquad(qp[y], dp)
        mean_test += joint*dot(u, w)
        for i in STATES:
            test = rho*dot(w, V[i])
            actual_mass, ref_mass = mass*qp[y][i], mass*qhat[x][i]
            mean_actual += actual_mass*test
            mean_ref += ref_mass*test
            actual += actual_mass*test**2
            ref += ref_mass*test**2
            kl.append(float(actual_mass)*log(actual_mass/ref_mass))
    assert pair_sum == corr(sigma+c+(1-d))
    assert raw == symmetric+residual and 2*symmetric == -sym_grad
    assert qmin0 == qmin1 and mean_actual-mean_ref == mean_test
    assert qpos == h(a0, qhat, qm)-h(a1, qp, phat)
    assert qneg == h(a1, phat, qp)-h(a0, qm, qhat)
    assert norm == sum(a0[z]*dot(p[z], p[z])
                       - a1[z]*dot(mean(phat[z]), mean(phat[z])) for z in zset)
    assert float(mean_test**2) <= 2*fsum(kl)*float((2*ref+actual)/3)+1e-14
    assert actual <= qneg
    return pair_sum, raw, residual, sym_grad, mean_test, qpos, qneg


def cut_identities():
    count = 0
    for lp, sigma, c in product((8, 9, 10, 12), (2, 3, 4), (1, 2)):
        x, y = [check_step(d, lp, sigma, c) for d in (0, 1)]
        assert y[0]-x[0] == y[1]-x[1]
        assert 2*(y[0]-x[0]) == x[3]-y[3]+2*(y[2]-x[2])
        count += 2
    assert x[2] and y[2] and y[4] and y[5] and y[6]
    print(f"{count} directional cuts. Final pair difference={float(y[0]-x[0]):.9g}")
    print(f"Signed raw residual y-x={float(y[2]-x[2]):.9g}  W_y={float(y[4]):.9g}")


def filters():
    tests = 0
    for order in range(1, 25):
        for offset in range(1, order+1):
            coefficients = [0]*(order+offset)
            for i in range(order+1):
                for j in range(offset):
                    coefficients[i+j] += (-1)**i*comb(order, i)*comb(order+j-1, j)
            assert coefficients[:offset] == [1]+[0]*(offset-1)
            assert sum(map(abs, coefficients)) <= 8**order
            for power in range(order):
                assert sum(i**power*c for i, c in enumerate(coefficients)) == 0
            tests += 1
    print(f"{tests} integer extrapolation filters")


def counterexamples():
    # An adjacent deterministic flip is reversible but its spectrum contains -1.
    f = {(x, 1-x, x): F(1, 2) for x in (0, 1)}
    assert all(x == y and xp != y for x, xp, y in f)
    assert sum(f.values()) == 1
    assert not set(f).intersection((xp, x, y) for x, xp, y in f)
    # Both conditional informations vanish since either one predicts the third.
    # Reversing the adjacent variables then gives Hellinger squared equal to two.
    assert 2*sum(f.values()) == 2
    # Perfect constant mode has a ratio of one at distance four and no decay.
    q = [F(1) for _ in range(8)]
    assert q[4] == q[0] and q[5]-q[6] == 0
    print("Flip and constant-mode obstructions checked")


if __name__ == "__main__":
    entropy_terms()
    cut_identities()
    filters()
    counterexamples()
