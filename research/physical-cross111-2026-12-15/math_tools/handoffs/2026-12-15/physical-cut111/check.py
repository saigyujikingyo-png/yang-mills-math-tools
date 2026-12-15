"""Read-only checks for C1--C16. Python standard library only."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
from math import factorial

S = range(3)
SIGN = (1, -1, 0)


def multiply(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in S)
                       for j in S) for i in S)


def insert(a, b):
    return tuple(tuple(sum(a[i][k] * SIGN[k] * b[k][j] for k in S)
                       for j in S) for i in S)


def scalar(a, b):
    return sum(a[i][j] * b[i][j] for i in S for j in S)


def powers(a, b, c, length):
    t = ((a, b, c), (b, a, c), (c, c, a + b - c))
    assert a > b > 0 and c > 0 and a + b > 2 * c
    mats = [tuple(tuple(int(i == j) for j in S) for i in S)]
    for _ in range(length):
        mats.append(multiply(mats[-1], t))
    return mats, a + b + c, a - b


def midpoint(a, b, c, d):
    length = 8 * d
    t, den, odd = powers(a, b, c, length)
    # All loop weights below have a common denominator den**length.
    trace = sum(t[length][x][x] for x in S)
    assert trace == den**length + odd**length + (a+b-2*c)**length
    corr = [sum(SIGN[i] * SIGN[j] * t[s][i][j] * t[length-s][i][j]
                for i in S for j in S) for s in range(length+1)]
    middle = insert(t[2*d], t[2*d])
    assert min(corr) == corr[4*d] == scalar(middle, middle)
    assert corr[4*d] >= 2 * odd**length
    # For s in the first semicircle, condition on both ends. The second
    # half has the same predictor and the full bridge weight cancels.
    for s in range(4*d+1):
        assert scalar(insert(t[s], t[4*d-s]), middle) == corr[s+2*d]
    for radius in {1, d, 2*d}:
        value = insert(t[radius], t[radius])
        one = sum(abs(value[i][j]) * t[length-2*radius][i][j]
                  for i in S for j in S)
        assert one <= 2 * odd**radius * den**(length-radius)
    return 4*d+1


def propagation():
    # l=32, w=1, p=1, r=a=3. E positions are -2,0,2,14,16,18.
    # Test the separated R_8 and also an overlapping input F_0.
    t, _, _ = powers(8, 1, 3, 32)
    j8 = insert(t[8], t[8])
    g = tuple(tuple(Q(j8[x][y], t[16][x][y]) for y in S) for x in S)
    pairs = tuple(product(S, repeat=2))
    triples = tuple(product(S, repeat=3))

    def bridge(a, b, x):
        return Q(t[1][a][x] * t[1][x][b], t[2][a][b])

    # Conditional law at the center after first giving the nearest two
    # odd walls and then the three even walls in the same neighborhood.
    kernel = {}
    for e in triples:
        a, b, c = e
        kernel[e] = tuple(sum(bridge(a, b, x) * bridge(b, c, y)
                              * bridge(x, y, u) for x, y in pairs)
                          for u in S)
        assert sum(kernel[e]) == 1

    # Integrate R_8 from positions 5,11 given 2,14. Its bridge cancels.
    j3 = insert(t[3], t[3])
    j6 = multiply(multiply(t[3], j3), t[3])
    assert j6 == insert(t[6], t[6])
    before = after = close_before = close_after = Q(0)
    for left, right in product(triples, repeat=2):
        a, b, c = left
        d, e, f = right
        bg = sum(kernel[left][x] * kernel[right][y] * g[x][y]
                 for x, y in pairs)
        outside = (t[2][a][b] * t[2][b][c] * t[2][d][e]
                   * t[2][e][f] * t[12][f][a])
        before += outside * j6[c][d] * g[b][e]
        after += outside * j6[c][d] * bg
        close_before += outside * t[12][c][d] * SIGN[b] * g[b][e]
        close_after += outside * t[12][c][d] * SIGN[b] * bg
    assert before == after == scalar(j8, j8) > 0
    assert close_before != close_after
    return len(triples)**2


def constants():
    # L=4 is a rational upper bound on log(16*sqrt(v*va)/q).
    d = 2**20
    m, b, length, a = d, 20, 8*d, d//256
    p, j = a//4, a
    r = 2*p+1
    q, v, va = Q(1, 16), Q(1, 8), Q(1, 4)
    eps = Q(4*(a+r)+2*j, length)
    assert r <= a and eps <= q/(16*v)
    n = p*p//4
    assert 2*n+1 >= 16*v*va/(q*q)
    exp_lower = sum(Q(4**k, factorial(k)) for k in range(12))
    assert exp_lower**2 * q*q >= 256*v*va
    cost = Q(b*m*m, 2*(2*n+1))
    eta, zeta = q/(8*va), q/(8*v)
    alpha = eta*q*q/(128*cost*v*v)
    cut = 64*cost*v*va/(q*q*zeta)
    assert 3*q/8 - eps*(v+3*q/8) >= q/4
    assert v*v*2*alpha*cost/eta <= (q/8)**2
    assert cost*v*va/(cut*zeta) <= (q/8)**2
    assert q*q/(64*v) > 0
    return n


def model():
    with localcontext() as context:
        context.prec = 140
        one = Decimal(1)
        last_overlap, last_v = Decimal(10), Decimal(0)
        for k in range(2, 7):
            n = Decimal(2)**(k**3)
            tau = n.ln()**(Decimal(4)/3)
            theta = 2/((tau*tau+4).sqrt()+tau)
            lo, hi = one-theta, one+tau+theta
            assert abs((one+tau-lo)*(one-lo)-1) < Decimal("1e-130")
            energies = ((0*one, 1), (2*one, 1), (one, 1),
                        (one+tau, 2*n-1), (lo, n-1), (hi, n-1))
            assert sum(m for _, m in energies) == 4*n
            k1 = sum(m*(-e).exp() for e, m in energies)
            k2 = sum(m*(-2*e).exp() for e, m in energies)
            rank = k1*k1/k2
            ys = [(k1/k2*(-e).exp(), m) for e, m in energies]
            price = sum(m*y*(1-y)**2 for y, m in ys)
            odd_fast = (2*n-1)*(-1-tau).exp()
            diag = ((1+(-2*one).exp())/(4*n) + (-one).exp()/(2*n)
                    + (1-1/n)/2*((theta**2*(-lo).exp()+(-hi).exp())
                                  / (1+theta**2) + (-1-tau).exp()))
            overlap = 1/(2*n*diag)
            v_lower = (2*(n-1)*theta**2/(1+theta**2)*(-lo).exp()
                       * (1/(-1-tau+lo)) * ((-1-tau+lo).exp()-1))
            assert abs(rank-n) < 30 and price < 30 and odd_fast < 1
            assert 0 < overlap < last_overlap and v_lower > last_v
            assert overlap < 100*tau**2/n and v_lower > n/(100*tau**3)
            # Nonzero odd entries on both classes. M_sign maps each
            # slow even index-difference vector entirely into fast odd
            # modes, with weights from the normalized pair (theta,1).
            gamma = one/2
            theta_o = 2*gamma**2/((tau*tau+4*gamma**2).sqrt()+tau)
            ratio = theta_o/gamma
            assert 0 < ratio < 1
            assert abs((tau+theta_o)*ratio-gamma) < Decimal("1e-130")
            full = Decimal(0)
            for sign in (-1, 1):
                weight = (theta+sign)**2/(2*(1+theta**2))
                delta = 1+tau-sign*gamma-lo
                full += 2*(n-1)*weight*(-lo).exp()*(1-(-delta).exp())/delta
            assert n/(10*tau) < full < 3*n/tau
            last_overlap, last_v = overlap, v_lower
            print(f"log2N={k**3:3} Q={price:.4f} I={overlap:.3E} "
                  f"V_lower={v_lower:.3E} V_full_pair={full:.3E}")
        assert last_overlap < Decimal("1e-50") and last_v > Decimal("1e50")


def main():
    tests = sum(midpoint(a, b, c, d)
                for a, b, c in ((8, 1, 3), (10, 2, 1), (7, 3, 4))
                for d in (1, 2, 4, 8))
    print("midpoint_entries", tests, "wall_states", propagation(),
          "comparison_steps", constants())
    model()
    print("Exact finite identities and decimal model checks passed.")


if __name__ == "__main__":
    main()
