"""ETD52 LS. Finite algebra checks only, no asymptotic or continuum certification."""
from fractions import Fraction as Q
from math import exp, log, sqrt
import random


def cap():
    r = Q(13, 20)
    assert r > Q(200, 399)
    assert 1 - r*r > Q(75, 100)**2
    a = Q(399, 100) + Q(75, 100) - Q(2, 100) - 1
    assert (a - Q(37, 10)) * 250 > (1+r*r) / (1-r*r)**2
    assert 1/(Q(37, 10) * (1-r*r)) < Q(47, 100)
    for m in range(2, 26):
        # Worst endpoint forcing with recurrence v_i = c(v_{i-1} + v_{i+1}).
        c = Q(47, 100)
        u, v = 0, 1
        for _ in range(m):
            u, v = v, v/c-u
        assert 0 < 2/v < 2*(2*c)**m
    return 24


def masks():
    # Check disjoint witnesses with both odd and even periods.
    count = 0
    for side in range(4, 10):
        m = 3
        k = 2
        t = k*(m+1)
        for j in (4*t+2, 4*t+4):
            used = set()
            for b in (0, j//2):
                for sign in (-1, 1):
                    for s in range(k):
                        times = [(b+sign*(s*(m+1)+i)) % j for i in range(1, m+1)]
                        for y in range(0, side-1, 2):
                            for z in range(0, side-1, 2):
                                # One x-coordinate suffices as all are disjoint.
                                f = [(v, 1, (y-h) % side, z) for v in times for h in (0, 1)]
                                f += [(v, 2, y, (z-h) % side) for v in times for h in (0, 1)]
                                f += [(v, 3, y, z) for v in (times[:-1] if sign==1 else times[1:])]
                                assert len(f)==len(set(f))==5*m-1 and used.isdisjoint(f)
                                used.update(f)
            count += 1
    return count


def affinity():
    # A finite latent-endpoint mixture. Each observation has its own d(A).
    rng = random.Random(2371)
    n = 5
    count = 0
    for _ in range(40):
        w = [[rng.uniform(.01, 1.)**4 for _ in range(n)] for _ in range(n)]
        s = sum(map(sum, w))
        P = [[(w[i][j]+w[j][i])/(2*s) for j in range(n)] for i in range(n)]
        p = list(map(sum, P))
        u = [rng.uniform(.01, .45) for _ in range(n)]
        d = [log((1-v)/v) for v in u]
        # Two coincident binary endpoints with probability 1/2 each.
        # At either center, flip that endpoint independently with prob. u_i.
        H, full, lower = 0., 0., 0.
        for i in range(n):
            for j in range(n):
                mu = sqrt(P[i][j]*p[i]*p[j])
                H += mu
                s0 = u[i]*u[j]+(1-u[i])*(1-u[j])
                full += mu*(sqrt(s0/2)+sqrt((1-s0)/2))
                lower += mu*exp(-(d[i]+d[j])/2)
        assert 0 < lower <= full+1e-12 <= H+2e-12
        for power in (1, 2, 8, 17):
            moment = sum(pi*exp(power*di) for pi, di in zip(p, d))
            assert (power+1)*log(H) <= power*log(full)+log(moment)+1e-12
            count += 1
    return count


if __name__ == '__main__':
    print('LS PASS: cap recurrence =', cap(), 'masks =', masks(), 'affinity =', affinity())
