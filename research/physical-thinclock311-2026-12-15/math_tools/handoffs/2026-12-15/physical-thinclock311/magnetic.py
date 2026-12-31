"""Exact exponent, repeated-edge, and time-sum checks for Magnetic.md."""
from fractions import Fraction as F
from itertools import product

half = F(1, 2)


def powers(nu):
    w = (nu - F(1, 34)) / 8
    zeta = w / 20
    a = F(3, 25)
    s = half - 4*nu + 3*w
    r = (nu+2*s)/3+w
    e = -half + zeta
    k = e + (r-nu)/2
    d = -half + (r-nu)/2 + 6*zeta
    eps = -half
    q = a - nu
    t = -2*a + q/2
    mu = max(-2*nu, eps+2*a, eps+3*nu/2, eps+q+nu)
    assert nu < a < r <= F(9, 34) and r < s
    assert 2*t-a-eps == half-4*a-nu
    assert -s-4*nu-eps == -3*w
    assert q+a-s == 2*a-nu-s
    assert r+d == -4*nu+9*w/2+6*zeta
    assert s+d == F(1, 6)-17*nu/3+9*w/2+6*zeta
    assert s+k == s+d-5*zeta
    assert nu+2*s-3*r == -3*w
    assert -1+nu+3*r == -6*nu+9*w
    assert 2*d+4*r-1 == -2+5*r-nu+12*zeta
    data = {
        'C1,C3': [nu-a, a-r, r-F(9, 34), r-s, 4*nu-1, 2*nu-2],
        'S4': [r+k, k-d, r+d, 2*r-1, r-half],
        'S11,C4': [r-nu-1, nu+3*r-1, 2*d+4*r-1, nu+3*r-2*nu-2],
        'C5': [nu+2*s-3*r, s+d, s+k],
        'E7': [eps+a-t, eps+2*a-t, eps-t],
        'E9,E14': [-nu, -2*nu],
        'E19': [mu, nu-F(1, 7)],
        'E20': [t, eps+2*a, 2*eps+4*a, eps-nu, q+a-s],
        'E21': [a+t, eps+3*a, 2*eps+5*a, eps+a, eps+a-nu,
                mu, a-s, eps+q+a, eps+q+2*a],
        'E22': [-3*nu],
        'E23': [eps+3*a, -2*nu, a-s, eps+a, -s-4*nu-eps],
        'E24': [t+a, t+eps+3*a, t-a, t-a-nu, q-a, q-s-4*a-eps],
        'E25': [a-5*nu, a+eps],
        'T15': [2*t-a-eps, -s-4*nu-eps, q+a-s],
    }
    for tag, values in data.items():
        target = w if tag.startswith('E') or tag == 'T15' else zeta
        assert max(values) <= -target, (tag, nu, w, values)
    return sum(map(len, data.values()))


def multiplicity(t, m, axis):
    """Count all x,y edge tags in a box that their own tree path could read."""
    width = 2*t+1
    lengths = [width+2]*4
    lengths[axis] = m
    total = 0
    # The two spectator coordinates must be zero modulo their periods.
    for x, y in product(range(-t, t+1), repeat=2):
        for direction, value in enumerate((x, y)):
            if direction == 0 and y % lengths[1]:
                continue
            reads = sum((u-value) % lengths[direction] == 0
                        for u in range(min(0, value), max(0, value)))
            total += reads*(2*(t//lengths[2])+1)*(2*(t//lengths[3])+1)
    assert total <= 2*width**2*(1+2*F(t,m))
    return total


def timesum(t, m):
    total = sum(1+(1+F(t,m))/(1+abs(x))**2 for x in range(-t,t+1))
    assert total <= 10*t
    return total


if __name__ == '__main__':
    count = powers(F(1, 34))
    assert count == powers(F(3, 64))
    points = list(product((2,3,5,9,13,19), (1,2,4,8,16,32,64)))
    edges = sum(multiplicity(t,m,j) for m,t in points for j in (1,2,3))
    for m,t in points:
        timesum(t,m)
    print('power margins at both endpoints',count,'cases',3*len(points),
          'tree edge reads',edges,'time sums',len(points))
