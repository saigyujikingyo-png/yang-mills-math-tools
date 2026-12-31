"""Finite checks for Shape.md, using exact rational arithmetic."""
from fractions import Fraction as F
from itertools import product

half = F(1, 2)


def powers(nu):
    w = (nu - F(1, 22)) / 8
    zeta = w / 20
    a = F(3,25)
    p = F(5,22)
    s = half - 4*nu + 3*w
    r = s + w
    span = r + w
    e = -half + zeta
    k = e + r - (nu+p)/2
    d = -half + r - (nu+p)/2 + 6*zeta
    eps = -half
    q = a - nu
    t = -2*a + q/2
    mu = max(-2*nu, eps+2*a, eps+3*nu/2, eps+q+nu)
    assert q > 0 and a < s and s <= r <= span
    assert 2*t-a-eps == half-4*a-nu
    assert -s-4*nu-eps == -3*w
    assert q+a-s == 2*a-nu-s
    assert r+d == -60*w+6*zeta
    assert span+s+e-(nu+p)/2 == -60*w+zeta
    assert -1+nu+3*r == -76*w
    if nu==F(3,50):
        assert -1+a+3*r<0
    assert r>p+nu/2
    data = {
        'A1,A2': [a-p,p+nu/2-r,e+r+(p-nu)/2,r-nu-2*p],
        'S3,S4': [r+k, k-d, r+d, 3*r-1, a-s, nu-r, r-1],
        'S11': [3*r-1, nu+3*r-1, 2*d+4*r-1, 3*r/2-half],
        'S12': [4*r-1-s, 4*r-2*s-2],
        'S14': [s+d, span+s+e-(nu+p)/2, s-r, s-span, a-1, s-1, span-1],
        'E7': [eps+a-t, eps+2*a-t, eps-t],
        'E9,E14': [a-3*nu, -2*nu],
        'E19': [mu, nu-F(1, 7)],
        'E20': [t, eps+2*a, 2*eps+4*a, eps+2*a-3*nu, q+a-s],
        'E21': [a+t, eps+3*a, 2*eps+5*a, eps+a, eps+3*a-3*nu,
                q+mu, q+a-s, eps+q+a, eps+q+2*a],
        'E22': [-3*nu],
        'E23': [eps+3*a, a-3*nu, a-s, eps+a, -s-4*nu-eps],
        'E24': [t+a, t+eps+3*a, t-a, t+a-3*nu, q-a, q-s-4*a-eps],
        'E25': [a-5*nu, a+eps],
        'T15': [2*t-a-eps, -s-4*nu-eps, q+a-s],
    }
    for tag, values in data.items():
        target = w if tag.startswith('E') or tag == 'T15' else zeta
        assert max(values) <= -target, (tag, nu, w, values)
    return sum(map(len, data.values()))



if __name__=='__main__':
    count=powers(F(1,22))
    assert count==powers(F(3,50))
    print('power margins at both endpoints',count,'capped column bound checked separately')
