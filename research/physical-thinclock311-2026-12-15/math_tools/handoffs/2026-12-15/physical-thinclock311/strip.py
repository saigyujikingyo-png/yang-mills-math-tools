"""Finite checks for Strip.md, using exact rational arithmetic."""
from fractions import Fraction as F
from itertools import product

half = F(1, 2)


def powers(nu):
    w = (nu - F(1, 17)) / 8
    zeta = w / 20
    a = F(1, 4) - 3*nu/2 + w
    s = half - 4*nu + 3*w
    r = s + w
    span = r + w
    e = -half + zeta
    k = e + r - nu/2
    d = -half + r - nu/2 + 6*zeta
    eps = -half
    q = a - nu
    t = -2*a + 3*q/2
    mu = max(-2*nu, eps+2*a, eps+3*nu/2, eps+q+nu)
    assert q > 0 and a < s and s <= r <= span
    assert 2*t-a-eps == -2*w
    assert -s-4*nu-eps == -3*w
    assert q+a-s == -w
    assert r+d == -60*w+6*zeta
    assert span+s+e-nu/2 == -60*w+zeta
    if w == 0:
        assert eps+2*a-t == a+t == -F(1, 136)
        assert r == s == F(9, 34)
        assert e+2*r > 0
    data = {
        'S3,S4': [r+k, k-d, r+d, 3*r-1, a-s, nu-r, r-1],
        'S11': [3*r-1, a+3*r-1, 2*d+5*r-1, 3*r/2-half],
        'S12': [4*r-1-s, 4*r-2*s-2],
        'S14': [s+d, span+s+e-nu/2, s-r, s-span, a-1, s-1, span-1],
        'E7': [eps+a-t, eps+2*a-t, eps-t],
        'E9,E14': [a-3*nu, -2*nu],
        'E19': [mu, nu-F(1, 7)],
        'E20': [t, eps+2*a, 2*eps+4*a, eps+2*a-3*nu, q+a-s],
        'E21': [a+t, eps+3*a, 2*eps+5*a, eps+a, eps+3*a-3*nu,
                q+mu, q+a-s, eps+q+a, eps+q+2*a],
        'E22': [-3*nu],
        'E23': [eps+3*a, a-3*nu, a-s, eps+a, -s-4*nu-eps],
        'E24': [t+a, t+eps+3*a, t-a, t+a-3*nu, q-a, 3*q-s-4*a-eps],
        'E25': [a-5*nu, a+eps],
        'T15': [2*t-a-eps, -s-4*nu-eps, q+a-s],
    }
    for tag, values in data.items():
        target = w if tag.startswith('E') or tag == 'T15' else zeta
        assert max(values) <= -target, (tag, nu, w, values)
    return sum(map(len, data.values()))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    i, j, k = b
    return y*k-z*j, z*i-x*k, x*j-y*i


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def square_terms():
    count=0
    for n, m in product(range(3, 13), repeat=2):
        def c(x, y, axis):
            return (x*axis+y, x*y+axis, x+axis*y*y)
        def f(x, y, axis):
            if not (0<x<n-1 and 0<y<m-1):
                return (0, 0, 0)
            return (x*y*axis-x, y*y+2*x+axis, x*x-y*axis)
        def p(x, y):
            a, b = f(x,y,0), f(x+1,y,1)
            d, e = f(x,y,1), f(x,y+1,0)
            return tuple(2*u for u in sub(cross(a,b),cross(d,e)))
        lhs=rhs=0
        for x, y in product(range(n), range(m)):
            dc = sub(add(c(x,y,0), c(x+1,y,1)), add(c(x,y,1), c(x,y+1,0)))
            lhs += dot(dc,p(x,y))
            rhs += dot(c(x,y,0),sub(p(x,y),p(x,y-1)))
            rhs += dot(c(x,y,1),sub(p(x-1,y),p(x,y)))
        assert lhs == rhs
        count += 1
    return count


def clipped_inverse():
    # Delta has one root below 1/4. P is not a spectral basis.
    def dotvec(m, x):
        return tuple(dot(row, x) for row in m)
    def trans(m):
        return tuple(zip(*m))
    def mul(a, b):
        return trans(tuple(dotvec(a, col) for col in trans(b)))
    def rank(m):
        m = [list(row) for row in m]
        nr=0
        for i in range(len(m[0])):
            choices=[j for j in range(nr,len(m)) if m[j][i]]
            if not choices:
                continue
            p=choices[0]
            m[p], m[nr] = m[nr], m[p]
            row=[a/m[nr][i] for a in m[nr]]
            for j in range(nr+1,len(m)):
                m[j]=[a-b*m[j][i] for a,b in zip(m[j],row)]
            nr+=1
        return nr
    tests=0
    for q in [F(0), F(1,16), F(1,8)]:
        for a,b in [(F(3,5), F(4,5)), (F(5,13), F(12,13))]:
            P=((a,0,0),(b,0,0),(0,1,0),(0,0,1))
            diag=(q,F(1),F(2),F(4))
            A=tuple(tuple(d*x for x in row) for d,row in zip(diag,P))
            C=mul(trans(P), A)
            assert min(C[j][j] for j in range(3))>=F(1,4)
            L=tuple(tuple(x/max(d,F(1,4)) for x in row) for d,row in zip(diag,P))
            J=tuple(tuple(x/C[j][j] for j,x in enumerate(row)) for row in P)
            assert rank(tuple(sub(x,y) for x,y in zip(J,L)))<=2
            tests+=1
    return tests


if __name__=='__main__':
    n_checks=powers(F(1,17))
    assert n_checks==powers(F(7,100))
    print('power margins at both endpoints',n_checks)
    print('plaquette summations',square_terms(),'compressed inverses',clipped_inverse())
