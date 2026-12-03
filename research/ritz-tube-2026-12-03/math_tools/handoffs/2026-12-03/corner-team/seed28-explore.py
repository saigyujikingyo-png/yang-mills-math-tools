"""Exact finite algebra for seed28-explore.md. Standard library, no writes."""
from fractions import Fraction as Q
from math import factorial as fac


def add(a, b):
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
            for i in range(max(len(a), len(b)))]


def mul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i+j] += x*y
    return r


def scale(c, a):
    return [c*x for x in a]


def value(a, z):
    x = 0
    for v in reversed(a):
        x = x*z+v
    return x


def cheb(n, second=False):
    a, b = [1], [0, 2 if second else 1]
    for _ in range(n):
        a, b = b, add([0]+scale(2, b), scale(-1, a))
    return a


def parameters(m, B):
    c = Q(1, 2 if m == 1 else 88)
    D = Q(1) if m == 1 else 1+Q(3**12, 44)
    cap = D*(1+Q(m, 2))**m/(c*5**m*fac(m))+Q(1, 5**(2*m))
    if m == 12:
        cap += 44*(Q(1, 5**11)+Q(1, 5**13))
    assert cap < 1
    u = 5*Q(5*B, 2)**4
    M = 0
    while 16*u**(M+1) > fac(M+1)**3 or 2*u > (M+2)**3:
        M += 1
    assert sum(u**i/fac(i)**3 for i in range(M+1, M+2*m+1)) <= Q(1, 8)
    A = (1+M+m)**m*sum(5**k*fac(k)*3**(k+m) for k in range(M+1))/c
    C = 2**m*fac(m)
    J = 4*B-2
    while (2+3**B*D*C*3**(2*B))*A*2*C*(2*B)**(J+1)*16*3**B > fac(J+1):
        J += 1
    if B == 3:
        assert (M, J, M+m+J) == ((66, 174, 241) if m == 1 else (66, 211, 289))
    # Symbol-free test of the triangular inversion, using a legal extremal
    # multiplier magnitude with alternating signs, not Wilson samples.
    out = [Q(0)]*(M+2*m+1)
    for k in range(M+1):
        j = k+m
        f = (-1)**k*D*(1+Q(j, 2))**m
        row = {k: c, k+2*m: c, j: -f}
        if m == 12:
            row.update({k+11: Q(1, 2), k+13: Q(1, 2)})
        uk = (int(k == 0)-out[k])/c
        assert abs(uk) <= 5**k*fac(k)/c
        for i, t in row.items():
            out[i] += uk*t
    assert out[:M+1] == [1]+[0]*M
    assert all(abs(a) <= 5**i*fac(i) for i, a in enumerate(out))
    for j in range(m, m+9):
        for t in sorted({m, 1}):
            assert scale(2, mul(cheb(t), cheb(j, True))) == add(
                cheb(j-t, True), cheb(j+t, True))
    return m, B, M, J, M+m+J, str(cap)


def filters():
    p, t = [1], [1, -2]
    for n in range(1, 26):
        assert t[0] == 1
        q = scale(Q(-1, 2*n*n), t[1:])
        d = mul(q, [1, -1])
        assert q[0] == d[0] == 1 and value(d, 1) == 0
        # A 2x2 Gram measure on (0,1] with signed cross entries.
        a = b = cross = 0
        for i in range(1, 68):
            z = Q(i, 67)
            w = 1/z-z
            assert 0 <= z*value(q, z) <= Q(1, n*n)
            assert 0 <= value(d, z) <= w/(n*n)
            x, y = 3*i-100, (-1)**i*(i+1)
            a += w*x*x
            b += w*y*y
            cross += x*y*value(d, z)
        assert n**4*cross**2 <= a*b
        p, t = t, add(mul([2, -4], t), scale(-1, p))
    return 25*67


def residuals():
    nodes = [(Q(i, 18), Q(i*i+1, 5000)) for i in range(1, 18)]

    def ip(p, q, power=0):
        return sum(w*s**power*value(p, s)*value(q, s) for s, w in nodes)

    basis = [[1]]
    for d in range(1, 14):
        p = [0]*d+[1]
        for q in basis:
            p = add(p, scale(-ip(p, q)/ip(q, q), q))
        assert (-1)**d*p[0] > 0 and all(ip(p, q) == 0 for q in basis)
        assert ip(p, p, -1) == p[0]*ip(p, [1], -1)
        assert 0 < ip(p, p) <= ip(p, p, -1) <= p[0]**2*ip([1], [1], -1)
        basis.append(p)
    return len(basis)-1


def geometry():
    count = 0
    for l in (2, 3, 7):
        for x in range(-8, 9):
            pair = {(0, x, 0), (0, x, l)}
            for j in range(5):
                for y in range(-8, 9):
                    target = (j, y, 0)
                    assert (target in pair) == (j == 0 and y == x)
                    other = {(0, y, 0), (0, y, l)}
                    assert bool(pair & other) == (x == y)
                    # Same-oriented z edges in a common transverse plaquette.
                    adj = lambda a, b: (a[2] == b[2] and
                                        abs(a[0]-b[0])+abs(a[1]-b[1]) <= 1)
                    assert any(adj(a, b) for a in pair for b in other) == (abs(x-y) <= 1)
                    count += 1
    return count


if __name__ == '__main__':
    for B in (2, 3, 4):
        for m in (1, 12):
            print('m,B*,M,J,degree,recursion cap', parameters(m, B))
    print('filter nodes', filters(), 'residual orders', residuals(), 'geometry', geometry())
