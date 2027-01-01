"""CH. Small exact Gram determinants, plus floating mode checks. No simulation."""
from itertools import product
from math import asinh, exp, isclose, log, log1p, pi, sin, sqrt


def det(a):
    # Bareiss on positive definite integer matrices
    a = [row[:] for row in a]
    if not a:
        return 1
    previous = 1
    for i in range(len(a)-1):
        pivot = a[i][i]
        assert pivot > 0
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                q, r = divmod(a[j][k]*pivot-a[j][i]*a[i][k], previous)
                assert not r
                a[j][k] = q
        previous = pivot
    return a[-1][-1]


def gramdet(columns, rows):
    ix = {v: i for i, v in enumerate(columns)}
    h = [[0]*len(columns) for _ in columns]
    for row in rows:
        for i, x in row:
            for j, y in row:
                if i in ix and j in ix:
                    h[ix[i]][ix[j]] += x*y
    return det(h)


def shift(v, i):
    return tuple(a+int(i == j) for j, a in enumerate(v))


def check(shape, m, bad):
    vertices = list(product(*(range(r) for r in shape)))
    edges = [(v, i) for v in vertices for i in range(3) if v[i]+1 < shape[i]]
    rest = [(v, i) for v, i in edges if any(v[i+1:])]
    tau = gramdet(vertices[1:], [[(v, -1), (shift(v, i), 1)] for v, i in edges])
    good = [t for t in range(m) if t not in bad]
    steps = [t for t in good if (t+1) % m in good]
    # Column (t,v,3) represents one non-root time link.
    cols = ([(t,v,i) for t in good for v,i in rest] +
            [(t,v,3) for t in steps for v in vertices[1:]])
    rows = []
    for t in good:
        for v,i in edges:
            for k in range(i+1, 3):
                if v[k]+1 < shape[k]:
                    rows.append([((t,v,i),1), ((t,shift(v,i),k),1),
                                 ((t,shift(v,k),i),-1), ((t,v,k),-1)])
    for t in steps:
        for v,i in edges:
            rows.append([((t,v,i),-1), (((t+1)%m,v,i),1),
                         ((t,v,3),1), ((t,shift(v,i),3),-1)])
    lhs = gramdet(cols, rows) * tau**(len(good)-len(steps))
    rhs = 1
    dims = 0
    lambdas = {2:(0,2), 3:(0,1,3)}
    for k in product(*(lambdas[x] for x in shape)):
        mult = sum(x > 0 for x in k)-1
        if mult <= 0:
            continue
        dims += mult
        h = [[sum(k)*int(t == u) for u in good] for t in good]
        for t in steps:
            i,j = good.index(t),good.index((t+1)%m)
            h[i][i] += 1
            h[j][j] += 1
            h[i][j] -= 1
            h[j][i] -= 1
        rhs *= det(h)**mult
    assert dims == len(rest) and lhs == rhs, (shape,m,bad,tau,lhs,rhs)


def ell(x):
    r = exp(-x)
    return log1p(r)-log1p(-r)


def scaled_modes(width, j):
    lam = [4*sin(pi*k/(2*width))**2 for k in range(width)]
    z = 0.
    for a in range(width):
        for b in range(max(a,1),width):
            x = lam[a]+lam[b]
            for c in range(b,width):
                mult = 1 if a == c else 3 if a == b or b == c else 6
                z += mult*(2 if a else 1)*ell(j*2*asinh(sqrt(x+lam[c])/2))
    return 3*z*(j/width)**3


def tests():
    for shape in ((2,2,2),(2,2,3)):
        for mask in range(16):
            check(shape, 4, {k for k in range(4) if (mask >> k)&1})
        check(shape, 5, set())
    print("CH4 exact tree-gauge Gram and transverse determinants PASS (34 cases)")
    for lam in (.001, .5, 3., 12.):
        for j in (4, 11, 20):
            def circle(n):
                return sum(log(lam+4*sin(pi*p/n)**2) for p in range(n))
            expect = ell(j*2*asinh(sqrt(lam)/2))
            assert isclose(-circle(j)+.5*circle(2*j), expect, abs_tol=2e-12)
    print("CH5 period doubling PASS (12 modes)")
    for j in (4,8,12):
        # Increasing box relative to thermal length. Pure mode sum only.
        value = scaled_modes(j*j, j)
        print("CH2 Gaussian term j=%d R=%d ratio to pi^2/8 %.8f" %
              (j,j*j,value*8/pi**2))
        assert 0 < value < 8
    assert abs(value*8/pi**2-1) < .05


if __name__ == "__main__":
    tests()
