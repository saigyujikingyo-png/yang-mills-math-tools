"""Offline checks for finite steps of the charge-pressure argument.

All comparisons use exact integers or fractions. This tests finite examples,
not the asymptotic uniform constants in the analytical proof.
"""
from fractions import Fraction as Q
from itertools import product


def zero(rows, cols):
    return [[0]*cols for _ in range(rows)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return list(map(list, zip(*a)))


def mul(a,b):
    c = zero(len(a),len(b[0]))
    for i,row in enumerate(a):
        for k,x in enumerate(row):
            if x:
                for j,y in enumerate(b[k]):
                    if y:
                        c[i][j] += x*y
    return c


def plus(a,b):
    return [[x+y for x,y in zip(v,w)] for v,w in zip(a,b)]


def shift(a,s):
    out = [row[:] for row in a]
    for i in range(len(out)):
        out[i][i] += s
    return out


def trace(a):
    return sum(row[i] for i,row in enumerate(a))


def power(a,n):
    r = eye(len(a))
    while n:
        if n%2:
            r = mul(r,a)
        a = mul(a,a)
        n //= 2
    return r


def det_spd(a):
    """Bareiss with positive leading minors and exact divisions."""
    a = [row[:] for row in a]
    prev = 1
    for k in range(len(a)-1):
        cur = a[k][k]
        assert cur>0
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                num = cur*a[i][j]-a[i][k]*a[k][j]
                assert num%prev == 0
                a[i][j] = num//prev
        prev = cur
    assert a[-1][-1]>0
    return a[-1][-1]


def determinant_test():
    # One color orthogonal to i in the adjoint of SU(2).
    # A link quaternion i acts by -1 on this color.
    points = list(product(range(3),repeat=3))
    index = {x:i for i,x in enumerate(points)}
    p = len(points)
    flat_det = {}
    count = 0
    for kind in ("identity","flat_seam","curved"):
        grad = zero(3*p,p)
        for i,x in enumerate(points):
            for a in range(3):
                y = list(x)
                y[a] = (y[a]+1)%3
                neg = a==0 and ((kind=="flat_seam" and x[a]==2)
                                or (kind=="curved" and i==0))
                grad[a*p+i][i] = -1
                grad[a*p+i][index[tuple(y)]] = -1 if neg else 1
        curl = zero(3*p,3*p)
        for f,(a,b) in enumerate(((0,1),(0,2),(1,2))):
            for i in range(p):
                for j in range(p):
                    curl[f*p+i][b*p+j] = grad[a*p+i][j]
                    curl[f*p+i][a*p+j] = -grad[b*p+i][j]
        lap = mul(transpose(grad),grad)
        cc = mul(transpose(curl),curl)
        hodge = plus(cc,mul(grad,transpose(grad)))
        defects = sum(x*x for row in mul(curl,grad) for x in row)
        assert (defects==0)==(kind!="curved")
        for s in (1,3):
            a = det_spd(shift(lap,s))
            b = det_spd(shift(cc,s))
            c = det_spd(shift(hodge,s))
            if kind=="identity":
                flat_det[s]=a
            assert a>=flat_det[s]
            if kind=="flat_seam":
                assert a>flat_det[s]
            assert b*a>=s**p*c
            if kind=="curved":
                assert b*a>s**p*c and c<a**3
            else:
                assert b==a**2*s**p and c==a**3
            count += 1
        print("transverse",kind,"squared curl-gradient defect",defects)
    assert count==6


def path_test():
    for q in range(3,21):
        path = zero(q,q)
        for j in range(q-1):
            path[j][j] += 1
            path[j+1][j+1] += 1
            path[j][j+1] -= 1
            path[j+1][j] -= 1
        # Raising the constant eigenvalue from 0 to q.
        ones = [[1]*q for _ in range(q)]
        assert det_spd(plus(path,ones))==q*q
        circle = [row[:] for row in path]
        circle[0][0] += 1
        circle[-1][-1] += 1
        circle[0][-1] -= 1
        circle[-1][0] -= 1
        assert det_spd(plus(circle,ones))==q**3
        for mass in (1,2,4,9):
            # a_j = z^j + z^-j where z+z^-1=2+mass.
            old,cur = 2,2+mass
            for _ in range(1,q):
                old,cur = cur,(2+mass)*cur-old
            assert det_spd(shift(circle,mass))==cur-2
    print("Neumann and periodic determinants",18,"lengths,",72,"mass tests")


def geometry_test():
    for L in ((4,5,6,3),(5,6,5,7),(7,5,6,5)):
        q,q2,q3,n = L
        points = list(product(*(range(j) for j in L)))
        def inside(x):
            return all(1<=x[j]<=L[j]-2 for j in range(3))
        def step(x,a):
            y = list(x)
            y[a] += 1
            if y[a]==L[a]:
                if a!=3:
                    return None
                y[a]=0
            return tuple(y)
        edges = {(x,a) for x in points for a in range(4) if step(x,a) is not None}
        tree = {e for e in edges if e[1]==0}
        live = {(x,a) for x,a in edges-tree if inside(x) and inside(step(x,a))}
        assert len(tree)==(q-1)*q2*q3*n
        assert len(live)==(q-2)*n*(3*(q2-2)*(q3-2)-(q2-2)-(q3-2))
        touches = {e:0 for e in live}
        for x in points:
            for a,b in ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3)):
                if step(x,a) is None or step(x,b) is None:
                    continue
                square = {(x,a),(x,b),(step(x,a),b),(step(x,b),a)}
                assert square<=edges
                for e in square & live:
                    touches[e] += 1
        assert set(touches.values())=={6}
        print("box",L,"forest",len(tree),"active",len(live))


def z2_test():
    # A spatial four-link cycle with its genuine magnetic plaquette.
    # On the two Gauss states, normalized kinetic weights are 1,tanh(beta)^4.
    for t in (Q(1,4),Q(1,3),Q(2,5)):
        # The s=2, eta=1/2 threshold excludes the degree-four cycle.
        assert 2*((1+t)/(1-t))**2 < 2**4
        g = [[1,t**3],[t**3,t**4]]
        # The projected principal block has nonzero eigenvalue 1.
        for n in range(1,17):
            gn = power(g,n)
            z = trace(gn)
            assert 2*gn[1][1]<=z
            assert Q(1,2)**n*z<=1<=z
    print("magnetic Z2 cycle projected thermal ratios",48)


def trace_test():
    # B is diagonal and A-B is positive rank one, with eigenvectors
    # different from B. A-B <= eta B follows from sum b_i/len(b)^2 <= 1.
    values = (Q(1),Q(3,4),Q(11,30),Q(1,3),Q(1,16),Q(1,59))
    d = len(values)
    count = 0
    for eta in (Q(1,10),Q(1,1000)):
        a = [[eta*values[i]*values[j]/d**2+int(i==j)*values[i]
              for j in range(d)] for i in range(d)]
        for m in (2,3,5):
            z1 = sum(b**m for b in values)
            z2 = sum(b**(2*m) for b in values)
            entropy = z1*z1/z2  # exp(S)
            cm = z2/z1
            for n in (2*m,4*m,8*m):
                aj = power(a,n//2)
                za = trace(mul(aj,aj))
                zb = sum(b**n for b in values)
                assert (1-eta)**n*za<=zb<=za
                for tail in (Q(1,4),Q(1,20),Q(1,10**4),Q(1,10**9)):
                    keep = [i for i,b in enumerate(values)
                            if b**(m*(n-m))>=cm**(n-m)*(tail/entropy)**m]
                    assert 0 in keep
                    assert len(keep)**(n-m) <= entropy**n/tail**m
                    z0 = sum(values[i]**n for i in keep)
                    assert zb-z0<=tail
                    assert z0>=(1-eta)**n*(1-tail)*za
                    assert sum(aj[i][i]*values[i]**(n//2) for i in keep)>=z0
                    count += 1
    print("noncommuting thermal rank and half-circle tests",count)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    determinant_test()
    path_test()
    geometry_test()
    z2_test()
    trace_test()
