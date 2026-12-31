"""Run in this directory with python3 -IB prism.py.
The polynomial and spin joins use integers.  The similarity tests use numpy.
"""
from itertools import product

import numpy as np


def ints(n=2):
    return list(product((0, 1), repeat=n))


def integer_matrix(rows):
    return np.array(rows, dtype=object)


def power(a, k):
    return np.linalg.matrix_power(a, k)


def convolution(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def polynomial(m):
    # Newton identities, with leading coefficient first.
    s = [np.trace(power(m, k)) for k in range(1, len(m)+1)]
    p = [1]
    for j in range(1, len(m)+1):
        c = -sum(x*y for x, y in zip(p, s[j-1::-1]))
        assert c % j == 0
        p.append(c//j)
    return p


def rotated():
    p = integer_matrix([
        [2,0,0,0,0,1,0,0,0,0,1,0,0,0,0,0],
        [0,1,0,0,0,0,0,0,1,0,0,1,0,1,0,0],
        [0,0,1,0,1,0,0,1,0,0,0,0,0,0,1,0],
        [0,0,0,0,0,1,0,0,0,0,1,0,0,0,0,2]])
    t = p.reshape((2,)*6)
    assert np.array_equal(t, t.transpose(0,1,5,4,3,2))
    assert np.array_equal(t, t.transpose(1,0,3,2,5,4))
    q = integer_matrix([[t[z,Z,j,l,J,r] for l,r,J,j in ints(4)] for Z,z in ints()])
    assert np.trace(power(p @ p.T, 2)) == np.trace(power(q @ q.T, 2)) == 112
    def layer(I,Y,Z,J,i,z,y,j):
        return sum(t[l,r,I,Y,i,y]*t[z,Z,j,l,J,r] for l,r in ints())
    m = integer_matrix([[layer(*a,*b) for b in ints(4)] for a in ints(4)])
    assert np.trace(m @ m) == 76
    ans = [1]
    for f in [[1,-3]]*5+[[1,-1,6]]+[[1,-4,1,-10]]*3:
        ans = convolution(ans, f)
    assert polynomial(m) == ans
    g = t.transpose(0,5,2,1,4,3).reshape(8,8)
    assert g[1,1]*g[2,2] - g[1,2]*g[2,1] == -1
    assert 4**3-4*4**2+4-10 < 0 < 5**3-4*5**2+5-10
    assert 5*9+12+3*(16+4) == 117 > 112


def spin():
    vals = []
    for v in [((1,2),(2,1)), ((2,1),(1,4)), ((3,1),(2,3))]:
        def site(l,r,d,u):
            return sum(w[l]*w[r]*w[d]*w[u] for w in v)
        def col(l,r):
            return integer_matrix([[site(l,r,d,u) for d in (0,1)] for u in (0,1)])
        def tower(l,r):
            m = np.eye(2, dtype=object)
            for x, y in zip(l,r):
                m = col(x,y) @ m
            return m
        p = integer_matrix([[sum(site(l,g,y,I)*site(g,r,i,Y) for g in (0,1))
                              for I,Y,i,y in ints(4)] for l,r in ints()])
        T = sum(np.kron(col(l,r), col(l,r)) for l,r in ints())
        # width 2, height 2k, rotated from a cylinder of height 2 and width 2k.
        a = [np.trace(power(p @ p.T,k)) for k in range(1,4)]
        b = [np.trace(power(T,2*k)) for k in range(1,4)]
        assert a[0] != b[0] and a[1] == b[1] and a[2] != b[2]
        vals.append((a,b))
        # A=(2,1), advance (0,2d+1). The quotient is enumerated by j=2y-x.
        # At j, input horizontal edge comes from x+1, vertical from y-1.
        # Old state (r,d,v) goes to (l,v,u).
        ring = integer_matrix([[site(l,r,d,u)*int(v1==v)
                                for r,d,v in ints(3)] for l,v1,u in ints(3)])
        for d in (1,2):
            first = {(l,r):tower(l,r) for l in ints(d) for r in ints(d)}
            second = {(l,r,J,j):tower(r+(J,), (j,)+l)
                      for l,r in first for J,j in ints()}
            def row(Y,Z,J,z,y,j):
                return sum(first[l,r][Y,y]*second[l,r,J,j][Z,z] for l,r in first)
            m = integer_matrix([[row(*a,*b) for b in ints(3)] for a in ints(3)])
            dp = sum(np.kron(x,x) for x in first.values())
            dq = sum(np.kron(x,x) for x in second.values())
            assert np.array_equal(dp,power(T,d))
            assert np.array_equal(dq,power(T,d+1))
            for k in range(1,5):
                assert np.trace(power(m,k)) == np.trace(power(ring,(2*d+1)*k))
    return vals


def realign(a):
    n = round(np.sqrt(len(a)))
    return a.reshape((n,)*4).transpose(0,2,1,3).reshape(len(a),len(a))


def pos_power(a,k):
    s,u = np.linalg.eigh(a)
    assert s[0] > 0
    return (u*s**k) @ u.T


def similarity():
    rng = np.random.default_rng(412)
    count = 0
    margin = 1
    for d,l in [(2,1),(2,2),(3,2),(4,3)]:
        for _ in range(40):
            # Pair each local Kraus matrix with its transpose, then compose twice.
            # This gives a PSD superoperator without requiring commutation.
            r = rng.normal(size=(2,d,d))
            r = np.concatenate([r,r.transpose(0,2,1)])
            p = np.array([a@b for a in r for b in r])
            q = rng.normal(size=(len(p),l,l,d,d))
            D = sum(np.kron(a,a) for a in p)
            C = p.reshape(len(p),-1).T @ p.reshape(len(p),-1)
            assert np.allclose(C,realign(D))
            assert np.linalg.eigvalsh(D).min() > -1e-8
            K = pos_power(np.trace(D.reshape((d,)*4),axis1=1,axis2=3),.5)
            a = pos_power(K,-.5)
            b = pos_power(K,.5)
            f,g = a@p@a, b@q@b
            bound = np.linalg.norm(f.reshape(len(p),-1),ord=2)
            margin = min(margin,1-bound)
            assert bound <= 1+1e-8
            def layer(x,y):
                return np.einsum('uYy,uJjZz->YZJzyj',x,y).reshape(d*d*l,-1)
            M = layer(p,q)
            N = layer(f,g)
            S = np.kron(np.kron(a,b),np.eye(l))
            assert np.allclose(S@M,N@S)
            w = K.flatten()
            Q = sum(np.kron(x,x) for x in q.reshape(-1,d,d))
            assert np.isclose(w@Q@w,np.sum(g*g))
            assert sum(abs(np.linalg.eigvals(M))**2) <= np.sum(N*N)*(1+1e-7)
            assert np.sum(N*N) <= (w@Q@w)*(1+1e-7)
            count += 1
    return count,margin

if __name__ == '__main__':
    rotated()
    print("rotated integer polynomial and reflection tests passed")
    print("spin trace pairs",spin())
    print("similarities and minimum slack",similarity())
