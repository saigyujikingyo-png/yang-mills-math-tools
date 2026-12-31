"""Checks for Mirror §1–3. Run OPENBLAS_NUM_THREADS=1 python3 -IB mirror.py.

Lattice identities and similarity with mixed indices use Python integers.
The separate numerical check of the positive balancing metric uses float64.
"""
from functools import cache
from itertools import product
from math import prod
from fractions import Fraction
import numpy as np

def exact(a, b):
    assert np.array_equal(a, b), (a.shape, b.shape)

@cache
def words(n):
    return tuple(product(range(2), repeat=n))

def eye(n):
    return np.eye(n, dtype=object)

def matrix(data):
    return np.array(data, dtype=object)

def squared(a):
    return (a*a).sum()

def power(a, n):
    return np.linalg.matrix_power(a, n)

def raw_table(seed):
    if seed == -1:
        # Degenerate ordinary support.
        return matrix([int(l == r == u == d)
                       for l, r, d, u in words(4)]).reshape((2,)*4)
    if seed == -2:
        def f(l, r, d, u):
            return sum(v[l]*v[r]*v[d]*v[u] for v in ((1, 2), (3, 1)))
        return matrix([f(*x) for x in words(4)]).reshape((2,)*4)
    s = seed % 2
    def elem(l, r, d, u):
        i = 1+l+2*r+4*d+8*u
        return (seed*i**3+(seed+4)*i*i+7*i+seed) % 11-5
    def inv(l, r, d, u):
        return (elem(l,r,d,u)+elem(r,l,d^s,u^s)
                +elem(l^s,r^s,u,d)+elem(r^s,l^s,u^s,d^s))
    t = matrix([inv(*x) for x in words(4)]).reshape((2,)*4)
    for l,r,d,u in words(4):
        assert t[l,r,d,u] == t[r,l,d^s,u^s] == t[l^s,r^s,u,d]
    return t

def slab(t):
    # Vertical stack built one *complete row* at a time.
    @cache
    def strip(width, a, b):
        entries = []
        for top in words(width):
            line = []
            for bottom in words(width):
                z = 0
                for inside in words(width-1):
                    x = (a,)+inside+(b,)
                    z += prod(t[x[i], x[i+1], bottom[i], top[i]]
                              for i in range(width))
                line.append(z)
            entries.append(line)
        return matrix(entries)
    @cache
    def block(width, left, right):
        ans = eye(2**width)
        for a,b in zip(left, right, strict=True):
            ans = strip(width, a, b) @ ans
        return ans
    return block

def double_map(kraus):
    return sum(np.kron(k,k) for k in kraus)

def gram(kraus):
    g = matrix([x.flatten() for x in kraus])
    return g @ g.T

def original(c, d, b):
    # Raw W3, with no new central seam inserted.
    m = 2**b
    out = np.zeros((4, 4, m, 4, 4, m), dtype=object)
    for l,r in product(words(d), repeat=2):
        p = c(2, l, r)
        for j,lo in enumerate(words(b)):
            for k,hi in enumerate(words(b)):
                q = c(2, r+hi, lo+l)
                out[:,:,k,:,:,j] += np.kron(p, q).reshape(4,4,4,4).swapaxes(2,3)
    return out.reshape(16*m,16*m)

def eastward(t, length, shift):
    # Completely independent ordinary row along the other axis.
    # The spatial circle here has 'length' sites, the time direction four.
    row = []
    t2 = t.transpose(2,3,0,1)
    for y in words(length):
        line = []
        for z in words(length):
            a = eye(2)
            for u,v in zip(z,y,strict=True):
                a = a @ t2[:,:,u,v]
            line.append(np.trace(a))
        row.append(line)
    z = power(matrix(row), 4)
    return sum(z[i, words(length).index(w[shift:]+w[:shift])]
               for i,w in enumerate(words(length)))

def half_turn(a,b):
    return eye(a*b)[[j*a+i for i in range(a) for j in range(b)]]

def cp_mv(c,X):
    n = round(c.shape[0]**.5)
    return (c @ X.flatten()).reshape(n,n)

def psqrt(P, inverse=False):
    eig, vec = np.linalg.eigh((P+P.T)/2)
    assert eig[0] > 0
    return (vec * (eig**(-.5 if inverse else .5))) @ vec.T

def balance(e, f, Db, Dd, a, b, mu):
    # a,b list A_i, B_i. Rescale only E,F by a common positive factor
    # so that the short circumference operator has spectral norm one.
    raw_norm = np.linalg.norm(Db.astype(float), ord=2)
    assert raw_norm > 0
    scale = raw_norm**.5
    E, F = e.astype(float)/scale, f.astype(float)/scale
    T = Db.astype(float)/raw_norm
    h,g = a[0].shape[::-1]
    lam = 1.5
    K = np.linalg.solve(lam*np.eye(h*h)-T,np.eye(h).flatten()).reshape(h,h)
    assert np.linalg.eigvalsh(K).min() > 0
    delta = .5/max(1., np.linalg.norm(cp_mv(E.T, np.eye(g)),2),
                          np.linalg.norm(cp_mv(F, np.eye(g)),2))
    P = cp_mv(E,K)+delta*np.eye(g)
    Q = cp_mv(F.T,K)+delta*np.eye(g)
    P0, P1 = psqrt(P), psqrt(P, True)
    R = P1 @ psqrt(P0 @ Q @ P0) @ P1
    np.testing.assert_allclose(R @ P @ R,Q,atol=2e-8,rtol=2e-8)
    S, V = psqrt(R), psqrt(R, True)
    ET = np.kron(S,S) @ E
    FT = F @ np.kron(V,V)
    for U in (ET.T @ ET,FT @ FT.T):
        assert np.linalg.eigvalsh(lam*K-cp_mv(U,K)).min() >= -2e-8
        assert np.linalg.norm(U,2) <= lam+2e-8
    bound = raw_norm*float(squared(Dd))
    spec = np.linalg.eigvals(mu.astype(float))
    ratio = (abs(spec)**2).sum()/bound
    assert ratio <= 1+2e-8
    z = np.kron(np.eye(h),S) @ mu.astype(float) @ np.kron(np.eye(h),V)
    assert squared(z) <= (lam+2e-8)*bound
    return ratio

def test(t,c,d,b,torus=True):
    wordb = words(b)
    m = 2**b
    h,g = 4,4*m
    def cylinder(n):
        return double_map([c(2,l,r) for l,r in product(words(n),repeat=2)])
    Db,Dd = cylinder(b),cylinder(d)
    exact(Db,power(cylinder(1),b))
    exact(Dd,power(cylinder(1),d))
    exact(Db, Db.T)
    exact(Dd, Dd.T)
    exact(np.trace(cylinder(2*d)) if d<=2 else np.trace(power(cylinder(1),2*d)),
          squared(Dd))
    E,F = {},{}
    for v in wordb:
        e,f = np.zeros((g,h),dtype=object),np.zeros((h,g),dtype=object)
        for j,w in enumerate(wordb):
            e[j::m,:] = np.kron(eye(2), c(1,w,v))
            f[:,j::m] = np.kron(c(1,v,w),eye(2))
        E[v],F[v] = e,f
    for q,v in product(wordb,repeat=2):
        exact(F[q] @ E[v], c(2,q,v))
    e,f = double_map(E.values()), double_map(F.values())
    exact(f @ e, Db)
    A,B = [],[]
    for p,w in product(words(d),words(d+b)):
        A.append(E[w[d:]] @ c(2,p,w[:d]))
        B.append(c(2,w[b:],p) @ F[w[:b]])
    exact(double_map(A), e @ Dd)
    exact(double_map(B), Dd @ f)
    marginal = np.trace((Dd @ Dd).reshape((h,)*4),axis1=1,axis2=3)
    vacuum = cp_mv(Db,eye(h))
    assert squared(gram(A)) == squared(gram(B)) == (vacuum*marginal).sum()
    x = original(c,d,b)
    if torus:
        assert np.trace(x @ x)==eastward(t,2*d+b,b)
    # Both outputs and inputs undergo exactly 4,1,2,3,5.
    pos = np.arange(h*g).reshape(2,2,2,2,m).transpose(3,0,1,2,4).flatten()
    mu = x[pos][:,pos]
    swap = half_turn(g,h)
    new = sum(np.kron(y,x) for x,y in zip(A,B,strict=True))
    exact(new @ swap,mu)
    wrong = not np.array_equal(new,mu)
    # Off-diagonal shear mixes the two quarter-words with the memory.
    N = np.zeros((g,g),dtype=object)
    N[0,-1],N[1,-2],N[2,-1] = 1,-2,3
    S,Si = eye(g)+N,eye(g)-N
    exact(S @ Si,eye(g))
    At,Bt = [S@z for z in A],[z@Si for z in B]
    G,H = gram(At),gram(Bt)
    full = np.kron(eye(h),S) @ mu @ np.kron(eye(h),Si)
    exact(full,sum(np.kron(y,x) for x,y in zip(At,Bt,strict=True)) @ swap)
    assert (G*H).sum() == squared(full)
    assert squared(G) == squared(np.kron(S,S) @ e @ Dd)
    assert squared(H) == squared(Dd @ f @ np.kron(Si,Si))
    assert squared(full)**2 <= squared(G)*squared(H)
    return wrong, balance(e,f,Db,Dd,A,B,mu)

def scalar_metric():
    # Singular example with distinct ranges and positive regularization.
    # H has dimension 1; E,F land on orthogonal coordinate lines in G.
    for b in range(1,15):
        e = matrix([[b],[0],[0]])
        f = matrix([[0,b,0]])
        assert not (f @ e).any()
        lam = Fraction(1,b+1)
        K = 1/lam
        # choose n large enough that eps * b^2 <= 1
        n = b**3+3
        eps = b*b*K/(n*n-1)
        assert b*b*eps <= 1
        P = K*(e @ e.T)+eps*eye(3)
        Q = K*(f.T @ f)+eps*eye(3)
        R = np.diag([Fraction(1,n),Fraction(n),Fraction(1)])
        Ri= np.diag([Fraction(n),Fraction(1,n),Fraction(1)])
        exact(R @ P @ R,Q)
        assert ((e.T @ R @ e)[0,0])**2 <= lam
        assert ((f @ Ri @ f.T)[0,0])**2 <= lam

def main():
    scalar_metric()
    count = errors = torus = 0
    ratios = []
    for seed in (-2,-1,1,2,5,8):
        t = raw_table(seed)
        c = slab(t)
        for d,b in ((1,1),(1,2),(2,1),(2,2),(3,1),(3,2)):
            circle = 2*d+b <= 6
            wrong,ratio = test(t,c,d,b,circle)
            ratios.append(ratio)
            count += 1
            errors += int(wrong)
            torus += int(circle)
    print("integer layers",count,"detected missing swap",errors,
          "independent circles",torus,"singular rational metrics",14)
    print("floating balance certificates",len(ratios),"spectral ratios",
          round(min(ratios),8),round(max(ratios),8))

if __name__ == "__main__":
    main()
