#!/usr/bin/env python3
"""PF finite checks. Only the Python standard library and NumPy. No I/O except stdout."""
import os

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import asinh, cos, erf, exp, lcm, pi, sin, sqrt
import random

import numpy as np

COUNTS = Counter()
STATS = {}
rng = random.Random(163)
gen = np.random.default_rng(163)


def check(label, ok, *info):
    if not ok:
        raise AssertionError((label,) + info)
    COUNTS[label] += 1


def close(label, a, b, eps=2e-11):
    left, right = np.asarray(a), np.asarray(b)
    err = np.max(np.abs(left - right))
    check(label, err <= eps * max(1, np.max(np.abs(right))), err)


def mul(a, b):
    s, x, y, z = a
    t, u, v, w = b
    return (s*t-x*u-y*v-z*w, s*u+x*t+y*w-z*v,
            s*v-x*w+y*t+z*u, s*w+x*v-y*u+z*t)


def cj(a):
    return (a[0], -a[1], -a[2], -a[3])


def neg(a):
    return tuple(-x for x in a)


BASIS = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
ONE = (1, 0, 0, 0)
I3 = np.eye(3, dtype=object)


def mat_ad(a):
    return np.array([mul(mul(a, v), cj(a))[1:] for v in BASIS],
                    dtype=object).T


def qsample(d, mode=0):
    if mode == 2:
        return (d, 0, 0, 0)
    if mode == 1:
        v = [7 * rng.choice([-1, 1]), 0, 0]
        rng.shuffle(v)
        return tuple(x * (d // 25) for x in (24, *v))
    a = list(rng.choice([(4, 3, 0, 0), (4, 2, 2, 1)]))
    rng.shuffle(a)
    return tuple(x * rng.choice([-1, 1]) * (d // 5) for x in a)


def det3(m):
    a, b, c = m[0]
    d, e, f = m[1]
    g, h, i = m[2]
    return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)


def minors2(m):
    return [m[i, i]*m[j, j] - m[i, j]*m[j, i]
            for i, j in combinations(range(3), 2)]


def psd(m):
    return (np.array_equal(m.T, m) and min(m.diagonal()) >= 0
            and min(minors2(m)) >= 0 and det3(m) >= 0)


def num_negative(m):
    # det(xI + m) has only real roots. Descartes signs count positives exactly.
    coeff = [1, np.trace(m), sum(minors2(m)), det3(m)]
    signs = [x > 0 for x in coeff if x != 0]
    return sum(x != y for x, y in zip(signs, signs[1:]))


def shift(x, i, h, L):
    y = list(x)
    y[i] = (y[i] + h) % L
    return tuple(y)


def edge(x, i, s, L):
    return ((x if s == 1 else shift(x, i, -1, L), i), s)


def move_edge(e, i, s, L):
    return shift(e[0], i, s, L), e[1]


def vertices(p, L):
    x, i, j = p
    y, z = shift(x, i, 1, L), shift(x, j, 1, L)
    return (x, y, shift(y, j, 1, L), z)


def loop(p, L):
    x, i, j = p
    a, b, c, d = vertices(p, L)
    return [edge(a, i, 1, L), edge(b, j, 1, L),
            edge(c, i, -1, L), edge(d, j, -1, L)]


def faces(e, L):
    x, i = e
    return {(shift(x, j, s, L), min(i, j), max(i, j))
            for j in range(4) if j != i for s in (0, -1)}


def read(U, item):
    e, s = item
    return U[e] if s == 1 else cj(U[e])


def face_calc(vertices_and_signs, U, active):
    w = [read(U, item) for item in vertices_and_signs]
    prod4 = lambda a: mul(mul(a[0], a[1]), mul(a[2], a[3]))
    c = prod4(w)[0]
    blocks = {}
    derivatives = {}
    forces = {}
    for i, (e, s) in enumerate(vertices_and_signs):
        if e not in active:
            continue
        derivatives[i] = [mul(b, w[i]) if s == 1 else neg(mul(w[i], b))
                          for b in BASIS]
        pieces = []
        for dw in derivatives[i]:
            a = list(w)
            a[i] = dw
            pieces.append(-prod4(a)[0])
        forces[e] = np.array(pieces, dtype=object)
        blocks[e, e] = c * I3
    for i, j in combinations(derivatives, 2):
        e, g = vertices_and_signs[i][0], vertices_and_signs[j][0]
        out = []
        for p, q in product(derivatives[i], derivatives[j]):
            a = list(w)
            a[i], a[j] = p, q
            out.append(-prod4(a)[0])
        b = np.array(out, dtype=object).reshape(3, 3)
        blocks[e, g], blocks[g, e] = b, b.T
    return c, forces, blocks


def assemble(active, U, d, L, mode):
    all_faces = set().union(*(faces(e, L) for e in active))
    edges = sorted({e for p in all_faces for e, s in loop(p, L)})
    for e in edges:
        if e not in U:
            U[e] = qsample(d, mode)
    check("integer quaternions", all(sum(t*t for t in U[e]) == d*d for e in edges))
    sl = {e: slice(3*i, 3*i+3) for i, e in enumerate(active)}
    B = np.zeros((3*len(active), 3*len(active)), dtype=object)
    details = {}
    for p in sorted(all_faces):
        c, forces, blocks = face_calc(loop(p, L), U, sl)
        details[p] = c, forces, blocks
        for (e, g), matrix in blocks.items():
            B[sl[e], sl[g]] += matrix
    check("Hessian symmetry", np.array_equal(B, B.T))
    return B, details, sl


def check_star(L, idx):
    d = 5
    D = d**4
    x = tuple(rng.randrange(L) for _ in range(4))
    i = idx % 4
    e = (x, i)
    incident = sorted(faces(e, L))
    neighbours = sorted({g for p in incident for g, _ in loop(p, L)} - {e})
    active = [e] + neighbours
    check("star degree", len(active) == 19)
    U = {}
    if idx % 7 == 0:
        U[e] = (-3, 4, 0, 0) if idx == 0 else (-d, 0, 0, 0)
    B, data, sl = assemble(active, U, d, L, 2 if idx % 7 == 0 else 0)
    check("star touching faces", len(data) == 72)
    c = [data[p][0] for p in incident]
    z = sum(c)
    if idx == 0:
        check("WF42 local event", 5*z == -18*D)
    H = lcm(*(45*D + 19*w for w in c))
    v = np.zeros((len(B), 3), dtype=object)
    v[sl[e]] = H * I3
    rhs = z * H**2 * I3
    for p in incident:
        a, f, blk = data[p]
        q = H // (45*D+19*a)
        loss = D**2 * I3 - np.outer(f[e], f[e])
        rhs -= 19*q*H*loss
        for g, _ in loop(p, L):
            if e != g:
                b = blk[e, g]
                check("star singular values", np.array_equal(b @ b.T, loss))
                v[sl[g]] = -(9 if g[1] == i else 5) * q * b.T
    G = v.T @ v
    K = v.T @ B @ v
    check("PF18 matrix bound", psd(rhs - K))
    check("PF18 norm", psd(3*H**2 * I3 - G))
    if 5*z <= 6*D:
        check("PF19 negative plane", num_negative(300*K + D*G) >= 2)
    # PF12 spatial term, without the field derivative part.
    a = np.array([rng.randint(-5, 6) for _ in range(len(B))], dtype=object)
    w = np.repeat(np.array([rng.randint(1, 8) for _ in active], dtype=object), 3)
    exact = (w*a) @ B @ (w*a)
    loss = (w[:, None] - w[None, :])**2
    check("PF12 sign", 2*exact == 2*((w*w*a) @ B @ a) - a @ (loss * B) @ a)


def check_face(L, idx):
    d = 25*257
    D = d**4
    x = tuple(rng.randrange(L) for _ in range(4))
    i, j = list(combinations(range(4), 2))[idx % 6]
    p = (x, i, j)
    bottom = loop(p, L)
    verts = vertices(p, L)
    E = (d, 0, 0, 0)
    if idx % 2 == 0:
        P = (-d, 0, 0, 0)
    else:
        P = tuple(t * (d // 257) for t in (-255, 32, 0, 0))
    U = {}
    for (g, s), w in zip(bottom, (E, E, E, P)):
        U[g] = w if s == 1 else cj(w)
    # entries give the edge orientation, the scalar denominator and the starting bridge
    plan = {g: (s, 1, None) for g, s in bottom}
    top = []
    for k in set(range(4)) - {i, j}:
        for side in (1, -1):
            for y in verts:
                U[edge(y, k, side, L)[0]] = E
            q = (shift(x, k, side, L), i, j)
            top.append(q)
            for k0, (g, s) in enumerate(loop(q, L)):
                plan[g] = (s, 7, None)
                if idx % 3:
                    # Deliberately probe both sides of the minimum at D about 0.395.
                    a = [7, 0, 0] if k0 < idx % 3 + 1 else [15, 0, 0]
                    rng.shuffle(a)
                    delta = ((24 if 7 in a else 20), *a)
                    rotated = mul(delta, read(U, bottom[k0]))
                    rotated = tuple(x // 25 for x in rotated)
                    U[g] = rotated if s == 1 else cj(rotated)
    for (g, s), y, (k, side) in zip(bottom, verts, [(j,-1), (i,1), (j,1), (i,-1)]):
        out = move_edge(g, k, side, L)
        plan[out] = s, 6, edge(y, k, side, L)
    check("face support", len(plan) == 24)
    active = sorted(plan)
    B, data, sl = assemble(active, U, d, L, idx % 3)
    touches = Counter(sum(e in plan for e, _ in loop(q, L)) for q in data)
    check("face incidence", touches == {4: 5, 2: 20, 1: 84}, touches)
    V = 42*d**4
    v = np.zeros((len(B), 3), dtype=object)
    for g, (s, den, connect) in plan.items():
        m = mat_ad(cj(read(U, connect))) if connect else d**2 * I3
        r = -mat_ad(U[g]) if s == -1 else d**2 * I3
        v[sl[g]] = (42 // den) * (r @ m)
    G = v.T @ v
    K = v.T @ B @ v
    check("PF22 norm", np.array_equal(441*G, 1957*V**2*I3))
    check("PF22 numerator", psd(-8*D*V**2*I3-75*K))
    check("PF22 gap", num_negative(50*K + D*G) == 3)
    for q, (c, _, blocks) in data.items():
        count = sum(g in plan for g, _ in loop(q, L))
        form = sum(v[sl[e]].T @ M @ v[sl[g]] for (e, g), M in blocks.items())
        if count == 2:
            den = max(plan[g][1] for g, _ in loop(q, L) if g in plan)
            check("transported side", np.array_equal(
                form, c*(V*(den-1)//den)**2*I3))
        if q == p:
            check("central face", np.array_equal(form, 16*c*V**2*I3))
        if q in top:
            coplanar = {g for g, _ in loop(q, L)}
            D_side = sum(D - data[r][0] for r in data if
                         any(g in coplanar for g, _ in loop(r, L)) and
                         any(g in {h for h, _ in bottom} for g, _ in loop(r, L)))
            if D_side <= D:
                y = 4*D-D_side
                t4 = 8*y**4-8*y*y*(4*D)**2+(4*D)**4
                rhs = 16*((4*D)**4-7*t4)*D*(V//7)**2
                check("PF21 exact fourfold", psd(rhs*I3 - 7*(4*D)**4*form))


def exact_constants():
    q = Q(45, 19)
    check("PF17 choice", 5*(Q(9,19)**2+2*Q(5,19)**2)+8*Q(5,19)**2 == q)
    check("PF19 threshold", (3-6*q/5-Q(3,25))/(3*(q+Q(1,5))) > Q(1,300))
    d = Q(2,5)
    p = d**4/98-8*d**3/49+40*d**2/49-4*d/7+Q(348,343)
    dp = (2*d**3-24*d**2+80*d-28)/49
    check("PF21 derivative", (p, dp) == (Q(194316,214375), Q(36,6125)))
    check("PF21 lower", p-Q(49,76)*dp**2 > Q(9,10))
    gain = 16*Q(-99,100)+4*(4-Q(9,10))+4*Q(5,6)
    check("PF22 exact", gain == Q(-8,75) and -gain*Q(441,1957) > Q(1,50))
    for j in range(101):
        d = Q(j, 100)
        z = 1-d/4
        h = -16*(8*z**4-8*z**2+1)+Q(16,7)
        check("PF21 polynomial", d+2*(4-d)/7-(20-d+h)/49 ==
              d**4/98-8*d**3/49+40*d**2/49-4*d/7+Q(348,343))



def spectral_checks():
    # Tilted S^3 integral. Conditional on Re U=x, E(X_v x)^2=(1-x^2)/3.
    theta = pi*np.arange(1, 257)/257
    x = np.cos(theta)
    q = (1-x*x)/3
    for beta in (.2, 1, 6, 32, 180):
        w = np.sin(theta)**2*np.exp(beta*(x-1))
        w /= w.sum()
        for j in range(1, 9):
            a = np.polynomial.Chebyshev.basis(j)
            f, df = a(x), a.deriv()(x)
            close("PF7 weighted sphere", w @ ((df+beta*f)**2*q/beta),
                  w @ (df**2*q/beta+x*f*f))
            # With only one active sphere this is the conjugated directional energy.
            close("PF11 scalar conjugation", w @ (3*q*df**2/beta),
                  w @ (3*q*(df+beta*f/2)**2/beta +
                       (beta*3*q/4-1.5*x)*f*f))
    for L in (16, 31, 55):
        origin = np.arange(L)
        dist = np.abs(origin[:, None]-origin[None, :])
        dist = np.minimum(dist, L-dist)
        for r in (5, 7, 12):
            w = np.maximum(1.-2.*dist/r, 0.)
            w /= np.sqrt((w*w).sum(axis=0))
            close("PF5 partition", (w*w).sum(axis=0), 1)
            for _ in range(4):
                e = gen.uniform(-1, 1, L)
                B = np.diag(gen.uniform(-2,2,L))
                B += np.roll(np.diag(e),1,axis=1)+np.roll(np.diag(e),1,axis=0)
                local = np.array([max(0,-np.linalg.eigvalsh(B[np.ix_(d<=r,d<=r)])[0])
                                  for d in dist])
                M = B+np.diag(local)
                cost = np.abs((1-w.T@w)*B).sum(axis=1).max()
                check("PF5 local compensation", np.linalg.eigvalsh(M)[0]>=-cost-1e-10)
                u = gen.normal(size=L)
                close("PF5 IMS", np.sum((w*u) @ B * (w*u)),
                      u@B@u-u@((1-w.T@w)*B)@u)
    # Exact integral multiplier is checked numerically after s=z^2.
    nodes, weights = np.polynomial.legendre.leggauss(120)
    for t, T in ((2,2), (3,9), (17,4000)):
        for level in (0.001,0.1,0.9,1.,3.,12.,24.,60.):
            lam = level / t
            root = min(sqrt(T),12/sqrt(lam))
            z = (nodes+1)*root/2
            actual = sqrt(lam/pi)*root*np.dot(weights,np.exp(-(z*z+t)*lam))
            target = exp(-level)*erf(sqrt(T*lam))
            close("PF35 multiplier", actual,target)
            check("PF36 strong norm", target*level <= exp(-1)+1e-15)
    for L in (7,12,15):
        # Hold the root-dependent denominator in PF44. Zero gradient sites are allowed.
        b = gen.integers(-2, 3, size=(L,4))
        d = gen.integers(0, 8, size=(L,4))
        total = int(np.sum(b**2))
        for R in range(1,L//2+1):
            lhs = Q(0)
            for x, i in product(range(L),range(4)):
                if b[x,i] != 0:
                    ds = np.abs(np.arange(L)-x)
                    ds = np.minimum(ds,L-ds)
                    den = 1+int(d[ds<=2*R].sum())
                    lhs += Q(int(d[x,i])*int((b[ds<=R]**2).sum()), total*den)
            check("PF44 root sum", lhs<=1, lhs)
    # A finite signed-well comparison. A single negative mode can sit at the root.
    L = 23
    B = 2*np.eye(L)-np.eye(L,k=1)-np.eye(L,k=-1)
    B[L//2,L//2] -= 3
    evals, vecs = np.linalg.eigh(B)
    check("one-well branch", evals[0]<-1. and evals[1]>0.)
    phi = vecs[:,0]
    for r in (4, 7, 14):
        d = np.abs(np.arange(L)-L//2)
        w = np.exp(.2*np.minimum(d,r)-.2*np.maximum(d-r,0))
        w[d<=1] = 0
        left = (phi*w) @ (B-evals[0]*np.eye(L)) @ (phi*w)
        right = -0.5*phi @ (B*(w[None,:]-w[:,None])**2) @ phi
        close("PF32 annulus identity", left,right)
        check("PF32 exterior", left >= -evals[0]*np.linalg.norm(phi*w)**2-1e-10)


def round_div(n, d):
    return (2*n+d)//(2*d)


def infdist(a, b):
    return max(abs(x-y) for x, y in zip(a,b))


def segment(x, y, N):
    return [tuple(round_div((N-j)*a+j*b,N) for a,b in zip(x,y))
            for j in range(N+1)]


def triangle_checks():
    for n in (4,9,15):
        for _ in range(32):
            a,b,c = [tuple(rng.randint(0,n) for _ in range(3)) for _ in range(3)]
            def point(j,k):
                return tuple(round_div((n-j-k)*x+j*y+k*z,n)
                             for x,y,z in zip(a,b,c))
            check("PF47 edge AB", segment(a,b,n)==[point(i,0) for i in range(n+1)])
            check("PF47 edge AC", segment(a,c,n)==[point(0,i) for i in range(n+1)])
            check("PF47 edge BC", segment(b,c,n)==[point(n-i,i) for i in range(n+1)])
            for j in range(n):
                for k in range(n-j):
                    tri = (point(j,k),point(j+1,k),point(j,k+1))
                    check("PF47 short sides", max(infdist(x,y) for x,y in combinations(tri,2)) <= 1)
                    if j+k+2<=n:
                        test = point(j+1,k+1)
                        check("PF47 reverse triangles", max(infdist(test,x) for x in tri[1:]) <=1)
            i = rng.randrange(3)
            u = list(a)
            u[i] += 1 if a[i] < n else -1
            check("PF47 narrow strip",
                  max(infdist(x,y) for x,y in zip(segment(a,b,n),segment(u,b,n)))<=1)
    # Exact one-coordinate counts. Cubing multiplies the three independent counts.
    for n in (6,9,12,17):
        for a in (0,1,n//2,n):
            for j in range(1,n+1):
                counts = Counter(round_div((n-j)*a+j*b,n) for b in range(n+1))
                check("PF47 line count", max(counts.values())*(1+j)<=4*(1+n))
                for k in range(n+1-j):
                    m = j+k
                    counts = Counter(round_div((n-m)*a+j*b+k*c,n)
                                     for b,c in product(range(n+1),repeat=2))
                    check("PF47 triangular count", max(counts.values())*(1+m)<=6*(1+n)**2)
                    check("PF47 layer distance", max(abs(a-y) for y in counts)<=m)


def cube_nodes(r, dim):
    return product(range(-r,r+1),repeat=dim)


def cube_surface(r):
    for i in range(4):
        ranges = [range(-r+1,r) if j<i else ((-r,r) if j==i else range(-r,r+1))
                  for j in range(4)]
        yield from product(*ranges)


def chart(z, r):
    m = max(map(abs,z))
    if m <= r:
        return tuple(z)+(r,)
    return tuple(round_div(r*x,m) for x in z)+(2*r-m,)


def inverse_chart(node, r):
    return tuple(round_div((2*r-node[-1])*x,r) for x in node[:-1])


def radial(node,r):
    m = max(map(abs,node))
    return tuple(round_div(r*x,m) for x in node)


def chart_checks():
    for r in (3,4,6,9):
        b = 2*r+r//2
        counts = Counter()
        roundtrip = 0
        short = 0
        for z in cube_nodes(b,3):
            p = chart(z,r)
            counts[p] += 1
            short = max(short, max(infdist(p, chart(z[:j]+(z[j]+1,)+z[j+1:],r))
                                   for j in range(3) if z[j]<b)
                        if min(z)<b else 0)
            roundtrip = max(roundtrip, infdist(z,inverse_chart(p,r)))
        true = {x for x in cube_surface(r) if x[3]>=-(r//2)}
        check("PF48 coverage", set(counts)==true)
        check("PF48 distortion", short<=2 and roundtrip<=2 and max(counts.values())<=27)
        check("PF48 inverse",
              all(chart(inverse_chart(p,r),r)==p for p in true))
        pulled = Counter()
        for s in range((r+1)//2,r+1):
            layer = Counter(radial(x,r) for x in cube_surface(s))
            check("PF50 layer multiplicity", max(layer.values())==1)
            pulled.update(layer)
        check("PF50 radial count", max(pulled.values())<=r+1)
    # PF49 uses a common-parameter second-order remainder and a Lipschitz correction.
    for _ in range(800):
        h = 10**rng.uniform(-6,0)
        v = gen.normal(size=(4,3))*h
        v[-1]=-sum(v[:3])
        v *= min(1.,pi/np.max(np.linalg.norm(v,axis=1)))
        d = rng.randint(4, 400)
        t = rng.random()
        th = np.clip(t+gen.uniform(-.5,.5,4)/d,0,1)
        def cost(theta):
            P = ONE
            for a, s in zip(v, theta):
                x = np.linalg.norm(a)
                w = (cos(s*x),*(sin(s*x)*a/x))
                P = mul(P,w)
            return np.linalg.norm(np.array(P)-np.array(ONE))
        base = cost(np.ones(4))
        bound = base + 4*np.sum(v*v)+np.linalg.norm(v,axis=1).sum()/d
        check("PF49 quaternion interpolation", cost(th)<=bound+1e-14)



def unit_exp(v):
    length = np.linalg.norm(v)
    return ((cos(length), *(v*(sin(length)/length))) if length else ONE)


def random_frame():
    v = gen.standard_normal(4)
    return tuple(v/np.linalg.norm(v))


def excursion(path, U):
    out = ONE
    for x,y in zip(path[:-1],path[1:]):
        v = list(x)
        for i in range(len(y)):
            while v[i]!=y[i]:
                a = tuple(v)
                v[i] += 1 if v[i]<y[i] else -1
                b = tuple(v)
                out = mul(out,U[a,b] if (a,b) in U else cj(U[b,a]))
    return out


def boundary_cost(U):
    c = {}
    for x,y in U:
        i = next(k for k in range(len(x)) if y[k]!=x[k])
        for j in range(i+1,len(x)):
            z = x[:j]+(x[j]+1,)+x[j+1:]
            w = y[:j]+(y[j]+1,)+y[j+1:]
            if (x,z) in U and (y,w) in U and (z,w) in U:
                p = mul(mul(U[x,y],U[y,w]),cj(mul(U[x,z],U[z,w])))
                c[x,i,j] = sum((a-b)**2 for a,b in zip(p,ONE))
    return c


def edges_of(nodes):
    for x in sorted(nodes):
        for i in range(len(x)):
            y = x[:i]+(x[i]+1,)+x[i+1:]
            if y in nodes:
                yield x,y


def average_gauge():
    ratio = 0.
    for n in (2,3,4):
        nodes = sorted(product(range(n+1),repeat=3))
        anchor = nodes[0]
        frame = {x: random_frame() for x in nodes}
        edges = list(edges_of(set(nodes)))
        U = {e: unit_exp(1e-4*gen.normal(size=3)) for e in edges}
        U2 = {(x,y):mul(mul(frame[x],q),cj(frame[y])) for (x,y),q in U.items()}
        E = sum(boundary_cost(U).values())
        for f, links in enumerate((U,U2)):
            gauge = {}
            # Exactly average every single middle point in this finite box.
            init = {b: excursion(segment(anchor,b,n),links) for b in nodes}
            for x in nodes:
                samples = [mul(init[b],cj(excursion(segment(x,b,n),links)))
                           for b in nodes]
                g = np.mean(samples,axis=0)
                check("PF47 mean stays away from zero", np.linalg.norm(g)>.99)
                gauge[x] = g/np.linalg.norm(g)
            amplitudes = np.array([np.linalg.norm(mul(gauge[x],links[x,y])-gauge[y])
                                   for x,y in edges])
            if f:
                close("PF47 gauge covariance", baseline, amplitudes)
            else:
                baseline = amplitudes
            ratio = max(ratio, np.sum(amplitudes**2)/(n*n*E),
                        np.sum(amplitudes**4)/(n*E*E))
    check("PF47 sample ratio", ratio<10)
    STATS["PF47 max sample ratio"] = float(ratio)


def boundary_route(a,b,r):
    # Push to a common intersection of all touched walls.
    anchor = tuple(x if abs(x)==r else (y if abs(y)==r else x)
                   for x,y in zip(a,b))
    def steps(v):
        v = list(v)
        route = [tuple(v)]
        for i in range(4):
            if v[i]!=anchor[i]:
                v[i]=anchor[i]
                route.append(tuple(v))
        return route
    return steps(a)[:-1]+list(reversed(steps(b)))


def radial_fill():
    ratios = []
    for r in (3,4,5):
        outer = set(cube_surface(r))
        U = {e: unit_exp(1e-5*gen.normal(size=3)) for e in edges_of(outer)}
        cost = boundary_cost(U)
        E = sum(cost.values())
        V = {}
        for x,y in edges_of(set(cube_nodes(r,4))):
            m = min(max(map(abs,x)),max(map(abs,y)))
            t = min(1,max(0,2*m/r-1))
            if t==0:
                V[x,y] = ONE
            elif t==1:
                V[x,y] = U[x,y]
            else:
                route = boundary_route(radial(x,r),radial(y,r),r)
                check("PF50 route stays on boundary", all(a in outer for a in route))
                q = excursion(route,U)
                v = np.array(q[1:])
                scale = np.linalg.norm(v)
                log = v*(np.arctan2(scale,q[0])/scale) if scale else v
                V[x,y] = unit_exp(t*log)
        after = boundary_cost(V)
        check("PF50 all exterior faces fixed", all(after[e]==w for e,w in cost.items()))
        ratios.append(sum(after.values())/(r*E+(r*E)**2))
    check("PF50 sample ratio", max(ratios)<30,ratios)
    STATS["PF50 max sample ratio"] = max(ratios)


def geom_checks():
    L = 6
    x0 = (0,0,1,2)
    for d in (5,25):
        for _ in range(32):
            i,j,k = rng.sample(range(4),3)
            U = {}
            def u(x,a):
                if (x,a) not in U:
                    U[x,a] = qsample(d, int(d==25))
                return U[x,a]
            def step(x,a):
                return shift(x,a,1,L)
            def cube_path(a,b,c):
                y = step(x0,a)
                return mul(mul(u(x0,a),u(y,b)),u(step(y,b),c))
            def face(x,a,b):
                return mul(mul(u(x,a),u(step(x,a),b)), cj(mul(u(x,b),u(step(x,b),a))))
            def tface(a,b,c):
                v = u(x0,a)
                return mul(mul(v,face(step(x0,a),b,c)),cj(v))
            def base(a,b):
                return tuple(d*d*x for x in face(x0,a,b))
            steps = [(i,j,k),(j,i,k),(j,k,i),(k,j,i),(k,i,j),(i,k,j)]
            paths = [cube_path(*p) for p in steps]
            h = [mul(paths[n], cj(paths[(n+1)%6])) for n in range(6)]
            direct = [base(i,j),tface(j,i,k),base(j,k),tface(k,j,i),base(k,i),tface(i,k,j)]
            check("PF53 Bianchi word", h==direct)
            result = ONE
            for v in h:
                result = mul(result,v)
            check("PF53 product", result==(d**36,0,0,0))
            defect = sum(d**6-v[0] for v in h)
            square = sum(sum(v[l] for v in h)**2 for l in range(1,4))
            check("PF53 quadratic remainder", square <= 25*defect**2)
            x = shift(x0,j,-1,L)
            p1 = mul(u(x,i),u(step(x,i),j))
            p2 = mul(u(x,j),u(step(x,j),i))
            f = face(x,i,j)
            for v in BASIS:
                diff = (mat_ad(p1)-mat_ad(p2))@np.array(v[1:],dtype=object)
                check("PF53 adjoint difference", diff@diff<=4*sum(w*w for w in f[1:]))
    # Check the covariant Gaffney identity on finite noncommuting transports.
    n = 13
    I = np.eye(n)
    T = [np.linalg.qr(gen.normal(size=(n,n)))[0]-I for i in range(4)]
    idx2 = list(combinations(range(4),2))
    idx3 = list(combinations(range(4),3))
    a = gen.normal(size=(6,n))
    y = np.zeros((4,4,n))
    for z,(i,j) in zip(a,idx2):
        y[i,j], y[j,i] = z,-z
    dy = np.array([T[i]@y[j,k]+T[j]@y[k,i]+T[k]@y[i,j] for i,j,k in idx3])
    cod = np.array([sum(T[i].T@y[i,j] for i in range(4)) for j in range(4)])
    rough = sum(np.linalg.norm(v @ a.T)**2 for v in T)
    comm = sum(y[i,k] @ (T[i]@T[j].T-T[j].T@T[i]) @ y[j,k]
               for i,j,k in product(range(4),repeat=3) if i!=j)
    close("PF53 Gaffney identity", np.sum(dy*dy)+np.sum(cod*cod), rough+comm)
    for L in (2,3,4,7):
        g = np.pad(gen.uniform(size=(L,)*4),1)
        w = [np.sum(np.abs(np.diff(g**3,axis=i)))/2 for i in range(4)]
        check("PF54 mixed product", np.sum(g**4)**3 <= np.prod(w))
        rough = sum(np.sum(np.diff(g,axis=i)**2) for i in range(4))
        check("PF54 Sobolev", np.sqrt(np.sum(g**4)) <= 9*rough/16)
    check("PF52 strict margin", (Q(16,9)-Q(1200,1400))**2 > Q(24**2*2,1400))
    for angle in np.linspace(0,pi,2001):
        check("PF55 angle inequality", 1-cos(angle)>=angle/2-1/6)


def comparison_checks():
    # PF38 algebra for positive matrices that do not commute. The inserted
    # factors are deliberately sparse and vary along the time circle.
    for n in (3,5,8):
        for L in (4,7,11):
            for _ in range(5):
                x = gen.normal(size=(n,n))
                a = x@x.T/n + .2*np.eye(n)
                b = np.eye(n)
                for steps in range(L):
                    y = gen.normal(size=n)
                    y /= np.linalg.norm(y)
                    b = b @ (a @ (np.eye(n)-np.outer(y,y)) @ a)
                check("PF38 trace comparison",
                      abs(np.trace(b)) <= np.trace(np.linalg.matrix_power(a,2*L))*(1+1e-11))
    # Truncated radial Fourier coefficients of the single-link Wilson kernel.
    angle = np.arange(1,513)*pi/513
    for beta in (.5,2.,8.,32.,128.):
        weight = 2*np.exp(beta*(np.cos(angle)-1))*np.sin(angle)**2/513
        for j in range(1,18):
            val = weight @ (np.sin((j+1)*angle)/((j+1)*np.sin(angle)))
            check("PF38 radial positivity", -1.e-14<=val<=weight.sum()+1.e-14)
    # PF55, integer Abelian monopoles and current conservation, random circle angles.
    shape = (6,)*4
    a = gen.uniform(-pi,pi,size=(4,)+shape)
    def diff(g,i):
        return np.roll(g,-1,axis=i)-g
    angles = {(i,j):(diff(a[j],i)-diff(a[i],j)+pi)%(2*pi)-pi
              for i,j in combinations(range(4),2)}
    flux = {}
    for i,j,k in combinations(range(4),3):
        q = (diff(angles[j,k],i)+diff(angles[i,j],k)
             -diff(angles[i,k],j))/(2*pi)
        flux[i,j,k] = np.rint(q).astype(int)
        close("PF55 quantization", q, flux[i,j,k])
        e = np.zeros_like(q)
        for axis,pair in [(i,(j,k)),(j,(i,k)),(k,(i,j))]:
            g = 1-np.cos(angles[pair])
            e += g+np.roll(g,-1,axis=axis)
        mask = flux[i,j,k]!=0
        check("PF55 charged cubes", mask.any() and e[mask].min()>=pi-1)
    boundary = sum((-1)**i*diff(flux[tuple(k for k in range(4) if k!=i)],i)
                   for i in range(4))
    check("PF55 closed current", not np.any(boundary))
    for scale in (1,2,4,16,128):
        N = 100000*scale
        q = sin(pi/N)
        close("Maxwell auxiliary", 8*(N/scale)**2*q*q, 8*pi*pi/scale**2, 1e-8)
        close("Maxwell transfer", 2*(N/scale)*asinh(q), 2*pi/scale, 1e-8)


def main():
    exact_constants()
    for L in (6,7,12):
        for j in range(24):
            check_star(L,j)
            check_face(L,j)
    spectral_checks()
    triangle_checks()
    chart_checks()
    average_gauge()
    radial_fill()
    geom_checks()
    comparison_checks()
    print("PF passed", sum(COUNTS.values()), "checks")
    print("PF19 rank tests", COUNTS["PF19 negative plane"],
          "PF21 forced near-alignment", COUNTS["PF21 exact fourfold"])
    print(STATS)


if __name__ == "__main__":
    main()

