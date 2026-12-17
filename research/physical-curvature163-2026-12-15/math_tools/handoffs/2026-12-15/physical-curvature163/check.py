#!/usr/bin/env python3
"""Independent finite algebra checks for MC. Offline, Python 3 and NumPy."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations
from math import comb, factorial, sqrt
from pathlib import Path
import re
import numpy as np

rng = np.random.default_rng(163)
checks = Counter()


def check(name, ok, *args):
    if not ok:
        raise AssertionError((name, args))
    checks[name] += 1


def close(name, x, y, tol=4.e-10):
    err = float(np.max(np.abs(np.asarray(x) - np.asarray(y))))
    check(name, err <= tol, err)


def formula():
    # Multiplicities in MC5, and factorial loss in MC21-23.
    for n in range(1, 17):
        edges = tuple(range(n))
        for k in range(n + 1):
            sets = list(combinations(edges, k))
            allowed = {p for p in sets if all((b - a) > 1 for a, b in zip(p, p[1:]))}
            check("independence", len(allowed) == comb(n - k + 1, k))
            if k:
                marked = [(e, tuple(x for x in p if x != e)) for p in allowed for e in p]
                check("MC5", len(set(marked)) == k * len(allowed))
    for k, j in product(range(57), range(28)):
        def t(m, i):
            return factorial(m + 2 * i) // factorial(m)
        a, b = t(k, j), t(k + 1, j)
        check("MC23", a <= b and a * t(k, j+1) <= (3*b*max(1,k))**2)
    for q in range(2, 77):
        n, m = q**4, 4 * (q - 1)*q**3
        r = 2*m - 2*(q-2)**4
        check("MC38", 0 < r <= 8*n and abs(r-6*n) <= 10*q**3)
        check("MC39", 0 <= 144*n-144*(q-1)**2*q**2 <= 288*q**3)
    for z in (F(8), F(15,2)):
        for d in [F(i, 36) for i in range(37)]:
            for j in range(97):
                x = F(j,4)
                gap = 1/(x+d) if x+d else None
                rhs = 1/(z+d) + (z-x)/(z+d)**2 + (x-z)**2/((z+d)**2*(24+d))
                if gap:
                    check("MC40", gap >= rhs)
                H = F(j,2)
                deriv = -1 + (H/4-2*z)/(24+d)
                check("MC41dec", deriv < 0)
        lim = 6/z+(6*z-48)/z**2+(48**2/F(8)+144-96*z+6*z*z)/(z*z*24)
        check("MC41", lim == {F(8): F(25,32), F(15,2): F(47,60)}[z])
    # Eigenvalues at the contacts saturate the relaxed first and second moments.
    frac = F(1,33)
    check("MC41two", (1-frac)*F(15,2)+frac*24 == 8)
    check("MC41two", (1-frac)*F(15,2)**2+frac*24**2 == 72)
    check("MC41two", 24*((1-frac)/F(15,2)+frac/24) == F(47,15))


def mul(x, y):
    a,b,c,d=x
    t,u,v,w=y
    return np.array([a*t-b*u-c*v-d*w, a*u+b*t+c*w-d*v,
                     a*v-b*w+c*t+d*u, a*w+b*v-c*u+d*t])


eye = np.eye(4)
basis = eye[1:]


def inv(x):
    return x*np.array([1.,-1.,-1.,-1.])


def act(x, y):
    return mul(mul(x, np.r_[0., y]), inv(x))[1:]


def ad(x):
    return np.array([act(x,y) for y in np.eye(3)]).T


def unit(n=4):
    x=rng.normal(size=n)
    return x/np.linalg.norm(x)


def plane_blocks():
    # Plaquette mixed derivatives with both signs and independent point gauges.
    total = 0
    for _ in range(220):
        angles = rng.uniform(-np.pi, np.pi, size=4)
        U = [np.array([np.cos(x),0.,0.,np.sin(x)]) for x in angles]
        G = [unit() for _ in range(4)]
        W = [mul(mul(G[i],U[i]),inv(G[(i+1)%4])) for i in range(4)]
        def trace(X):
            return mul(mul(X[0], X[1]),mul(X[2],X[3]))[0]
        close("gauge",trace(W),np.cos(angles.sum()))
        for i,j in combinations(range(4),2):
            M = np.empty((2,2))
            for a,b in product(range(2),repeat=2):
                A = W.copy()
                for k,c in [(i,a),(j,b)]:
                    seed = mul(mul(G[k], basis[c]), inv(G[k]))
                    if k<2:
                        A[k]=mul(seed,W[k])
                    else:
                        tail=mul(mul(G[(k+1)%4],basis[c]),inv(G[(k+1)%4]))
                        A[k]=-mul(W[k],tail)
                M[a,b]=-trace(A)
            close("MC39block",M.T@M,np.eye(2))
            if abs(trace(W)**2-1)>.02:
                total += 1
                check("omit-axis-term", abs(2*trace(W)**2 - np.sum(M*M))>.03)
    check("nonflat",total>1000)

def local_projection():
    # Independent U(1)-reduced SU(2) fields, including outer gauge rotations.
    # Compare unconstrained rows, actual spatial low modes, and their supports.
    for d in (2,3,4):
        lengths = {2:12,3:5,4:4}
        L = lengths[d]
        pts = list(product(range(L),repeat=d))
        lookup = {x:i for i,x in enumerate(pts)}
        def step(i,axis):
            x=list(pts[i])
            x[axis]=(x[axis]+1)%L
            return lookup[tuple(x)]
        neigh = np.array([[step(i,j) for j in range(d)] for i in range(len(pts))])
        for rep in range(4):
            n=len(pts)
            G = np.array([ad(unit()) for x in pts])
            v = np.array([p[:,2] for p in G])
            y = rng.normal(size=(n,3))
            h = rng.normal(size=(n,d))
            tran = np.empty((n,d,3,3))
            for i in range(n):
                for a in range(d):
                    x=h[i,a]
                    t=ad(np.array([np.cos(x),0.,0.,np.sin(x)]))
                    tran[i,a] = G[i]@t@G[neigh[i,a]].T
            grad = lambda z: z[:,None] - np.einsum('...ij,...j->...i',tran,z[neigh])
            close("MC36",grad(v),0.)
            lhs = np.sum(grad(y)**2,axis=2)
            a = np.linalg.norm(y,axis=1)
            w = y/a[:,None]
            rhs = (a[:,None]-a[neigh])**2 + a[:,None]*a[neigh]*np.sum(grad(w)**2,axis=2)
            close("MC44",lhs,rhs)
            eps=1.e-6
            theta=unit(3)
            shift=np.r_[np.cos(eps),theta*np.sin(eps)]
            at=0
            dv = (act(shift,v[at])-act(inv(shift),v[at]))/(2*eps)
            close("MC36deriv",dv,2*np.cross(theta,v[at]),2.e-9)
    # A Jacobi matrix with arbitrary exceptional sites.
    for n in range(15,43):
        off=rng.uniform(.1,1., n-1)
        L = np.diag(np.r_[off,0.]+np.r_[0.,off])-np.diag(off,1)-np.diag(off,-1)
        X = rng.uniform(.5,1.5,n)
        bad=np.zeros(n,dtype=bool)
        bad[:n//3]=True
        if n%2==0:
            bad[-2:]=True
        X[bad]=0
        A=L+np.diag(X)
        a=.5
        t=.25
        J=6.
        vals,vec = np.linalg.eigh(A)
        good=~bad
        small=A[good,:][:,good]
        close("MC17",np.linalg.eigvalsh(small).clip(max=.5),.5)
        distance = np.minimum.reduce([np.abs(np.arange(n)-i) for i in np.where(bad)[0]])
        for s in range(1,6):
            x = rng.normal(size=n)
            v = x * (distance>s)
            def poly(L,v):
                def step(h):
                    return ((J+a)*h-2*(L@h))/(J-a)
                u,w=v,step(v)
                for _ in range(2,s+1):
                    u,w=w,2*step(w)-u
                return w/np.cosh(s*np.arccosh((J+a-2*t)/(J-a)))
            full=poly(A,v)
            cut=poly(small,v[good])
            close("MC19prop",full[good],cut)
            close("MC19prop",full[bad],0)
            lhs = np.linalg.norm(vec[:,vals<=t].T@x)
            rhs=np.linalg.norm(x-v)+np.linalg.norm(cut)
            check("MC19",lhs<=rhs+1.e-10)


def signs():
    # Small disk reduction with both choices of private edge.
    for _ in range(1400):
        u=unit();v=unit();b=unit(3)
        g=unit();h=unit()
        y=mul(mul(g,u),h)
        X=ad(u)-np.eye(3)
        close("MC13ad",np.linalg.norm(X@b),2*np.linalg.norm(np.cross(u[1:],b)))
        U,V=sorted([u[1:],v[1:]],key=np.linalg.norm)
        r=2*max(np.linalg.norm(np.cross(U,b)),np.linalg.norm(np.cross(V,b)))
        check("MC13",np.linalg.norm(np.cross(V/np.linalg.norm(V),U))<=r+1.e-12)
        close("unit",y@y,1.)
    # MC26: if h=exp(-x) in one scalar direction, energy error.
    for i in range(1250):
        x = i/64
        check("heat",(1-np.exp(-x))**2<=x)
    for k in (1,2,4,9):
        for r in range(1,12):
            check("heat-k", max((x**(2*k)*np.exp(-2*x)) for x in range(r,48))<=factorial(2*k))


def commutator():
    # Acts on tensor products of matrix algebras. Only the same-factor bracket
    # is nonzero. Scalar diagonal potentials occupy one selected factor at most.
    for k in (1, 2, 3, 4):
        n = 2**(k+1)
        eye0 = np.eye(n, dtype=np.int64)
        def embed(j,a):
            return np.kron(np.kron(np.eye(2**j, dtype=np.int64), a),
                           np.eye(2**(k-j),dtype=np.int64))
        def times(terms):
            result = eye0
            for term in terms:
                result = result @ term
            return result
        for _ in range(20):
            M = [embed(j,rng.integers(-2,3,(2,2))) for j in range(k)]
            D = times(M)
            H = np.zeros_like(D)
            rhs = np.zeros_like(D)
            for j in range(k+1):
                V = embed(j, np.diag(rng.integers(-2,3,2)))
                if j != k:
                    V = V @ embed(k,np.diag(rng.integers(-2,3,2)))
                a = embed(int(rng.choice([j,k])),rng.integers(-2,3,(2,2)))
                C = int(rng.integers(-4,5))*eye0
                H += (V+C)@a + V
                for i in range(k):
                    other=times(M[:i]+M[i+1:])
                    dV=M[i]@V-V@M[i]
                    da=M[i]@a-a@M[i]
                    rhs += (dV + dV@a + (V+C)@da)@other
            check("MC8",np.array_equal(D@H-H@D,rhs))
    e=np.array([[0,1],[1,0]])
    z=np.diag([1,-1])
    p=np.kron(e,np.eye(2))
    q=np.kron(np.eye(2),e)
    Y=np.kron(z,z)
    diff=p@q@Y-Y@p@q-((p@Y-Y@p)@q+(q@Y-Y@q)@p)
    check("MC8forbidden",np.linalg.norm(diff)>0)


def document():
    path=Path(__file__).resolve().with_name("README.md")
    body=path.read_text(encoding="utf-8")
    for a,b in [("\\[","\\]"),("\\(","\\)"),("\\begin{aligned}","\\end{aligned}")]:
        check("delimit",body.count(a)==body.count(b),a,b)
    tags=re.findall(r"\\tag\{MC(\d+)\}",body)
    check("tags",tags==list(map(str,range(1,1+len(tags)))) and len(tags)>=47,tags)
    for link in re.findall(r"\]\(([^#)]+)",body):
        if "://" not in link:
            check("link",(path.parent / link).is_file(),link)


if __name__=="__main__":
    formula()
    plane_blocks()
    local_projection()
    signs()
    commutator()
    document()
    print("MC163",sum(checks.values()),"checks passed")
    print(*[f"{a}={v}" for a,v in sorted(checks.items())])
