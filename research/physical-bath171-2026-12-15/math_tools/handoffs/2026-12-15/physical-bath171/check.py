"""Finite checks of BT1–36. No sampling of a Wilson ensemble."""
import os
import argparse
import re
import subprocess
from collections import Counter
from fractions import Fraction
from itertools import product
from math import log
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
checks = Counter()
rng = np.random.default_rng(20261217171)


def verify(tag, condition):
    if not condition:
        raise ArithmeticError((tag, checks[tag]))
    checks[tag] += 1


def norm2(x):
    return np.sum(x*x)


def close(x, y, tol=3e-10):
    return np.allclose(x, y, atol=tol, rtol=tol)


def layer():
    for n in (2, 4, 7, 11, 29):
        for _ in range(8):
            # Exact weighted adjoints in a diagonal finite Hilbert model.
            y = rng.uniform(-1, 1, n)*3
            D = rng.normal(size=(n, n))
            D -= D.mean(axis=1, keepdims=True)
            D /= np.sqrt(n)
            rho = np.exp(-y)
            rho /= rho.sum()
            f = rng.normal(size=(n, 3))
            for j,scale in product(range(-4, 5), (0.05,0.5)):
                w = np.exp(-scale*(y-j)**2)
                p = rho*w
                p /= p.sum()
                root = np.sqrt(p)[:, None]
                A = root*D/root.T
                L, sing, Rt = np.linalg.svd(A)
                U = Rt.T
                x = sing**2
                fhat = U.T@(root*f)
                for t in (.0001, .5, 1, 61):
                    q = np.exp(-x)*t*x/(1+t*x)
                    Q = np.sum(q[:, None]*fhat*fhat)
                    W = np.sqrt(t)*L@((sing*np.exp(-x)/(1+t*x))[:, None]*fhat)/root
                    dj = D.T@(p[:, None]*W)/p[:, None]
                    verify("pin response", close(np.sqrt(t)*np.sum(p[:, None]*dj*f), Q))
                    verify("pin divergence", t*norm2(root*dj)+norm2(root*W) <= Q+1e-8)
                    verify("tilt adjoint", close(
                        D.T@(rho[:, None]*w[:, None]*W)/rho[:, None], w[:, None]*dj))
    for m in (1, 3, 5, 111):
        for L in range(8, 128, 8):
            for N in (1, 2, 3, 256, 9001):
                r = Fraction((m*N), N+L*L)
                verify("time", 0 < r <= m and (1+Fraction(L*L, N))*r == m)


def route():
    for n in (2, 3, 4, 7, 13, 25):
        for _ in range(26):
            ns = int(rng.integers(5, 17))
            matrices = [np.eye(n)]
            for _ in range(ns):
                m = np.eye(n)[rng.permutation(n)]
                matrices.extend([m, m.T])
            P = sum(matrices)/len(matrices)
            gap = 1-np.linalg.norm(P-np.ones_like(P)/n, 2)**2
            if gap < 1e-6:
                continue
            a = rng.normal(size=(n, 9))
            b = a.mean(axis=0)-P.T@a
            u = np.linalg.solve(np.eye(n)-P.T@P+1./n, b)
            flows = [(m-P)@u for m in matrices]
            verify("zero measured", close(np.mean(flows, axis=0), 0))
            verify("right correction", close(np.mean(
                [m.T@x for m, x in zip(matrices, flows)], axis=0), b))
            cost = np.mean([norm2(x) for x in flows])
            verify("flow work", close(cost, np.sum(b*u)))
            verify("flow bound", gap*cost <= norm2(a)+1e-10)
            R = rng.normal(size=n)
            S = rng.normal(size=n)
            h = np.mean([-(m@R)@a + (S-m@R)@x for m,x in zip(matrices, flows)], axis=0)
            verify("route", close(h, -R.sum()*a.mean(axis=0)))
            verify("other replicas", all(close((S-m@R).sum(), (S-R).sum()) for m in matrices))
    for n in (3, 4, 5, 6, 7, 8, 16):
        # Embedded 4-dimensional translation choices, deterministically frozen seed.
        b = int(8*log(2*n**4))+1
        w = rng.integers(n, size=(b,4))
        cnt = np.zeros((n,)*4)
        np.add.at(cnt, tuple(w.T), 1/b)
        eig = np.fft.fftn(cnt).real
        verify("translation gap", np.max(abs(eig.flat[1:])) <= .5)
    for n in (2, 4, 7, 10, 14, 44, 109):
        p = sum(np.eye(n)[rng.permutation(n)] for _ in range(32))/32
        P = np.eye(n)/2+(p+p.T)/4
        verify("sparse spectrum", np.linalg.eigvalsh(P)[-2] <= 1-1/128+1e-10)
        if n <= 10:
            for i in range(1, 1<<n):
                if i.bit_count()*2 > n:
                    continue
                d = np.array([(i>>j)&1 for j in range(n)])
                verify("sparse cut", d@p@(1-d) >= i.bit_count()/4)
    for n in range(2, 1000):
        x = 1/n
        verify("union exponent", 32*(.75*log(.75/x)+.25*log(.25/(1-x))) > 3+log(n))


def quat_inv(a):
    return a*np.array([1.,-1,-1,-1])


def quat(a,b):
    r = a[...,0:1]*b[...,0:1] - (a[...,1:]*b[...,1:]).sum(axis=-1,keepdims=True)
    v = a[...,0:1]*b[...,1:] + b[...,0:1]*a[...,1:] + np.cross(a[...,1:],b[...,1:])
    return np.concatenate((r,v),axis=-1)


def units(n):
    g = rng.normal(size=(n,4))
    return g/np.linalg.norm(g,axis=1)[:,None]


def swap(U,V,g,x,y,D):
    r = quat(quat(g[x],V),quat_inv(g[y]))
    s = quat(quat(quat_inv(g[x]),U),g[y])
    return np.where(D[:,None],r,U), np.where(D[:,None],s,V)


def energy(U,V,g,x,y):
    return np.sum((U-quat(quat(g[x],V),quat_inv(g[y])))**2,axis=1)


def frames():
    n = 12
    x,y = np.array([(i,(i+k)%n) for i in range(n) for k in (1,2)]).T
    for length in range(1, n+1):
        D = x<length
        inside = np.array([np.all(D[(x==i)|(y==i)]) for i in range(n)])
        for _ in range(16):
            U,V = units(len(D)),units(len(D))
            g = units(n)
            gb = np.where(inside[:,None],units(n),g)
            a,b = swap(U,V,g,x,y,D)
            c,d = swap(U,V,gb,x,y,D)
            u = quat(g,quat_inv(gb))
            v = quat(quat_inv(g),gb)
            h = quat(quat(quat_inv(u),g),v)
            verify("first gauge",close(a,quat(quat(u[x],c),quat_inv(u[y]))))
            verify("second gauge",close(b,quat(quat(v[x],d),quat_inv(v[y]))))
            verify("inverse at fixed points", close(h,quat(quat(gb,quat_inv(g)),gb)))
            verify("incidence",close(energy(c,d,h,x,y),energy(U,V,g,x,y)))
            verify("wrong frame",not close(energy(c,d,g,x,y),energy(U,V,g,x,y))
                   or not inside.any())
            for beta in (1,3,45,300):
                z = np.sqrt(beta*energy(a,b,g,x,y))
                verify("boundary variation",np.all(
                    (1+(z+2)**2)**1.5-(1+z*z)**1.5 <= 30*(1+z*z)))
    # exact count in a finite noncommuting group (quaternion units)
    G = np.concatenate((np.eye(4),-np.eye(4)),axis=0)
    x = np.array([0,1,2,3])
    y = np.array([1,2,3,0])
    D = x<2
    U = G[[1,4,6,2]]
    V = G[[5,7,6,3]]
    for p,q in product(range(8),repeat=2):
        gb = G[[p,1,q,3]]
        images=set()
        for r in range(8):
            g = G[[p,r,q,3]]
            c,d = swap(U,V,gb,x,y,D)
            h = quat(quat(gb,quat_inv(g)),gb)
            images.add(tuple(h[1]))
            verify("Q8 interior",np.array_equal(energy(c,d,h,x,y),energy(U,V,g,x,y)))
        verify("Q8 Haar",len(images)==8)

def tree():
    # Move a positive edge to its place in the axial tree path.
    for sizes in ((2,2,2,2), (2,3,4,3), (4,4,4,4), (4,3,2,5)):
        pts = list(product(*map(range,sizes)))
        cnt = Counter()
        total = Counter()
        for start in pts:
            for i in range(4):
                if start[i]+1 == sizes[i]:
                    continue
                for root in pts:
                    for j in range(i+1,4):
                        base = list(start[:j])+[0]+list(root[j+1:])
                        for at in range(min(root[j],start[j]),max(root[j],start[j])):
                            base[j]=at
                            cnt[i,j,tuple(base)]+=1
                            total[start,i,root]+=1
        verify("root averages",max(cnt.values()) <= max(sizes)*len(pts))
        verify("area of one path",max(total.values()) <= 3*max(sizes))
    for m in (16, 22, 49, 72, 106, 211):
        for r in range(1,m+1):
            verify("nested cuts", sum((r/1.5**l)**(1/3) for l in range(40)) <= 8*m**(1/3))
    for n in (3,4,10,21):
        for _ in range(20):
            m = np.linalg.qr(rng.normal(size=(4,4)))[0]
            sig = np.linalg.svd(m[1:,1:],compute_uv=False)
            verify("tangent", close(sig,[1,1,abs(m[0,0])]))
            verify("Hardy sign", 2*n**4-2*(n**4-1)>0)
    for n in range(1,50):
        for i in range(n+1):
            verify("wall cancellation",
                Fraction(5**(3*n),1)*Fraction(1,5**(3*(n-i)))==5**(3*i))


def audit():
    nums=[]
    for p in HERE.glob("*.md"):
        nums+=list(map(int,re.findall(r"\\tag\{BT(\d+)\}",p.read_text())))
        for link in re.findall(r"\]\(([^)]*)\)",p.read_text()):
            if not link.startswith(("http:", "https:", "#")):
                verify("links",(HERE/link.split("#")[0]).exists())
    verify("indices",sorted(nums)==list(range(1,38)))
def lean():
    root=HERE.parents[3]/"VerifiedCore"
    libs=sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Requires a local read-only Mathlib cache")
    env=dict(os.environ, LEAN_PATH=os.pathsep.join(str(p) for p in libs))
    res=subprocess.run(["elan","run","leanprover/lean4:v4.32.0","lean","-j2",
                        "-DwarningAsError=true","Audit.lean"],cwd=HERE,env=env,
                       check=True,text=True,stdout=subprocess.PIPE)
    assert "sorryAx" not in res.stdout
    print(res.stdout,end="")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser=argparse.ArgumentParser()
    parser.add_argument("--lean",action="store_true")
    args=parser.parse_args()
    for test in layer,route,frames,tree,audit:
        test()
    print("BT171",dict(checks),sum(checks.values()),flush=True)
    if args.lean:
        lean()
