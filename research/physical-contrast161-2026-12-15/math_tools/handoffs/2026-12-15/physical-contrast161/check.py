"""Finite algebra, colour geometry, exact rational plaquette tests and kernel checks for CT."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import re

import numpy as np

checks = Counter()


def verify(name, condition):
    a = np.asarray(condition)
    if not a.all():
        raise AssertionError((name, str(a)[:300]))
    checks[name] += a.size


def find_weights():
    # Small search over the first half of the even profile. Solve a 2 x 2
    # system for the odd lag differences and test all eight intervals.
    for a in product((1, 2, -1, -2), repeat=4):
        if a[0] != 1 or sum(a) or sum(Q(1, x) for x in a):
            continue
        w = a + a[::-1]
        if any(w[j-1] + w[j] == 0 for j in range(8)):
            continue
        phi = [Q(0)]
        for x in w:
            phi.append(phi[-1]+Q(1, x))
        f = [x*y for x, y in zip(w, phi)]
        u, v = [[f[(i+k)%8]-f[i-k] for i in range(8)] for k in (1, 3)]
        det = u[0]*v[1]-u[1]*v[0]
        if not det:
            continue
        b = (w[0]*v[1]-w[1]*v[0])/det
        c = (u[0]*w[1]-u[1]*w[0])/det
        if all(b*x+c*y == z for x, y, z in zip(u, v, w)):
            yield w, phi, b, c


theta, phi, c1, c3 = min(find_weights(), key=lambda z: abs(z[2])+abs(z[3]))


def th(t):
    i = int(t % 8)
    return Q(theta[i]) if t%1 else Q(theta[i]+theta[i-1], 2)


def ph(t):
    i = int(t % 8)
    return phi[i]+(t%1)/theta[i]


def w(t):
    return th(t)*ph(t)


def stencil():
    verify('profile', theta == (1,2,-1,-2,-2,-1,2,1))
    verify('slope', max(map(abs, phi)) == Q(3, 2) and phi[4] == phi[8] == 0)
    verify('shifts', (c1, c3) == (Q(8,9), Q(10,9)))
    for j in range(8):
        for offset in (Q(0), Q(1,5), Q(3,4)):
            t = j+offset
            verify("CT5-piece", th(t) == c1*(w(t+1)-w(t-1))+c3*(w(t+3)-w(t-3)))
    for L in (8, 16, 24, 32, 40, 56, 64, 128, 344):
        for b in range(2):
            total = Q(0)
            for i in range(L):
                t = Q(4*(2*i+b), L)
                total += th(t)
                verify("even-odd", th(t)==th(-t) and ph(t)==-ph(-t))
                verify("modulus", Q(1,2) <= abs(th(t)) <= 2 and abs(ph(t))<=Q(3,2))
                verify("gradient", abs(ph(t+Q(4,L))-ph(t)) <= Q(4,L))
                verify("CT5", th(t) == c1*(w(t+1)-w(t-1))+c3*(w(t+3)-w(t-3)))
            verify("zero-mean", total==0)


def colour(x,i):
    v = (0,2,3,1)[i]
    for j in range(4):
        if x[j]%2:
            v ^= i ^ j
    return v


def geometry():
    for L in (8,16,24,32,40,48,72,128):
        count=0
        for t in range(L):
            for i in range(4):
                z = Q(4*(2*t+int(i==0)), L)
                stars = []
                for j in range(4):
                    if j==i:
                        continue
                    for side in (1,-1):
                        zp = z + Q(side*4*int(j==0), L)
                        stars.append(th(zp))
                        verify("CT13-coeff", abs(w(zp)-th(zp)*ph(z))<=Q(8,L))
                if len(set(stars)) > 1:
                    count+=1
                    dist = min(abs(t-k*L//8) for k in (1,2,3,5,6,7))
                    verify("support", dist==0 and i!=0)
            for x3 in product((0,1),repeat=3):
                x=[t,*x3]
                for i in range(4):
                    for j in range(i):
                        y,z=x.copy(),x.copy()
                        y[i]=(y[i]+1)%L
                        z[j]=(z[j]+1)%L
                        verify("SC2",len({colour(x,i),colour(x,j),colour(y,j),colour(z,i)})==4)
        verify("support-count", count==18)


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def unit(q):
    d=1+dot(q,q)
    return [(2-d)/d]+[2*x/d for x in q]


def random_star():
    # Each of six staples can be set by its own opposite edge.
    rng = np.random.default_rng(970161)
    def point():
        return unit([Q(int(x),7) for x in rng.integers(-7,8,3)])
    count = 0
    for L in (16,24,72,96):
        for t in range(L):
            for mu in range(4):
                face = [Q(4*(2*t+int(mu==0)+sign*int(j==0)),L)
                        for j in range(4) if j!=mu for sign in (-1,1)]
                x,trial=point(),point()
                vec=[point() for _ in face]
                h = [sum(th(z)*v[i] for v,z in zip(vec,face)) for i in range(4)]
                axis = [a-b*dot(h,trial)/dot(h,h) for a,b in zip(trial,h)]
                new = [a-2*b*dot(axis,x)/dot(axis,axis) for a,b in zip(x,axis)]
                old_s = [1-dot(x,v) for v in vec]
                new_s = [1-dot(new,v) for v in vec]
                verify("sphere", dot(new,new)==1)
                verify("CT8-star", dot(old_s, map(th,face))==dot(new_s, map(th,face)))
                delta=abs(dot(old_s, map(w,face))-dot(new_s, map(w,face)))
                verify("CT13",delta<=Q(8,L)*(sum(old_s)+sum(new_s)))
                if len(set(map(th,face)))==1:
                    verify("unchanged",sum(old_s)==sum(new_s))
                elif sum(old_s)!=sum(new_s):
                    count+=1
    verify("changes-S",count>0)

def probability_and_spectrum():
    # Reflection-invariant distributions on short dihedral orbits with scalar
    # labels, then arbitrary fibre-preserving product kernels in each stratum.
    rng = np.random.default_rng(50681)
    m = 12
    vol = 8
    for _ in range(240):
        r = rng.integers(0, 30, size=(m, vol))
        s = np.stack([np.roll(y, k, axis=1)
                      for y in (r, r[:,::-1]) for k in range(vol)])
        y = s @ np.array(theta, float)
        o = s @ np.array([float(w(Q(2*i+1,2))) for i in range(vol)])
        scale = 10**rng.uniform(-1, 2)
        t = np.clip(o/scale, -1, 1)
        verify("CT6-prob",np.mean(np.abs(y)>4*scale)<=4*np.mean(t*t)+1e-12)
        verify("odd-mass", np.abs((t[:vol].sum(0)+t[vol:].sum(0))) < 1e-11)
        # self-adjoint PSD contraction fixing the first two coordinates
        # in weighted constant coordinates on two fibres
        val = np.repeat([1, 0], m//2)
        coeff = rng.random(m)
        coeff /= coeff.sum()
        def projection(tags):
            rows = np.sqrt(coeff[:,None]*coeff[None,:])*(tags[:,None]==tags[None,:])
            return rows/((tags[:,None]==tags[None,:])@coeff)[:,None]
        projs=[projection(val+2*rng.integers(0,2,m)) for _ in range(4)]
        hist = projs + projs[-2::-1]
        K = np.linalg.multi_dot(hist)
        eig,vec = np.linalg.eigh((K+K.T)/2)
        verify("PSD", (eig>=-1e-12)&(eig<=1+1e-12))
        B = np.sqrt(coeff[:,None]) * rng.standard_normal((m,4))
        weights = np.sum((vec.T@B)**2,axis=1)
        D = np.sum((1-eig)*weights)
        verify("product",D<=2*sum(np.sum((P@B-B)**2) for P in hist)+1e-11)
        window = rng.uniform(.001,.99)
        fix = eig>1-1e-12
        keep = (~fix)&(eig>=1-window)
        verify("window",weights[keep].sum() + D/window + 1e-10 >= weights[~fix].sum())
        for n in (0,1,2,5,32,57):
            C = np.sum(B*(np.linalg.matrix_power(K,n)@B))
            verify("CT15a", C >= np.sum(B**2)-n*D-1e-9)
            verify("CT15b", C >= weights[fix].sum()+(1-window)**n*weights[keep].sum()-1e-9)


def variants():
    # Check the one-face normalization and the exact residue-class projection
    # in independent finite laws with non-uniform single-coordinate weights.
    rng = np.random.default_rng(3161)
    for n in range(3,15):
        for b0 in (1, 2, 11, 12, n**4, 2*n**5):
            b = Q(b0)
            h = rng.random(n)*6
            c = rng.uniform(-1, 1)
            h0 = (h[0]**2+b0**2+2*h[0]*b0*c)**.5
            old = 6*n-sum(h)
            d = 6*n+float(b)-sum(h[1:])-h0
            verify("face-span", old-1e-8<=d<=old+12+1e-8)
            verify("face-density", h0+1e-8>=b0-6)
        for q in (2,3,4):
            p = rng.integers(1,20,n+2)
            mass = [Q(int(x),int(p.sum())) for x in p]
            z = np.array(mass,object)
            residue = np.arange(n+2)%q
            cells = [[j for j in range(n+2) if j%q==i%q] for i in range(n+2)]
            R = np.array([[mass[j]/sum(mass[k] for k in row)
                          if j in row else Q(0) for j in range(n+2)] for row in cells],object)
            verify("modulus-stationary", z @ R == z)
            verify("modulus-proj", R @ R == R)
            verify("modulus-balance",z[:,None]*R == z[None,:]*R.T)
            verify("modulus-update",np.all((R==0)|(residue[:,None]==residue[None,:])))
            vals = np.arange(n+2,dtype=object)
            drift = z @ ((vals - R @ vals)**2)
            motion = sum(z[i]*R[i,j]*(i-j)**2
                         for i,j in product(range(n+2),repeat=2))
            verify("CT20-independent",motion==2*drift and motion>0)
            r = np.array([sum(mass[i::q]) for i in range(q)],dtype=object)
            law = np.array([Q(1)]+[Q(0)]*(q-1),dtype=object)
            for k in range(1,9):
                law = sum(r[i]*np.roll(law,i) for i in range(q))
                verify("CT19-independent", sum(abs(a-Q(1,q)) for a in law)
                       <=2*(1-q*min(r))**k)


def local_links():
    md = Path(__file__).resolve().with_name("README.md")
    for link in re.findall(r'\]\(([^)#]+)(?:#[^)]*)?\)',md.read_text()):
        if '://' not in link:
            verify("crossref", (md.parent/link).is_file())


if __name__ == "__main__":
    stencil()
    geometry()
    random_star()
    probability_and_spectrum()
    variants()
    local_links()
    print("CT checked", sum(checks.values()), "comparisons", sorted(checks.items()))
