#!/usr/bin/env python3
"""Offline checks for ND1–66. Uses existing read-only Lean caches if requested."""
import argparse
from fractions import Fraction as Rat
from itertools import combinations, product
from math import asinh, cos, erf, exp, log, pi, sin, sqrt, tanh
import os
from pathlib import Path
import random
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261217171)
R = random.Random(20261217171)
ERR = {}
COUNT = {}


def check(name, truth):
    if not truth:
        raise AssertionError((name, COUNT.get(name)))
    COUNT[name] = 1 + COUNT.get(name, 0)


def near(name, observed, expected, tol=4e-10):
    a, b = np.asarray(observed), np.asarray(expected)
    err = float(np.max(np.abs(a-b)) / max(1., float(np.max(np.abs(b)))))
    if not err <= tol:
        raise AssertionError((name, err, observed, expected))
    ERR[name] = max(ERR.get(name, 0.), err)


def quat(u, v):
    a, x = u[..., :1], u[..., 1:]
    b, y = v[..., :1], v[..., 1:]
    return np.concatenate([a*b-np.sum(x*y, axis=-1, keepdims=True),
                           a*y+b*x+np.cross(x, y)], axis=-1)


def inv(u):
    return u*np.array([1., -1., -1., -1.])


def wilson():
    # Positive links indexed by origin. t=2,6 separators of an 8^4 circle.
    L = 8
    shape = (L,)*4
    grid = np.indices(shape)
    t = grid[0]
    t1, t2 = L//4, 3*L//4
    field = RNG.normal(size=shape+(4, 4))
    field /= np.linalg.norm(field, axis=-1, keepdims=True)
    cut = (t == t1) | (t == t2)
    half = (t >= t1) & (t < t2)
    c = np.zeros(shape+(4,), dtype=int)
    for i in range(4):
        # c_i = M i + sum_j (x_j mod 2) (i+j) in F_2^2.
        x, y = i//2, i%2
        c[..., i] = 2*y+(x ^ y)
        for j in range(4):
            c[..., i] ^= (grid[j] % 2)*(i ^ j)
    used = [set() for _ in range(2)]
    for i, j in combinations(range(4), 2):
        colors = np.stack([c[..., i], np.roll(c[..., j], -1, i),
                           np.roll(c[..., i], -1, j), c[..., j]], axis=-1)
        check("SC2 all faces", np.all(np.sort(colors, axis=-1) == np.arange(4)))
        # Incidence for the four oriented links, verify disjoint interiors.
        for z in range(L):
            for u, a in ((z, i), ((z+(i == 0)) % L, j),
                         ((z+(j == 0)) % L, i), (z, j)):
                if a != 0 and u in (t1, t2):
                    continue
                used[int(t1 <= z < t2)].add((u, a))
    check("ND37 interiors", not (used[0] & used[1]))
    check("ND37 boundary count", len(used[0] | used[1]) == 4*L-6)
    # A at layers 1,7, A' at 3,5, retain two more cut layers 2,6.
    private = c == 0
    private[..., 1:] &= ~(cut | (t % 2 == 1))[..., None]
    check("SC20 four layers", private.sum() >= L**4//3)

    def halves(U):
        A = B = total = 0.
        for i, j in combinations(range(4), 2):
            v, w = U[..., i, :], U[..., j, :]
            P = quat(quat(v, np.roll(w, -1, i)),
                     inv(quat(w, np.roll(v, -1, j))))
            S = 1-P[..., 0]
            part = np.where((i != 0) & cut, .5, half)
            A += np.sum(S*part)
            B += np.sum(S*(1-part))
            total += S.sum()
        return A, B, total

    def reflect(U):
        V = U[(2*t1-np.arange(L)) % L].copy()
        V[..., 0, :] = inv(U[(2*t1-np.arange(L)-1) % L, ..., 0, :])
        return V

    a, b, s = halves(field)
    near("ND37 half charges", a+b, s)
    flipped = reflect(field)
    near("ND37 reflection", halves(flipped), [b, a, s])
    near("ND37 fixed cuts", flipped[cut][:, 1:], field[cut][:, 1:])
    near("ND37 involution", reflect(flipped), field)
    # Change a batch of non-coplanar edges without altering any of the four slices.
    altered = field.copy()
    factors = np.ones(shape+(4,), dtype=float)
    factors[private] = -1
    altered *= factors[..., None]
    # Compare the full-color flip and a partial flip plus its complement.
    comp = field*np.where(((c == 0) & (~private))[..., None], -1., 1.)
    allzero = field*np.where((c == 0)[..., None], -1., 1.)
    near("SC9 whole color", halves(allzero)[2]+s, 12*L**4)
    near("SC9 split color", halves(altered)[2]+halves(comp)[2], 12*L**4)
    print("8^4 quaternion lattice, 24576 plaquettes, two cuts and four read layers")


def stein():
    # Complex exponentials test the scalar Gaussian Stein formula exactly
    # up to one-dimensional quadrature. No Wilson CLT is assumed here.
    u, w = np.polynomial.legendre.leggauss(150)
    u, w = (u+1)/2, w/2
    v = 4.5
    for z, c, k in product((-11., -1., 0., .8, 7.), (-3., 1.5),
                           (0., .03, .76, 1., 3., 8.)):
        F = np.exp(1j*k*(c+u*z)-.5*k*k*(1-u*u)*v)
        H = w@(1j*k*F)
        Hz = w@(-k*k*u*F)
        Hc = w@(-k*k*F)
        near("ND7 Stein", z*H-v*Hz,
             np.exp(1j*k*(c+z))-np.exp(1j*k*c-.5*k*k*v))
        check("ND7 derivatives", abs(z*H) <= 2.00001 and abs(Hz) <= 4/v+1e-8
              and abs(Hc-Hz) <= 2*log(2)/v+1e-8)
    # Euclidean torus with a nonproduct potential, off-diagonal derivatives
    # and a nontrivial projection on rows. Ricci term vanishes on this test.
    n = 80
    x, y = np.mgrid[:n, :n]*2*pi/n
    V = .3*np.sin(x-y)+.7*np.cos(x)+.4*np.cos(2*y)
    def grad(A, i):
        freq = np.fft.fftfreq(n, d=1/n)
        return np.fft.ifft(np.fft.fft(A, axis=i)*1j*(freq[:, None] if not i
                           else freq[None, :]), axis=i).real

    def div(A):
        return sum(grad(A[i], i)-A[i]*grad(V, i) for i in range(2))

    for p, q in ((0, 1), (1, 0), (1, 1)):
        B = [p*(np.cos(x+y)+.2*np.sin(3*x)), q*(np.sin(x+2*y)+.3*np.cos(3*y))]
        Z = -div(B)
        D = [sum(B[i]*grad(B[j], i) for i in range(2)) for j in range(2)]
        b = sum(grad(B[j], i)*grad(B[i], j)+B[i]*B[j]*grad(grad(V, i), j)
                for i, j in product(range(2), repeat=2))
        near("ND5 weighted divergence", sum(B[i]*grad(Z, i) for i in range(2)),
             b-div(D))
        near("ND4/5 divergence square", np.mean(Z**2*np.exp(-V)), np.mean(b*np.exp(-V)))
    print("ND4–8 Gaussian Stein interpolation and projected weighted divergence")


def spectral():
    for N in (3, 8, 15, 28):
        for _ in range(10):
            mu = RNG.uniform(size=N)**4
            mu /= mu.sum()+.2
            V = np.linalg.qr(RNG.normal(size=(2*N, 2*N)))[0][:, :R.randrange(2*N)]
            E = V@V.T
            H = E[:N, :N]
            B = np.vstack((np.diag(np.sqrt(mu)), np.zeros((N, N))))
            projected = E@B
            eta = np.linalg.eigvalsh(projected.T@projected)[::-1]
            defect = np.linalg.norm(B-projected)**2
            near("ND11 loss", defect, mu.sum()-eta.sum())
            eig = np.linalg.eigvalsh(H)
            for r in range(N+1):
                top = np.sort(mu)[::-1][:r].sum()
                gap = mu.sum()-top-eta[r:].sum()
                check("ND13 weighted rank", -1e-10 <= gap <= defect+1e-10)
                for alpha in (.001, .25, .5, .9):
                    rank = (eig >= 1-alpha).sum()
                    check("ND12 conditional rank", rank > r or
                          mu.sum()-top <= defect/alpha + 1e-10)
    print("ND11–13 conditional Gram, exact weighted tails and simultaneous subspaces")


def histograms():
    for _ in range(45):
        M, n = R.randrange(3, 8), R.randrange(3, 17)
        u = np.array([[R.randrange(0, 11) for _ in range(n)] for _ in range(M)],
                     dtype=np.int64)
        p = u.sum(axis=1)
        mass = u.sum()
        w = u.sum(axis=0)
        cw = np.convolve(w, w)
        c = np.zeros(2*n-1, dtype=np.int64)
        for a, b in product(range(n), repeat=2):
            c[a+b] = max(c[a+b], min(w[a], w[b]))
        level_sum = 0
        for t in range(int(w.max())):
            D = [i for i, val in enumerate(w) if val > t]
            level_sum += len({i+j for i, j in product(D, repeat=2)})
        check("ND20 layer cake", sum(c) == level_sum)
        b = np.array([2*np.convolve(u[i], u[j]) for i, j in combinations(range(M), 2)])
        same = sum(np.convolve(row, row) for row in u)
        check("pair normalization", np.array_equal(b.sum(axis=0)+same, cw)
              and cw.sum() == mass**2)
        drift = np.abs(np.diff(np.pad(b, ((0, 0), (2, 2))), n=2, axis=1)).sum()
        diff = np.abs(np.diff(np.pad(u, ((0, 0), (1, 1))), axis=1)).sum(axis=1)
        check("ND31 derivative cost", drift <=
              sum(2*diff[i]*diff[j] for i, j in combinations(range(M), 2)))
        ordered = np.argsort(b, axis=0)[::-1]
        # Integral of a tent on its centered Voronoi cell, times eight.
        centered = 6*np.pad(b, ((0, 0), (1, 1))) + np.pad(b, ((0, 0), (2, 0))) + \
                   np.pad(b, ((0, 0), (0, 2)))
        for r in range(1, len(b)+1):
            best = np.take_along_axis(b, ordered[:r], axis=0).sum(axis=0)
            captured = np.take_along_axis(centered[:, 1:-1], ordered[:r], axis=0).sum()
            check("ND21 pointwise", np.all(best <= np.minimum(cw, 4*r*p.max()*c)))
            check("ND31 centered lists", 0 <= 8*best.sum()-captured <= drift)
        for j, k in combinations(range(M), 2):
            check("ND15 convolution", np.all(np.convolve(u[j], u[k]) <= (p[j]+p[k])*c))
    for N in (6, 15, 33, 103):
        # Equal-spaced modes versus a unique sum for each unordered pair.
        for T in ([31*i for i in range(N)], [4*N*N*i+i*i for i in range(N)]):
            sums = [u+v for i, u in enumerate(T) for v in T[i:]]
            if T[1] == 31:
                check("arithmetic modes", len(set(sums)) == 2*N-1)
            else:
                check("Sidon", len(set(sums)) == N*(N+1)//2)
    print("ND15–21,29–31 exact integer sums, truncated layers, tent lists, Sidon controls")



def gaussian_binning():
    # Quantized half-carry under the Gaussian surrogate for the original action.
    for width in (.125, .5, 1.):
        m = np.arange(-int(18/width), int(18/width)+1)
        for center in (.117, -.77, .391):
            for t in np.arange(45)/45:
                pdf = np.exp(-.5*((width*(m+t)-center)/1.5)**2)/(1.5*sqrt(2*pi))
                check("ND22 wrapped density", .99 < width*pdf.sum() < 1.01)
        for t in (-2*width, -.7*width, .1*width, 2*width):
            x = np.linspace(-38., 38., 30001)
            norm = sqrt(18*pi)
            potential = (-(x+t)**2+x*x/2)/9
            exact = exp(t*t/9)
            near("ND22 shifted second moment", np.exp(potential).sum()*(x[1]-x[0])/norm,
                 exact)
    x = np.linspace(-35, 35, 160001)
    for width in (.125, .5, 1.):
        endpoints = np.array([np.exp(-.5*((x-u)/3)**2)/sqrt(18*pi) for u in (-width,width)])
        maxpdf = np.where(np.abs(x)<width, 1/sqrt(18*pi), endpoints.max(axis=0))
        minpdf = endpoints.min(axis=0)
        near("ND24 upper", (x[1]-x[0])*maxpdf.sum(), 1+2*width/sqrt(18*pi), 2e-8)
        near("ND24 lower", (x[1]-x[0])*minpdf.sum(), 1-erf(width/(3*sqrt(2))), 2e-8)
    print("ND22–24 conditional Gaussian carry, weighted moments, density envelopes")


def filter_reconstruction():
    # Fourier convention f(z)=sum_k fhat[k] exp(2*pi*i*k*z/N).
    # Periodic test signal exactly below the Nyquist plateau of ND35.
    N = 128
    k = np.arange(-30, 31)
    x = np.arange(12*N)/12
    c = np.arange(N)+.5
    for width in (.125, .5, 1.):
        fhat = np.empty(len(k), dtype=complex)
        fhat[30] = 1
        fhat[31:] = RNG.normal(size=30)/100+1j*RNG.normal(size=30)/100
        fhat[:30] = fhat[31:][::-1].conj()
        # Exact box integrals from endpoints, independent of the sinc filter.
        w = np.ones(N, dtype=complex)*width
        for j, a in zip(k, fhat):
            if j:
                freq = 2j*pi*j/N
                w += width*a*np.diff(np.exp(freq*np.arange(N+1)))/freq
        near("ND35 real boxes", w.imag, np.zeros(N))
        check("ND35 positive signal", w.real.min() > 0)
        raw = np.exp(-2j*pi*np.outer(k,c)/N)@w/(N*width)
        recovered = raw/np.sinc(k/N)
        near("ND35 frequency recovery", recovered, fhat)
        basis = np.exp(2j*pi*np.outer(x,k)/N)
        near("ND35 physical values", basis@recovered, basis@fhat)
    # Ordinary radial law of an SU(2) link, convolved in disjoint batches.
    # Check the discrete distributional derivative split in ND33.
    for k in (2, 3, 4, 6, 7):
        batches = []
        for s in np.linspace(2., 6., k):
            z = np.arange(.1, 2*s, .2)
            q = np.exp(-z)*np.sqrt(z*(2*s-z))
            q /= q.sum()
            check("SC11 unimodal", np.min(q[1:-1]**2-q[:-2]*q[2:]) >= -1e-15)
            batches.append(q)
        orig, diff = np.ones(1), np.ones(1)
        for v in batches:
            orig = np.convolve(orig, v)
            diff = np.convolve(diff, np.diff(np.pad(v, (1,1))))
            near("ND33 one peak TV", np.abs(np.diff(np.pad(v, (1,1)))).sum(), 2*v.max())
        near("ND33 k differences", diff, np.diff(np.pad(orig,(k,k)),n=k))
    print("ND32–36 positive test signal recovered from cell integrals, SU(2) radial batches")


def two_halves():
    # Exact cut-state model with independent halves and rational probabilities.
    for K in (2, 3, 5, 7):
        Q = [[Rat(x, 50) for x in (4+a, 8, 9-a, 6, 14, 9)] for a in range(K)]
        p = [Rat(1,K)]*K
        a = [sum(p[j]*Q[j][i] for j in range(K)) for i in range(6)]
        b = [[sum(p[j]*Q[j][s]*Q[j][t] for j in range(K))
              for s in range(6)] for t in range(6)]
        collision = sum(b[j][j] for j in range(6))
        close = sum(b[i][j] for i,j in product(range(6),repeat=2) if abs(i-j) <= 1)
        check("ND39 difference", collision <= close <= 3*collision)
        check("ND45 trace", sum(b[j][j]/a[j] for j in range(6)) ==
              sum(p[j]*Q[j][s]**2/a[s] for j,s in product(range(K),range(6))))
        for row in Q:
            sums = [sum(row[s]*row[t] for s,t in product(range(6),repeat=2) if s+t == u)
                    for u in range(11)]
            check("ND40 exact CS", max(sums) <= sum(x*x for x in row))
        for order in (1, 2):
            cov = sum(i**order*j**order*b[i][j] for i,j in product(range(6),repeat=2))
            m = sum(i**order*a[i] for i in range(6))
            check("ND49 shared shift", cov-m*m ==
                  sum(p[j]*(sum(i**order*Q[j][i] for i in range(6))-m)**2
                      for j in range(K)))
    # Quantization and list estimates on four halves, including nonzero carry.
    for _ in range(16):
        K, n = 7, 21
        q = RNG.uniform(size=(K,n))**5
        q /= q.sum(axis=1,keepdims=True)
        p = RNG.uniform(.65,1,size=K)
        p /= p.sum()
        m = np.zeros((K,6))
        for i, j in product(range(K),range(n)):
            m[i,j//4] += q[i,j]
        col = (m**2).sum(axis=1)
        tr = (p@(m*m)/(p@m)).sum()
        half = np.array([np.convolve(r,r) for r in q])
        raw = np.array([2*p[i]*p[j]*np.convolve(half[i],half[j])
                        for i,j in combinations(range(K),2)])
        tbl = np.array([raw[:,i:i+4].sum(axis=1) for i in range(0,raw.shape[1],4)]).T
        marginal = p@half
        full = np.convolve(marginal,marginal)
        F = np.array([full[i:i+4].sum() for i in range(0, len(full),4)])
        for r in range(1, K):
            D = np.sort(tbl,axis=0)[::-1][:r].sum()
            for t in col:
                bd = 2*p[col>t].sum()+np.minimum(F,6*r*t*p.max()**2).sum()
                check("ND41 true carry", D <= bd+1e-11)
            for x in (1.,2.,5.):
                check("ND46 trace bound", D <= 4*tr/x+8*r*x**4*p.max()**2+1e-11)
    print("ND37–49 exact cut table, conditional heat capacity and four-half carry")


def regression():
    # P is a resolvent of a reversible Laplacian with nonuniform rates.
    for n, h, G in ((12, 4, 3), (16, 5, 7), (21, 7, 5)):
        rng = np.random.default_rng(n)
        b = np.diff(np.eye(n),axis=0)*rng.uniform(.4,2.,size=(n-1,1))
        H = b.T@b
        lab = np.eye(h)[np.arange(n)%h]
        idx = np.arange(n)%G
        W = np.eye(G)[idx]
        for m in (1., 40., 5000.):
            P = np.linalg.inv(np.eye(n)+m*H)
            R = np.eye(n)-P
            bstar = np.linalg.lstsq(W[:,:-1].T@R@W[:,:-1], W[:,:-1].T@R@lab,
                                    rcond=None)[0]
            r = lab-W[:,:-1]@bstar
            d = np.sum(r*(R@r))/n
            near("DK17 ND51 conditional centering", W.T@R@r, np.zeros((G,h)))
            v, M = np.linalg.eigh(P)
            Q = (M*np.sqrt(v))@M.T
            near("ND54 hidden square", Q@Q, P)
            check("ND54 Markov square root", Q.min() >= -1e-13)
            near("ND54 return", np.sum((Q@lab)**2)/n, np.sum(lab*(P@lab))/n)
            # Dynamic program for the actual start/end labels and a fresh field
            # sampled conditional on the endpoint bin. Track first/second moments.
            mass = W.sum(axis=0)/n
            prev = np.zeros((G,h))
            full = np.zeros(G)
            for k in range(1,7):
                prob = mass[idx,None]*P/W.sum(axis=0)[idx,None]
                diff = r[:,None,:]-r[None,:,:]
                first = prev[idx,:]/mass[idx,None]
                second = full[idx]/mass[idx]
                charge = second[:,None]+(diff**2).sum(axis=2)+2*(diff*first[:,None,:]).sum(axis=2)
                full = ((prob*charge).sum(axis=0))@W
                prev = W.T@((first[:,None,:]+diff)*prob[:,:,None]).sum(axis=0)
                mass = prob.sum(axis=0)@W
                near("ND53 martingale", full.sum(), 2*k*d)
                near("ND53 equilibrium", mass, W.sum(axis=0)/n)
    check("ND54 survival budget", Rat(1,4096)+Rat(2,1024)+Rat(1,256)<Rat(1,128))
    print("DK17, ND50–56 exact transition sums through six steps of the scalar chain")


def controls():
    v, w = 1/tanh(pi/32), 1/tanh(3*pi/32)
    aff = 4*v*w/(v+w)**2
    check("compact U1", .759 < aff < .760 and .437 < aff**3 < .439)
    for n, aspect in product((128, 1024), (1, 64)):
        d = 4*sin(pi/(n*aspect))**2
        den = sum((1+cos(pi*j/2))/(d+4*sin(pi*j/n)**2) for j in range(n))
        r = (2/d)/den
        E = 2*n*asinh(sin(pi/(n*aspect)))
        check("Maxwell energy", abs(E-2*pi/aspect) <= 24/n**2)
        check("Maxwell slices", (0 < r < .67) if aspect == 1 else (.999 < r < 1))
        near("ultraviolet modes", 8*sin(pi/4)**2, 4.)
    check("Banks–Zaks", Rat(2)-40*Rat(1,20) == 0)
    check("fixed thermal edge", Rat(1,2**20)<Rat(1,10**6))
    beta, L = 16., 1024.
    corr = lambda t: (1-L**-2)*exp(-t/beta) + L**-2*exp(-t/L**2)
    check("spurious beta mass", log(corr(0)/corr(1)) > .0624
          and log(corr(512)/corr(513)) < 1e-6)
    for v in (1,10,10**4):
        check("ND48 contrast", .5 < erf(1/(2*sqrt(v)))*sqrt(v) < .57)
    print("compact U(1), Maxwell, matter, fixed thermal edge, ultraviolet and beta controls")


def lean():
    root = HERE.parents[3]/"VerifiedCore"
    libs = sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("read-only Mathlib caches not found")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(str(p) for p in libs))
    subprocess.run(["elan", "run", "leanprover/lean4:v4.32.0", "lean", "-j2",
                    "-DwarningAsError=true", "Audit.lean"], cwd=HERE, env=env, check=True)
    print("Lean 4.32.0 finite algebra passed with warnings as errors")


def sensor_capacity():
    # A maximum flow on equal-radius intervals can be found greedily:
    # match the first available s,t, discarding one only if too far left.
    def matching(x, y, r):
        a, b = list(x), list(y)
        total, i, j = 0, 0, 0
        while i < len(a) and j < len(b):
            if a[i] == 0 or i+r < j:
                i += 1
            elif b[j] == 0 or j+r < i:
                j += 1
            else:
                v = min(a[i], b[j])
                total += v
                a[i] -= v
                b[j] -= v
        return total
    for n in (3, 4, 7, 8):
        for _ in range(12):
            x = [R.randrange(15) for _ in range(n)]
            y = [R.randrange(15) for _ in range(n)]
            a = [v*sum(y) for v in x]
            b = [v*sum(x) for v in y]
            for r in range(4):
                residual = sum(a)-matching(a,b,r)
                loss = 0
                for D in product((False,True), repeat=n):
                    cut = sum(v for i,v in enumerate(a) if D[i])
                    cut -= sum(v for j,v in enumerate(b) if any(D[max(0,j-r):j+r+1]))
                    loss = max(loss,cut)
                check("ND63 scalar flow", loss == residual)
    for m in range(3,10):
        q = RNG.uniform(size=(m,17))**4
        q /= q.sum(axis=1,keepdims=True)
        a = q.mean(axis=0)
        joint = q.T@q/m
        for k in (3, 7, 13, 17):
            tr = np.sum(np.diag(joint)[:k]/a[:k])
            ds = tr-a[:k].sum()
            near("ND65 conditional trace", ds,
                 np.mean(np.sum((q[:,:k]-a[:k])**2/a[:k],axis=1)))
            check("ND65 conditional TV", np.mean(np.abs(q-a).sum(axis=1)) <=
                  sqrt(ds)+2*a[k:].sum()+1e-12)
    print("ND60–66 finite capacity cuts and conditional half-bin discrepancies")


def hidden_set():
    # S is a uniform r-subset and the visible energy encodes S minus
    # the uniform active label j. Refresh j inside S or (rarely) refresh S.
    for M in (5, 7, 8):
        for r in (2, 3, 4):
            states = [(S,j) for S in combinations(range(M),r) for j in S]
            obs = [tuple(v for v in S if v != j) for S,j in states]
            labels = np.eye(M)[[j for S,j in states]]
            b = -np.array([[int(j in T) for j in range(M)] for T in obs])
            invariant = labels-b
            for T in set(obs):
                mask = [i for i,x in enumerate(obs) if x == T]
                check("hidden posterior", len(mask) == M-r+1)
                near("hidden active labels", labels[mask].mean(axis=0).max(), 1/(M-r+1))
            blocks = len(states)//r
            C = np.kron(np.eye(blocks),np.ones((r,r))/r)
            near("hidden invariant", C@invariant, invariant)
            eps = 1e-6
            for m in (1,10,100):
                P = C/(1+m*eps) + (np.eye(len(states))-C)/(1+m*(1+eps))
                P += (1-1/(1+m*eps))/len(states)
                ret = np.sum(labels*(P@labels))/len(states)
                exact = 1/M+(1/r-1/M)/(1+m*eps)+(1-1/r)/(1+m*(1+eps))
                near("hidden return",ret,exact)
                check("hidden small residual",
                      np.sum(invariant*(invariant-P@invariant))/len(states) <= m*eps*r+1e-12)
    print("ND52 sharpness model, active labels and hidden r-subset")



def _rows(rows, width):
    if not isinstance(rows, list) or not rows:
        raise ValueError("a nonempty array of positive count rows is required")
    for row in rows:
        if not isinstance(row, list) or len(row) != width or \
                any(type(x) is not int for x in row) or row[-1] <= 0:
            raise ValueError("expected integer rows with a strictly positive final count")
        yield row


def _cover(w, eps):
    # Shortest consecutive covering interval over occupied bins.
    total = sum(w.values())
    target = total*(1-eps)
    bins = sorted(w)
    i, mass, width = 0, 0, bins[-1]-bins[0]+1
    for s in bins:
        mass += w[s]
        while mass-w[bins[i]] >= target:
            mass -= w[bins[i]]
            i += 1
        if mass >= target:
            width = min(width, s-bins[i]+1)
    heavy, mass = [], 0
    for s, val in sorted(w.items(),key=lambda sv: (-sv[1],sv[0])):
        heavy.append(s)
        mass += val
        if mass >= target:
            break
    return width, heavy


def _deficit(v, w, radius):
    # v count of a single label, w all labels. Both rows have been
    # scaled to the common mass sum(v)*sum(w) before the greedy match.
    n, p = sum(w.values()), sum(v.values())
    a = [[s,z*n] for s,z in sorted(v.items())]
    b = [[s,z*p] for s,z in sorted(w.items())]
    i = j = kept = 0
    while i < len(a) and j < len(b):
        if a[i][0]+radius < b[j][0]:
            i += 1
        elif b[j][0]+radius < a[i][0]:
            j += 1
        else:
            k = min(a[i][1],b[j][1])
            a[i][1] -= k
            b[j][1] -= k
            kept += k
            i += int(not a[i][1])
            j += int(not b[j][1])
    return n*p-kept


def scalar_table(data, r=1, radius=1, eps=Rat(1,100)):
    """Evaluate fixed unit bins. All returned fractions are exact on counts."""
    from collections import defaultdict
    from heapq import nlargest
    if not (isinstance(data, dict) and set(data) <= {"single","labels","halves"}
            and (("single" in data) != ("labels" in data))):
        raise ValueError("provide exactly one of single or labels and optionally halves")
    if r < 1 or radius < 0 or not 0 < eps < 1:
        raise ValueError("require size >= 1, radius >= 0, and 0 < epsilon < 1")
    w = defaultdict(int)
    labels = defaultdict(lambda: defaultdict(int))
    if "single" in data:
        for s,z in _rows(data["single"],2):
            w[s] += z
    else:
        for j,s,z in _rows(data["labels"],3):
            w[s] += z
            labels[j][s] += z
    n = sum(w.values())
    N, heavy = _cover(w,eps)
    c, W = defaultdict(int), defaultdict(int)
    for s,x in w.items():
        for t,y in w.items():
            W[s+t] += x*y
            c[s+t] = max(c[s+t],min(x,y))
    report = {"count":n, "eps":str(eps), "occupied":len(w),
              "N_interval":N, "N_arbitrary":len(heavy),
              "K_integer":str(Rat(sum(c.values()),n)),
              "A_eps":str(sum(min(Rat(W[k],n*n),eps*Rat(c[k],n)) for k in W))}
    if labels:
        pair = defaultdict(list)
        for i,j in combinations(labels,2):
            values = defaultdict(int)
            for s,x in labels[i].items():
                for t,y in labels[j].items():
                    values[s+t] += 2*x*y
            for k,z in values.items():
                pair[k].append(z)
        p = [sum(v.values()) for v in labels.values()]
        D = Rat(sum(sum(nlargest(r,row)) for row in pair.values()),n*n)
        miss = Rat(sum(_deficit(v,w,radius) for v in labels.values()),n*n)
        report.update({"observed_labels":len(labels), "size":r,
                       "equal":str(Rat(sum(x*x for x in p),n*n)),
                       "D_integer":str(D), "radius":radius,
                       "coupling_deficit":str(miss),
                       "A_4rpmax":str(Rat(sum(min(W[k],4*r*max(p)*c[k]) for k in W),n*n))})
    if "halves" in data:
        a, diag = defaultdict(int), defaultdict(int)
        for s,t,z in _rows(data["halves"],3):
            a[s] += z
            a[t] += z
            if s == t:
                diag[s] += 2*z
        Nh = sum(a.values())
        _, D = _cover(a,eps)
        mass = Rat(sum(a[s] for s in D),Nh)
        tr = sum((Rat(diag[s],a[s]) for s in D),Rat(0))
        kap = Rat(sum(diag.values()),Nh)
        report.update({"half_count":Nh//2, "kappa":str(kap),
                       "N_kappa":str(N*kap), "retained_half_mass":str(mass),
                       "trace":str(tr),"trace_minus_mass":str(tr-mass)})
    return report


def table_checks():
    sample = {"labels":[[0,0,1],[1,1,1],[2,2,1],[3,3,1]],
              "halves":[[0,0,1],[0,1,1],[1,0,1],[1,1,1]]}
    report = scalar_table(sample)
    check("table equal", report["equal"] == "1/4")
    check("table sumset", report["K_integer"] == "7/4")
    check("table list", report["D_integer"] == "5/8")
    check("table coupling", report["coupling_deficit"] == "3/8")
    check("table half", report["N_kappa"] == "2" and report["trace_minus_mass"] == "0")
    for _ in range(80):
        m, n = R.randrange(2,6), R.randrange(3,14)
        w = [[j,7*i*i+1,R.randrange(1,25)] for j,i in product(range(m),range(n))]
        e = Rat(1,R.randrange(2,10))
        r = R.randrange(1,5)
        data = {"labels":w}
        rep = scalar_table(data,r,r,e)
        check("table layer", Rat(rep["D_integer"]) <= Rat(rep["A_4rpmax"]))
        bins = {s:sum(z for j,t,z in w if t == s) for _,s,_ in w}
        N = min(t-s+1 for s in bins for t in bins if s<=t and
                sum(bins[i] for i in bins if s<=i<=t) >= (1-e)*sum(bins.values()))
        check("table interval", rep["N_interval"] == N)
    print("ND17,20,27,39,45,63 exact sparse integer table reader")



if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    parser.add_argument("--table",type=Path)
    parser.add_argument("--size",type=int,default=1)
    parser.add_argument("--radius",type=int,default=1)
    parser.add_argument("--epsilon",default="1/100")
    options = parser.parse_args()
    if options.table is not None:
        import json
        try:
            data = json.loads(options.table.read_text(encoding="utf-8"))
            report = scalar_table(data, options.size, options.radius, Rat(options.epsilon))
        except (OSError, ValueError, ZeroDivisionError) as error:
            parser.error(str(error))
        print(json.dumps(report, sort_keys=True, indent=2))
        if options.lean:
            lean()
        raise SystemExit(0)
    if not __debug__:
        raise RuntimeError("run without -O")
    wilson()
    stein()
    spectral()
    histograms()
    gaussian_binning()
    filter_reconstruction()
    two_halves()
    regression()
    table_checks()
    hidden_set()
    sensor_capacity()
    controls()
    print("comparisons:", sum(COUNT.values()),
          "max scaled numerical residual %.3g (%s)" % (max(ERR.values()), max(ERR,key=ERR.get)))
    if options.lean:
        lean()
