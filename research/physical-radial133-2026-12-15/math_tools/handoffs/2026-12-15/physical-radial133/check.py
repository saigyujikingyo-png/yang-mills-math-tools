"""Checks for radial switch obstructions. Needs only numpy and Python."""
from fractions import Fraction as F
from itertools import product
from math import log, exp, sqrt
from pathlib import Path
from random import Random
import re

import numpy as np

rng = Random(133331)
npg = np.random.default_rng(7133731)


def links():
    doc = Path(__file__).with_name("README.md")
    text = doc.read_text(encoding="utf-8")
    for path in re.findall(r"\]\(([^()]*?\.md)\)", text):
        assert (doc.parent / path).is_file(), path
    tags = re.findall(r"\\tag\{RA(\d+)\}", text)
    assert [int(t) for t in tags] == list(range(1, len(tags) + 1))
    assert len(tags) >= 23
    return len(tags)


def margins():
    # RA2--4 exactly, including the two-good-event alternative used in RA23.
    num = 0
    for size in (2, 3, 5):
        for seed in range(11):
            n = size
            w = [[rng.randint(1, 19) if i != j else rng.randint(200, 6000)
                  for j in range(n)] for i in range(n)]
            z = sum(map(sum, w))
            p = {(i, j): F(w[i][j], z) for i, j in product(range(n), repeat=2)}
            a = [sum(row) for row in w]
            b = [sum(row) for row in zip(*w)]
            q = {(i, j): F(a[i] * b[j], z*z) for i, j in p}
            r = {i: p[i]/q[i] for i in p}
            u = [F(rng.randint(58, 95), 100) for _ in range(n)]
            v = [F(93, 100) * s for s in u]
            h = F(2, 3) if seed % 2 else F(1, 2)
            h2 = h*h
            good = {(i, j) for i, j in p if u[i] >= h and v[j] >= h}
            eta = sum(p[i, j] * (int(u[i]<h) + int(v[j]<h)) for i, j in p)
            cross = {k: u[k[0]]*v[k[1]] if k[0] == k[1] else F(0) for k in p}
            sq = {k:u[k[0]]**2+v[k[1]]**2-2*cross[k] for k in p}
            ell = sum(q[k]*cross[k] for k in p)
            e = sum(p[k]*sq[k] for k in p)
            assert sum(p[k] for k in p if cross[k]<h2/2) <= eta+e/h2
            assert sum(q[k] for k in p if cross[k]>=h2/2) <= 2*ell/h2
            assert sum(q[k] for k in p if sq[k]<h2) <= eta+2*ell/h2
            assert sum(p[k] for k in p if sq[k]>=h2) <= e/h2
            t, s = F(n, 4), F(2, n)
            assert sum(p[k] for k in p if r[k]<t) <= eta + (e+2*t*ell)/h2
            assert sum(q[k] for k in p if r[k]>s) <= eta + (2*ell+e/s)/h2
            err = F(0)
            sub = F(0)
            moment = F(0)
            for (i, j), (k, l) in product(p, repeat=2):
                m = p[i,j] * p[k,l]
                ratio = r[i,l]*r[k,j]/r[i,j]/r[k,l]
                assert ratio == p[i,l]*p[k,j]/m
                moment += ratio*m
                if ratio > (s/t)**2:
                    err += m
                    if (i,j) in good and (k,l) in good:
                        sub += m
                num += 1
            assert moment == 1
            assert sub <= 2 * (e + 2*ell + 2*t*ell + e/s) / h2
            assert err <= 4*eta+2*(e+2*ell+2*t*ell+e/s)/h2
    for n in [2, 3, 7, 256, 1024, 10**7]:
        t = 1-F(1,n)+F(1,n*n)
        assert (t/(F(1,n*n)))**2 == (n*n-n+1)**2
    return num


def shells():
    # Directed, nonstationary open chains with arbitrary exterior messages.
    total, maxerr = 0, 0.
    for n in (2, 3, 4, 7):
        for k in (1, 2, 3, 7):
            for _ in range(8):
                t = [npg.uniform(.02, 1., size=(n,n)) + 4*np.eye(n)
                     for i in range(k)]
                ext = [npg.uniform(.05, 1., size=n)]
                for r in reversed(t):
                    ext.append(r @ ext[-1])
                ext.reverse()
                p = npg.uniform(.01, 1., size=n)
                p *= ext[0]
                p /= p.sum()
                probs = [p]
                # Mean-zero non-spectral starting columns.
                f = npg.normal(size=(n,n-1))
                f -= p @ f
                f = np.linalg.qr(np.sqrt(p)[:,None]*f)[0]/np.sqrt(p)[:,None]
                f = f[:,:max(1,n//2)]
                a = [f]
                loss = []
                logprod = 0.
                for j, r in enumerate(t):
                    pair = probs[-1][:,None]*r*ext[j+1][None,:]/ext[j][:,None]
                    pnext = pair.sum(0)
                    b = (pair.T @ a[-1])/pnext[:,None]
                    loss.append((pair*np.square(a[-1][:,None]-b[None,:]).sum(-1)).sum())
                    trans = pair/np.sqrt(probs[-1][:,None]*pnext[None,:])
                    s = np.linalg.svd(trans, compute_uv=False)
                    assert abs(s[0]-1) < 1e-12
                    logprod -= np.log(s[1:1+f.shape[1]]).sum()
                    probs.append(pnext)
                    a.append(b)
                gram = [v.T @ (p[:,None]*v) for v,p in zip(a,probs)]
                maxerr = max(maxerr, abs(np.trace(gram[0]-gram[-1])-sum(loss)))
                for j,h in enumerate(loss):
                    assert np.linalg.eigvalsh(gram[j]-gram[j+1])[0] >= -1e-10
                dlog = np.linalg.slogdet(gram[0])[1]-np.linalg.slogdet(gram[-1])[1]
                assert 2*logprod <= dlog + 1e-9
                total += k
    assert maxerr < 1e-10
    return total, maxerr


def swap_all():
    # Exact multilevel RN product. End messages do not cancel in a single path.
    count = 0
    for m, k in ((2, 2), (2,3), (2,4), (3,2)):
        nodes = list(product(range(m), repeat=k+1))
        transfer = [[[rng.randrange(1,20) for _ in range(m)] for _ in range(m)]
                    for _ in range(k)]
        def weight(x):
            t = (2+x[0])*(1+2*x[-1])
            for l,u in enumerate(transfer):
                t *= u[x[l]][x[l+1]]
            return t
        law = {x:weight(x) for x in nodes}
        for flips in product(range(2),repeat=k):
            mass = 0
            for x,y in product(nodes,repeat=2):
                a,b = list(x),list(y)
                parity = 0
                left,right = 1,1
                for j,flip in enumerate(flips):
                    parity ^= flip
                    if parity:
                        a[j+1],b[j+1]=b[j+1],a[j+1]
                    if flip:
                        r = transfer[j]
                        left *= r[x[j]][y[j+1]]*r[y[j]][x[j+1]]
                        right *= r[x[j]][x[j+1]]*r[y[j]][y[j+1]]
                swapped = law[tuple(a)]*law[tuple(b)]
                assert swapped*right == law[x]*law[y]*left
                mass += swapped
                count += 1
            assert mass == sum(law.values())**2
    return count


def bridges():
    # Direct partition sum versus the double covariance integral in RA11.
    ntest = 0
    err = 0.
    z, w = np.polynomial.legendre.leggauss(25)
    q, weights = np.meshgrid((1+z)/2, (1+z)/2)
    for r in (2, 3, 4, 8, 16):
        for _ in range(12):
            a,b,n,m,c = npg.uniform(-1,1,size=(5,r))
            u,v = n-a,m-b
            def logk(x,y):
                return log(np.exp(-c-x-y).sum())
            truth = logk(a,b)+logk(n,m)-logk(a,m)-logk(n,b)
            p = np.exp(-a-b-c-q[...,None]*u-weights[...,None]*v)
            p /= p.sum(2,keepdims=True)
            integrand = p@(u*v)-(p@u)*(p@v)
            alt = .5*np.einsum('ijk,ijl,kl->ij', p,p,
                         (u[:,None]-u[None,:])*(v[:,None]-v[None,:]))
            err = max(err, abs(truth - w@integrand@w/4),
                      float(np.max(abs(integrand-alt))))
            ntest += 1
    assert err < 1e-11
    return ntest, err

def time_arcs():
    err, ntest, fail = 0., 0, 0
    for m in range(2,8):
        for _ in range(4):
            w = npg.uniform(.04,1,size=(m,m))
            kernel = w.T@w + 1.5*np.eye(m)
            kernel /= np.linalg.eigvalsh(kernel)[-1]
            for R in range(2,10):
                def tr(k):
                    return np.linalg.matrix_power(kernel,k)
                total = tr(R)
                K = float(np.trace(total))
                g = np.sqrt(np.diag(total)/K)
                assert g@total@g <= 1+1e-11
                purity = float(np.trace(total@total))/K**2
                for s in range(1,R):
                    A,B = tr(s), tr(R-s)
                    P = A*B/K
                    def ratio(a):
                        return np.einsum('il,kj->ijkl',a,a)/np.einsum('ij,kl->ijkl',a,a)
                    r, h = ratio(A),ratio(B)
                    prob = np.einsum('ij,kl->ijkl',P,P)
                    E = lambda x: float(np.sum(prob*x))
                    err = max(err, abs(E(r)-purity), abs(E(r*h)-1))
                    assert E(np.sqrt(r)) <= g@total@g/K+1e-11
                    assert E((r*h)**.25) <= 1/K+1e-11
                    if s*2 == R:
                        err = max(err, abs(E(r/(1+r))-.5*purity))
                    # Verify all four rearrangements in the AM--GM proof.
                    a,b = A/np.outer(g,g),B/np.outer(g,g)
                    measure = np.einsum('i,j,k,l->ijkl', g*g,g*g,g*g,g*g)
                    weight = measure*b[:,:,None,None]*b[None,None,:,:]
                    for i in (a[:,:,None,None],a[None,None,:,:]):
                        for j in (a[:,None,None,:],a.T[None,:,:,None]):
                            err=max(err,abs((weight*i*j).sum()-K*(g@total@g)))
                    ntest += 1
            for alpha in (.13,.32,.76):
                x = 2**18
                K = 1+(x-1)*alpha**2
                frac = ((1-alpha)/(1+(x-1)*alpha))**2
                assert x*x*frac > 0.05 and abs(log(frac)+2*log(K))<12
                if frac > K**-4:
                    fail += 1
    assert fail and err<1e-10
    return ntest, err, fail


def schedules():
    # Complete alternating conditional draws. Nonreversible free steps.
    ntest=0
    for m in (3,4,6):
        for _ in range(9):
            T = npg.uniform(0,1,size=(m,m)) + npg.uniform(150,1200)*np.eye(m)
            T /= T.sum()
            u = np.eye(m)
            v = T.T/T.sum(0)[:,None]
            eps = float((T*((u[:,None]-v[None,:])**2).sum(2)).sum())
            p = T.reshape(-1)
            a = np.repeat(u,m,axis=0)
            b = np.tile(u,(m,1))
            def redraw(s):
                return s@(s.T * p / (s.T@p)[:,None])
            x,y = redraw(a),redraw(b)
            move = np.eye(m*m)
            n = 0
            for _ in range(40):
                if rng.randrange(3):
                    move = move @ y
                    n += 1
                else:
                    # Preserve first symbol; rotate among second symbols.
                    flow = np.diag(p)
                    for i in range(m):
                        d = T[i].min()*.97
                        for j in range(m):
                            flow[i*m+j,i*m+j] -= d
                            flow[i*m+j,i*m+(j+1)%m] += d
                    move = move @ (flow/p[:,None]) if n % 3 else move @ x
                q = p[:,None]*move
                assert np.max(abs(q.sum(0)-p))<1e-11
                cost = (q*((a[:,None]-a[None,:])**2).sum(2)).sum()
                assert cost <= 4*n*eps+1e-10
                ntest += 1
    return ntest


def run():
    print("RA equations",links())
    print("Exact paired events",margins())
    print("Exact nested swap masks and inputs",swap_all())
    n,err=shells()
    print(f"Compressed Gram and singular-value steps {n}, trace discrepancy {err:.3g}")
    n,err=bridges()
    print(f"Two-parameter annulus controls {n}, discrepancy {err:.3g}")
    n,err,rev=time_arcs()
    print(f"Positive arcs {n}, error {err:.3g}, factor-two negative controls {rev}")
    print("Stationary schedules",schedules())
    print("RA finite checks passed. No physical asymptotic was sampled.")


if __name__ == "__main__":
    run()
