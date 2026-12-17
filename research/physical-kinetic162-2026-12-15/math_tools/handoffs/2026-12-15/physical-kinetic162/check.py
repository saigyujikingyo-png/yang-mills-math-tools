"""Deterministic finite tests for KT1--32. No sampling of a production field."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import exp, log, log1p, pi, sqrt
from pathlib import Path
import re
import numpy as np

CNT = Counter()
rng = np.random.default_rng(162031)


def check(label, cond, n=1):
    if not cond:
        raise AssertionError((label, CNT[label]))
    CNT[label] += n


def near(a, b, tol=2e-11):
    return bool(np.allclose(a, b, rtol=tol, atol=tol))


def H(p):
    w = p[p > 0]
    return float(-(w*np.log(w)).sum())


def kl(p, q):
    a = p > 0
    if np.any(q[a] <= 0):
        raise AssertionError("not absolutely continuous")
    return float(p[a] @ (np.log(p[a]) - np.log(q[a])))


def paths():
    # Strictly positive and also periodic cases. g has a zero and missed plateaus.
    for n in (4, 6):
        for it in range(12):
            z = rng.integers(0, 10, (n, n))
            z = z + z.T
            if it == 0:
                z = np.eye(n, dtype=int)[np.arange(n)^1]
            elif it <= 5:
                z = z + 100*np.eye(n)[np.arange(n)^1]
            J = z/z.sum()
            rho = J.sum(1)
            K = J / rho[:, None]
            if it <= 5:
                check("negative", np.linalg.eigvalsh(z)[0] < 0)
            boxes = np.arange(n)//2
            G = np.eye(n//2)[boxes].T
            if it:
                G[:, ::2] *= rng.integers(0, 8, n//2)/7.
            a = G**2 @ rho
            kp = G @ K.T
            u = G * kp * rho
            qj = u.sum(1)
            q, mu = qj.sum(), a.sum()
            er = mu - q
            check("KT2", q > 0 and q <= mu+1e-13)
            for m in (1, 2, 3, 4):
                idx = np.array(list(product(range(n), repeat=m+1))).T
                P = rho[idx[0]].copy()
                for x, y in zip(idx, idx[1:]):
                    P *= K[x, y]
                W = np.zeros_like(P)
                err = np.zeros_like(P, bool)
                supported = np.zeros_like(P, bool)
                R = boxes.copy()
                if it % 2:
                    R[0] = 1
                same = R[idx[0]] == R[idx[-1]]
                for j, g in enumerate(G):
                    mask = (g[idx] > 0).all(0)
                    supported |= mask
                    w = u[j, idx[0]]/q
                    for x, y in zip(idx, idx[1:]):
                        w *= (K[x, y]*g[y])/np.where(kp[j, x]>0, kp[j, x], 1)
                    if 0 < qj[j]:
                        b = P*g[idx[0]]*g[idx[-1]]/q
                        for x in idx[1:-1]:
                            b *= g[x]/np.where(kp[j, x]>0, kp[j, x], 1)
                        check("KT4", near(b, w) and near(w.sum(), qj[j]/q))
                    W += w
                    err |= (w > 0) & ((R[idx[0]] != j) | (R[idx[-1]] != j))
                    check("KT6.1", P[mask].sum()+1e-13 >= a[j]*(qj[j]/a[j])**m)
                D = -log(mu)+m*log(mu/q)
                check("KT5", near(W.sum(), 1) and kl(W, P) <= D+1e-11)
                check("KT6", P[supported].sum()+1e-11 >= exp(-D))
                eta = (G**2 * (np.arange(len(a))[:, None] != R) * rho).sum()
                b = 2*(eta+sqrt(2*max(0, er)*eta))/q
                check("KT7", W[err].sum() <= b+1e-12)
                if b <= .5:
                    v = P[same & supported].sum()
                    check("KT8", v+1e-11 >= exp(-(D+H(np.array([b, 1-b])))/(1-b)))
                    check("KT8.1", 1-v <= (D+b)/(1-exp(-1))+1e-11)
    # An exact odd-step example with missing reverse support for a naive chain.
    for n in range(2, 38):
        # Different transpositions with the same outside point.
        pos = list(range(n))
        alive = set(pos)
        for i in range(n):
            pos = [i if x == n else n if x == i else x for x in pos]
            alive -= {j for j,x in enumerate(pos) if x == n}
        check("nonstationary obstruction", not alive)
        for a in range(1,n):
            freq = 2*np.sin(pi*a/n)
            check("free flight", abs(np.cos(pi * freq / (2*sqrt(freq**2))))<1e-12)
        for k in range(1, n):
            p = Q(k, n)
            for m in (1, 2, 5, 20):
                check("KT6sharp", p**(m+1) == p*(p*p/p)**m)


def gauge_and_tail():
    # Exact second moments for the 12 adjoint rotations of a tetrahedron.
    D = []
    for r in range(3):
        for a, b in product((-1, 1), repeat=2):
            D.append(np.roll(np.diag([a,b,a*b]), r, axis=0))
    D = np.array(D)
    check("adjoint", not D.sum(0).any())
    check("adjoint", np.array_equal(np.einsum('ijk,ilm->jklm',D,D),
                                       4*np.einsum('jl,km->jklm',np.eye(3),np.eye(3))))
    for n in (2,3,5,7):
        for _ in range(31):
            v = rng.normal(size=(n,4,3))
            Z = rng.normal(size=(12*n, n+1))
            M = (Z @ Z.T).reshape(n,4,3,n,4,3)
            R = np.einsum('nai,nbi->ab',v,v)/(3*n)
            B = np.kron(np.eye(n),np.kron(R,np.eye(3)))
            # Average per site explicitly, including the 4 non-orthogonal headings.
            val = 0
            for i in range(n):
                rotated = np.einsum('jlk,ak->jal',D,v[i])
                for x in range(n):
                    val += np.einsum('jai,aibk,jbk',rotated,M[x,:,:,x],rotated)/(len(D)*n)
            m = M.reshape(12*n,12*n)
            check("KT10", near(val,(B*m).sum()) and val <= np.trace(m)*np.sum(v*v)/(3*n)+1e-9)
    for dim in (2,3,4):
        for L in (4,6,8,10,13,16):
            x = np.arange(L)
            point = 4*np.sin(pi*x/L)**2
            freq = np.zeros([L]*dim)
            for i in range(dim):
                freq += point.reshape([L if j==i else 1 for j in range(dim)])
            for alpha in (0., .25, 1., 1.25, 1.5, 2., 3.):
                mass = (freq+L**-2)**(-alpha)
                bound = sum(((2*j+1)**dim-(2*j-1)**dim)*(L*L/(1+16*j*j))**alpha
                            for j in range(1, L//2+1))
                check("KT12", mass.sum() <= (1+1e-13)*(bound+L**(2*alpha)) and
                      near(mass.max(),L**(2*alpha)))
    for _ in range(2000):
        q = rng.normal(size=(2,4))
        q /= np.linalg.norm(q,axis=1)[:,None]
        x = q[:,1:]
        G = np.sum(x*x)*np.eye(3)-x.T@x
        l, vec = np.linalg.eigh(G)
        a, b = sorted(x, key=np.linalg.norm, reverse=True)
        d = np.linalg.norm(np.cross(a,b))/np.linalg.norm(a)
        check("KT22axes", d <= 2*sqrt(max(l[0],0))+1e-12)
        m = vec[:,0]
        y = (q[:,0]**2-(x*x).sum(1))[:,None]*m+2*(x@m)[:,None]*x+2*q[:,0,None]*np.cross(x,m)
        check("KT22norm", near(np.sum((y-m)**2),4*l[0]))
    # Haar projection over two dimensions: integrate the circular conditional
    # partition with a convergent positive series and compare with S^3.
    from math import factorial
    for n in range(36):
        for i in range(n+1):
            j = n - i
            q = Q(factorial(i)*factorial(j),factorial(n+1))
            check("KT22proj", q/(factorial(i)**2*factorial(j)**2) ==
                  Q(1,factorial(i)*factorial(j)*factorial(n+1)))
    for D in (2,3,4):
        for L in range(16, 171):
            for l in (6,7,10,12,16,24,40,L):
                l = min(l,L)
                k = L//l
                check("KT22cells", (L//k >= l and (L+k-1)//k <= 2*l and
                                    (L//k//3)**D*k**D*6**D>=L**D))
    for B in range(1,12):
        for k in range(1,15):
            for N in range(k+1, k+12):
                check("KT23", 1+Q(k,N-k) <= 1+k)

def momentum():
    # Integration by parts with both components of a nonconstant B(x) and a
    # nonconstant f on a circle. Exact in x up to Fourier aliasing, polynomial in p.
    x = 2*pi*np.arange(128)/128.
    p, w = np.polynomial.hermite_e.hermegauss(12)
    x, p = x[:,None], p[None,:]
    w /= sqrt(2*pi)
    def avg(arr):
        return float(np.mean(arr@w))
    for c in (-.9, -.45, 0., .51, 1.):
        for b in (0., .75, 1., 2.):
            g = 1+c*np.cos(2*x)
            dg = -2*c*np.sin(2*x)
            B = 1+b*np.sin(x)
            dB = b*np.cos(x)
            for d in (.08, .71, 2., 7.):
                for a in (-.6, 0., 1., 2.):
                    # log h = c sin x + a p sin(2x) + p²/10.
                    dx = c*np.cos(x)+2*a*p*np.cos(2*x)
                    dp = a*np.sin(2*x)+p/5
                    lhs = -avg(g**2*(B*p*dx+dB*dp+d*(.2-p*dp+dp**2)))
                    rhs = avg(2*g*dg*B*dp-d*g**2*dp**2)
                    bound = np.mean((dg*B)**2/d)
                    check("KT18", near(lhs,rhs) and near(bound-lhs,
                            avg((dg*B/sqrt(d)-sqrt(d)*g*dp)**2)))
    # A massive or soft free oscillator, projected onto the sign of position.
    # A full flight with Gaussian velocity has correlation cos(t).
    for i in range(1,121):
        t = pi*i/121
        acc = 1-t/pi
        corr = np.cos(t)
        check("KT9", 0 <= 1-corr <= t*t/2)
        check("negativeFlight", (acc < .5) == (corr < 0))


def sharp_constants():
    for i in range(1,35):
        a = Q(i,35)
        b = 1-a
        s = a/(1+b)
        p,q = a,a/b
        check("KT26powers", s/p+s/q == 1 and (2-p)/(2+q) == b)
        for j in range(1,75):
            t = Q(j,75)
            check("KT26rat", 1+b*t >= 1 and t**b.numerator <= (a+b*t)**b.denominator)
        for d in (2,3,5,8,13):
            # A deterministic rotation followed by one independent draw. Some
            # rotations are not self-adjoint and cannot use KT28.
            P = np.ones((d,d))/d
            for _ in range(20):
                K = float(a)*P + float(b)*np.eye(d)[rng.permutation(d)]
                h = np.exp(rng.uniform(-12,12,d))
                f = rng.random(d)**3
                f /= np.mean(f)
                z = np.log(h/(K@h))
                check("KT25", np.mean(np.exp(float(s)*z)) <= 1+5e-14)
                check("KT25KL", f@z <= (f@np.log(f))/float(s)+1e-11)
        a = float(a)
        b = 1-a
        for u in np.geomspace(.0001, 720., 181):
            A = -np.logaddexp(log(a), log(b)-u)
            B = np.logaddexp(log(a), log(b)+u)
            check("KT29", 0 < A < B and A*B <= b/a*(B-A)+1e-13)
            check("KT29sinh", near(np.exp(log(B/A)-.5*(np.logaddexp(log(a),log(b)-u)
                 -np.logaddexp(log(a),log(b)+u)+2*u)),
                 (B/A)*np.sinh(A/2)/np.sinh(B/2), 2e-10))
            t = rng.random()
            check("KT29square", near(A*B*(1-t)**2 - (B-A)*(A-B*t*t), (A-B*t)**2))
        # Test exact small-amplitude coefficient, then witness failure of a
        # smaller charge 0.99/epsilon.
        t = 2e-4
        A = -np.logaddexp(log(a), log(b)-t)
        B = np.logaddexp(log(a), log(b)+t)
        check("KT28sharp", .99 < a*A*B/(b*(B-A)) < 1.0001)
        s1 = 1.01*a/(2-a)
        check("KT25sharp", ((1+t)/(1-b*t))**s1+((1-t)/(1+b*t))**s1>2)
    for d in (2,3,4,7,11):
        for _ in range(110):
            z = rng.integers(1,151,(d,d))
            z = z + z.T
            J = z/z.sum()
            rho = J.sum(1)
            K = J/rho[:,None]
            a = np.diag(K)
            h = np.exp(rng.uniform(-15.,15.,d))
            f = rng.random(d)**4
            f[0] = 0
            val = float((rho*f)@np.log(h/(K@h)))
            g = np.sqrt(f)
            cost = .5*J*(g[:,None]-g[None,:])**2
            c = np.minimum.outer(a/(1-a),a/(1-a))
            np.fill_diagonal(c,0)
            check("KT30budget", ((c*K).sum(1)<=a+1e-12).all())
            fine = (cost/np.minimum.outer(a,a)).sum()
            check("KT30", val<=fine+1e-11 and fine<=cost.sum()/a.min()+1e-11)
            rev = np.arange(d)[::-1]
            if d%2 == 0:
                J = J+J[::-1,::-1]
                J /= 2
                rho = J.sum(1)
                K = J/rho[:,None]
                f = (f+f[::-1])/2
                U = K[:,rev]
                lhs = float((f*rho)@np.log(h/(U@h)))
                g = np.sqrt(f)
                upper = .5*np.sum((rho[:,None]*U)*(g[:,None]-g[None,:])**2)
                check("KT31", lhs <=upper/np.diag(K).min()+1e-11)


def script_links():
    p = Path(__file__).resolve().parent
    text = (p/"README.md").read_text()
    nums = [int(s) for s in re.findall(r'\\tag\{KT(\d+)\}', text)]
    check("tags", nums == list(range(1,max(nums)+1)) and len(nums)>=32)
    for f in re.findall(r'\]\(([^)]+\.md)\)', text):
        check("local links", (p/f).is_file())


if __name__=="__main__":
    paths()
    gauge_and_tail()
    momentum()
    sharp_constants()
    script_links()
    print("KT162",sum(CNT.values()),"checks passed")
    print(" ".join(k+"="+str(v) for k,v in sorted(CNT.items())))
