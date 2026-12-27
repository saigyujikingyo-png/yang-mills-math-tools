"""Offline checks of the NCH finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Charge239\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Charge239\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 23
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


errors = []


def close(a, b, tol=2.e-10):
    diff = float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
    errors.append(diff)
    assert diff <= tol, (diff, a, b)


def seam():
    # Integer equivalence of the two bases. The tx cocycle is a single
    # marked face in the quotient graph for either choice of time.
    cases = samples = gauge = 0
    for q in range(2, 45):
        for r in range(1, q):
            if math.gcd(q, r) != 1:
                continue
            s = pow(r, -1, q)
            h = (r*s-1)//q
            for a, l in [(2, 1), (3, 4), (5, 7)]:
                u = np.array([[a, 0], [r*l, q*l]])
                v = np.array([[s*a, q*a], [l, 0]])
                C = np.array([[s, q], [-h, -r]])
                assert np.array_equal(u@C, v)
                assert s*(-r)+h*q == -1
                cases += 1
            if q > 10:
                continue
            # Count actual transverse and longitudinal nearest neighbours
            # on corresponding sites of the two sheared tori.
            a, l = 2, 1
            labels = np.arange(2**(a*q*l), dtype=int)
            spins = 1-2*((labels[:,None].astype(np.int32) >>
                np.arange(a*q*l,dtype=np.int32)) & 1).astype(np.int8)
            first = second = 0
            for t in range(a):
                for x in range(q*l):
                    i = t*q*l+x
                    def y(u, w):
                        return (u % a)*q*l + ((w-(u//a)*r*l) % (q*l))
                    first += spins[:,i]*(spins[:,y(t+1,x)] + spins[:,y(t,x+1)])
            # All first-cut coordinates and both nearest neighbours.
            for t in range(q*a):
                for x in range(l):
                    j = y(t, x)
                    second += spins[:,j]*(spins[:,y(t+1, x)] +
                        spins[:,y(t-s*a*((x+1)//l), (x+1) % l)])
            assert np.array_equal(first, second)
            samples += len(labels)
            if q <= 4:
                # A Z2 gauge field on the same quotient. For each Ising
                # background use the nonconstant face factor 6+c_i P_i.
                A = a*q*l
                link = np.arange(1 << (2*A), dtype=np.int64)
                code = np.zeros_like(link)
                coeff = []
                for t in range(a):
                    for x in range(q*l):
                        i, j, k = y(t,x), y(t+1,x), y(t,x+1)
                        val = (link>>i)^(link>>(A+j))^(link>>k)^(link>>(A+i))
                        code += (val & 1) << i
                        coeff.append(3+spins[:,i]*(spins[:,j]+spins[:,k]))
                mult = np.bincount(code, minlength=1<<A)
                other = np.zeros_like(link)
                for t in range(q*a):
                    for x in range(l):
                        i = t*l+x
                        j = ((t+1) % (q*a))*l+x
                        k = ((t-s*a*((x+1)//l)) % (q*a))*l+((x+1)%l)
                        val = (link>>i)^(link>>(A+j))^(link>>k)^(link>>(A+i))
                        other += (val & 1)<<i
                swapped = np.bincount(other, minlength=1<<A)
                patterns = 1-2*((labels[:,None] >> np.arange(A)) & 1)
                coeff = np.array(coeff,dtype=np.int64).T
                def totals(c, face, counts):
                    F = patterns.copy()
                    if face is not None:
                        F[:,face] *= -1
                    return np.prod(6+c[:,None,:]*F[None,:,:],axis=2)@counts
                for face in (None,0,A-1):
                    total = totals(coeff,face,mult)
                    exact = 6**A+(1 if face is None else -1)*np.prod(coeff,axis=1)
                    assert np.array_equal(total, exact*len(link))
                    perm = [y(t,x) for t in range(q*a) for x in range(l)]
                    rev_face = None if face is None else perm.index(face)
                    assert np.array_equal(total, totals(coeff[:,perm],rev_face,swapped))
                    gauge += len(labels)
    print('NCH torus bases', cases, 'spin configurations', samples,
          'coupled gauge sums', gauge)


def twisted_forms():
    # Symmetric jump process on classes x Z_q x Z_2. Kill on leaving a
    # class, and test all its closing permutations against the original.
    rng = np.random.default_rng(2391)
    cases = strict = 0
    for q in range(2, 8):
        for copies in (2, 3, 4):
            shape = (copies, q, 2)
            idx = np.arange(2*q*copies).reshape(shape)
            shifts = [np.roll(idx, shift=(j,e), axis=(1,2)).ravel()
                      for j,e in product(range(q),range(2))]
            w = rng.uniform(.001,.02,(idx.size,idx.size))
            w = sum(w[np.ix_(p,p)] for p in shifts)/len(shifts)
            w = (w+w.T)/2
            H = np.diag(w.sum(axis=1))-w
            def kernel(h,b):
                v,U = np.linalg.eigh(h)
                return (U*np.exp(-b*v))@U.T
            K = kernel(H,4)
            killed = [kernel(H[np.ix_(ix.ravel(),ix.ravel())],4) for ix in idx]
            for n in (1,2,4,12):
                V = kernel(H,4/n)
                cut = [np.linalg.matrix_power(V[np.ix_(ix.ravel(),ix.ravel())],n)
                       for ix in idx]
                for p in shifts:
                    a = K[idx.ravel(),p].sum()
                    b = sum(x[np.arange(2*q),p[:2*q]].sum() for x in cut)
                    c = sum(x[np.arange(2*q),p[:2*q]].sum() for x in killed)
                    assert a+1.e-11 >= b >= c-1.e-11 and c >= -1.e-11
                    strict += int(a > b+1.e-7)
                    cases += 1
            # Fourier inversion of the restricted heat weights.
            for x in killed:
                for sign in (1,-1):
                    tr = np.array([sum(x[np.arange(2*q),p[:2*q]]) for p in shifts])
                    val = np.fft.fft(tr[::2]+sign*tr[1::2])/(2*q)
                    for j in range(q):
                        f = np.kron(np.exp(2j*np.pi*j*np.arange(q)/q), [1.,sign])
                        close(val[j], f.conj()@x@f/(2*q))
    print('NCH twisted comparisons', cases, 'strict', strict)


def labels():
    # Simultaneously fixed and exchanged components and unfixed remainder.
    cases = 0
    for r in range(1,10):
        for pairs in range(1+r//2):
            f = r-2*pairs
            for untouched, swapped, hidden in product(range(f+1), range(pairs+1), (0,1,3)):
                n = untouched + 2*swapped
                if n == 0:
                    continue
                for d in (F(1,4), F(1,39), F(1,823)):
                    rem = hidden*d
                    z = r + rem
                    w = (F(n)+rem)/z
                    u = (F(untouched)+rem)/z
                    assert abs(w-F(n,r)) <= rem/z
                    assert abs(u-F(untouched,r)) <= rem/z
                    assert (w-u)/2 == swapped/z
                    assert (w+u)/2 >= F(n,2)/z
                    cases += 1
    print('NCH exact class decompositions', cases)
    # A class containing one zero mode has weight 1/L even when a
    # finite-T remainder is still larger than the whole zero cluster.
    for r in range(1,10):
        for t in (F(r,2),F(r),F(3*r,2),F(8*r)):
            L = r+t
            assert (1/L >= F(1,2*r)) == (L <= 2*r)


def rank_budget():
    rng = np.random.default_rng(2392)
    checks = 0
    for d in range(3,14):
        for a in (2, 3, 4, 7):
            pi = rng.uniform(.1,1,size=a)
            pi /= pi.sum()
            choose = lambda: np.linalg.qr(rng.normal(size=(d,d)))[0]
            # Conditional isometric lifts of a d-dimensional constrained space.
            V = np.array([choose()*np.sqrt(p) for p in pi])
            close(np.einsum('aji,ajk->ik',V,V),np.eye(d))
            Q = np.array([choose() for _ in range(a)])
            r = rng.integers(0,d+1,size=a)
            B = (Q*(np.arange(d) < r[:,None])[:,None,:])@Q.transpose(0,2,1)
            t = np.einsum('aji,ajk,aki->i',V,B,V)
            D = pi@r
            close(t.sum(),D)
            Y = np.linalg.qr(rng.normal(size=(3*d,d)))[0]
            E = np.sort(rng.uniform(0.,2.,size=3*d))
            e = E@(Y*Y)
            w = np.exp(-4*E)
            cap = np.sum(np.exp(-4*e)*t)
            via = w@((Y*Y)@t)
            k = int(D)
            best = w[:k].sum()+(D-k)*w[k]
            assert cap <= via+1.e-11 and via <= best+1.e-11
            close(best, min(l*D+np.maximum(0,w-l).sum() for l in w))
            for h in (.01,.1,.5,1.):
                Z = np.exp(-(4+h)*E).sum()
                assert best <= D**(h/(4+h))*Z**(4/(4+h))+1.e-11
                checks += 1
    parity = 0
    for L in range(1,6):
        for n in range(1,6):
            for m in range(n+1):
                a = sum((j+1)**2 for j in range(L+1))
                b = sum((-1)**j*(j+1)**2 for j in range(L+1))
                count = [0,0]
                for J in product(range(L+1),repeat=n):
                    count[sum(J[:m])%2] += math.prod((j+1)**2 for j in J)
                assert count == [(a**n+sign*a**(n-m)*b**m)//2 for sign in (1,-1)]
                parity += 1
    print('NCH adaptive ranks', checks, 'parity dimensions', parity)


def folded_angle():
    # The quadrature is exact for these discrete low Fourier tests by
    # alignment of a midpoint grid with an integer number of periods.
    checked = 0
    for L in (5,7,9,15,37,103):
        for bits in (2,3,4,5):
            N = 8*L*(1<<bits)
            theta = np.pi*(np.arange(N)+.5)/N
            u = np.arccos(np.cos(L*theta))/np.pi
            s = np.sign(u-.5)
            v = 2*np.minimum(u,1-u)
            labels = np.floor(v*(1<<bits)).astype(int)
            weights = 2*np.sin(theta)**2/N
            for eps in (1,-1):
                p = np.bincount(labels, weights=weights*(s==eps))
                close(p, np.full(1<<bits, 1/(2<<bits)))
            for j in range(L-2):
                w = 2*np.sin(theta)*np.sin((j+1)*theta)/N
                p = np.bincount(labels,weights=w)
                close(p,np.full(len(p),int(j==0)/(1<<bits)))
                z = np.bincount(labels,weights=w*s)
                close(z,np.zeros_like(z))
                checked += 1
    print('NCH folded SU2 low-mode tests',checked)


def finite_masks():
    # Exact counting for both additive masks, including a free address.
    count = 0
    for q, T, n in [(3,2,3),(2,3,4),(4,1,5)]:
        at = np.arange(1,T+1)
        letters = np.array(list(product(range(q),repeat=T)))
        for j in range(n):
            for i in range(q**T):
                for address in range(q):
                    # The unknown column at slot j has a fixed bijective
                    # offset and its own independent word.
                    masked = np.roll(letters,j,axis=1)
                    lab = (masked + letters[i] + address*at) % q
                    code = lab@(q**np.arange(T))
                    assert np.array_equal(np.sort(code),np.arange(q**T))
                    assert np.array_equal((lab+at)%q,
                        (masked+letters[i]+((address+1)%q)*at)%q)
                    count += 1
    print('NCH finite omitted-column masks',count)


def thermal():
    # Independent checks of Fourier residues and ordinary heat growth.
    cases = products = strict = 0
    for T in (4,8,12,20,40,80):
        for b in (1.,2.,4.,4.25,8.):
            j = np.arange(-14,15)
            w = np.exp(-b*j*j)
            Z = w.sum()
            close(Z, np.sqrt(np.pi/b)*np.sum(np.exp(-np.pi**2*j*j/b)))
            for q in range(2, min(16,T)+1):
                v = np.zeros(q)
                v[0] = 1.
                for n in range(1,T+1):
                    v = sum(t*np.roll(v,int(n*k)) for t,k in zip(w/Z,j))
                phi = np.array([(w@np.cos(2*np.pi*j*k/q))/Z for k in range(q)])
                tr = np.array([np.prod(phi[(np.arange(1,T+1)*k)%q]) for k in range(q)])
                close(np.fft.fft(v),tr)
                assert np.max(tr[1:]) <= np.exp(-T*np.exp(-b)/Z)+1.e-11
                for charged in (False,True):
                    d = np.exp(-b*np.exp(-T)) if charged else 0.
                    for sign in (1,-1):
                        a = 1./(1+d) if sign == 1 else d/(1+d)
                        close(v*a, np.fft.fft(tr*(1+sign*(1-d)/(1+d)))/(2*q))
                        cases += 1
            for k in (2,5,13,29):
                # Normalized finite fast factor |Delta|=4*8*32*k^2.
                n = 4*8*32*k*k
                u = 1+(n-1)*np.exp(-b*k*k)
                assert 1 <= u <= n
                z = np.exp(-b*k*k*j*j).sum()
                assert z >= 1.
                # Direct sum over the two Delta eigenspaces and all m
                # in the theta truncation. A fixed charge weight cancels.
                total = sum(np.exp(-b*k*k*(m*m+i))*mult
                            for i,mult in [(0,1),(1,n-1)] for m in j)*Z**T
                ratio = (Z**T-1)/total
                close(ratio,(1-Z**(-T))/(u*z))
                strict += int(ratio < 1-Z**(-T)-1.e-8)
                if k > 12:
                    close(u*z,1.)
                products += 1
        def f(b):
            return T*np.log(np.exp(-b*j*j).sum())
        h = .25
        logX = 2*f(4)-f(8)
        logY = f(4)+4*(f(4)-f(4+h))/h
        assert logY > logX > f(4)
    assert strict > 0
    print('NCH joint thermal sectors',cases,'fast factors',products,
          'strict finite-grid losses',strict)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    seam()
    twisted_forms()
    labels()
    rank_budget()
    folded_angle()
    finite_masks()
    thermal()
    print('NCH max numerical residual %.4g' % max(errors))
    if "--lean" in sys.argv[1:]:
        lean()
