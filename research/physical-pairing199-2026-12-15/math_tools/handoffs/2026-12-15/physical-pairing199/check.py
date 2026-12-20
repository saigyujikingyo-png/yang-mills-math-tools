"""Independent deterministic finite checks for PA. No Wilson sampling."""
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
    results = re.findall(r"'Window199\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window199\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 56
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)








def cavity():
    # Two true interior cuts, arbitrary non-reflection-symmetric exterior.
    # P(g,x), M(x,y), Q(y,z) are integer weights.
    rng = np.random.default_rng(199022)
    n = exact = 0
    for trial in range(96):
        k, l = 2 + trial % 4, 2 + (trial // 4) % 4
        def wt(shape):
            return rng.integers(1, 12, size=shape).astype(object)
        P, M, Q = wt((k, 3)), wt((3, 4)), wt((4, l))
        V = P @ M @ Q
        # p(g,z) is obtained by closing the inner kernel with a free outer weight.
        p = V * wt(V.shape)
        p = p * F(1, p.sum())
        nu, xi = p.sum(axis=1), p.sum(axis=0)
        N = wt(k)
        Bx = (nu / N) @ P
        By = Bx @ M
        b = By @ Q
        T = (V / b) / N[:, None]
        assert all(nu @ T == 1)
        # Independently integrate the true marginal at the middle cuts.
        xy = M * (P.T @ (p / V) @ Q.T)
        assert xy.sum() == 1
        for m in (xy.sum(axis=1), np.full(3, F(1, 3), dtype=object)):
            R = (Bx / m)[:, None] * M / By
            assert all(m @ R == 1)
            conditional = T / V * (P @ (M / R) @ Q)
            target = (P @ (m / Bx)) / N
            assert np.all(conditional == target[:, None])
            assert (p * conditional).sum() == 1
            exact += k*l
            # PA21–22 finite tail calculations with no assumed separation.
            rr = np.asarray(R, dtype=float)
            tt = np.asarray(T, dtype=float)
            aa = np.asarray(xy, dtype=float)
            pp = np.asarray(p, dtype=float)
            S = (aa / aa.sum(axis=0)) / np.asarray(m, dtype=float)[:, None]
            for d in (.4, .8, 1., 1.5, 2.15):
                for u in (1.2, 2., 4., 8.):
                    assert aa[rr < d/u].sum() <= pp[tt < d].sum()+1/u+1.e-12
                    assert aa[S < d/u**2].sum() <= pp[tt < d].sum()+2/u+1.e-12
                    n += 1
        # Root odds drop arbitrary row/column multipliers exactly.
        for i, j, x, y in product(range(k), range(k), range(l), range(l)):
            assert (T[i,x]*T[j,y]*V[i,y]*V[j,x] ==
                    T[i,y]*T[j,x]*V[i,x]*V[j,y])
        assert (nu @ T @ xi) == 1
    return exact, n


def directed():
    # One cut with integer weights. Pairwise PA30 equalities are exact.
    rng = np.random.default_rng(199030)
    checks = wrong = worse = 0
    for n, k, rep in product(range(2, 6), range(2, 7), range(13)):
        L = rng.integers(1, 14, size=(n, k)).astype(object)
        R = rng.integers(1, 19, size=(k, n)).astype(object)
        M = L @ R
        omega = rng.integers(1, 8, size=n)
        color = (rng.integers(0, n, size=k) if rep % 2 else
                 np.argmax(omega[:, None]*L, axis=0))
        for i, j in product(range(n), repeat=2):
            if i == j:
                continue
            a = F(int(omega[i]), int(omega[j]))
            C = a*M[i,j]/M[j,j]
            pi = [F(L[i,u]*R[u,i], M[i,i]) for u in range(k)]
            pj = [F(L[j,u]*R[u,j], M[j,j]) for u in range(k)]
            pij = [F(L[i,u]*R[u,j], M[i,j]) for u in range(k)]
            assert sum(pi) == sum(pj) == sum(pij) == 1
            left = right = stale = F()
            for u in range(k):
                if color[u] == j:
                    left += pj[u]*a*L[i,u]/L[j,u]
                elif color[u] == i:
                    for v in range(k):
                        weights = a * F(M[i,i]*R[v,j], M[j,j]*R[u,i])
                        right += pi[u]*pj[v]*weights*R[u,j]/R[v,j]
                        stale += pi[u]*pj[v]*a*R[u,j]/R[v,j]
            assert left == C*sum(q for w, q in enumerate(pij) if color[w] == j)
            assert right == C*sum(q for w, q in enumerate(pij) if color[w] == i)
            assert left + right <= C
            wrong += int(stale != right)
            worse += int(left + stale > C)
            checks += 1
    assert wrong > checks // 4 and worse >= 100
    return checks, wrong, worse

def q8_cell():
    # A genuine nonabelian two-step square prism reduced to one spatial row.
    # Fixed bottom/top and left/right frame, two free spatial links in the
    # middle, one internal vertical column, all weights are integers.
    q = np.arange(8)
    m = np.empty((8, 8), dtype=int)
    for x, y in product(q, repeat=2):
        i, j = x % 4, y % 4
        neg = (i == j and i > 0) or (i and j and i != j and i != (j+1) % 3+1)
        m[x,y] = (i ^ j) + 4*((x//4 + y//4 + int(neg)) % 2)
    # Check table including orientation of the positive imaginary cycle.
    assert m[1,2] == 3 and m[2,1] == 7
    assert all(m[m[i,j],k] == m[i,m[j,k]] for i,j,k in product(q,repeat=3))
    inv = (m == 0).argmax(axis=1)
    assert np.all(m[q,inv] == 0)
    weight = np.array([4,2,2,2,1,2,2,2],dtype=np.int64)
    def face(x, g1, y, g0):
        return weight[m[m[m[x,g1],inv[y]],inv[g0]]]
    rng = np.random.default_rng(199034)
    mid1, mid2 = np.indices((8, 8)).reshape(2, 64, 1, 1)
    a, b = q[:,None], q[None,:]
    cases = changes = 0
    def matrix(e, f, g, h, c, d, r, s):
        return (face(e,a,mid1,c)*face(f,r,mid2,a)*
                face(mid1,b,g,d)*face(mid2,s,h,b)).sum(axis=0)
    for k in range(192):
        spec = rng.integers(0, 8, size=8)
        tab = matrix(*spec)
        # Brute force middle Haar sum depends only on m[a,b], not m[b,a].
        assert np.array_equal(tab, tab[0,m])
        assert tab.sum() == 8*tab[0].sum()
        changes += int(tab[0,0] != matrix(*spec[:4],0,0,0,0)[0,0])
        cases += tab.size
    assert changes > 10
    # 128 exterior staple directions, not all equal. Check suppression in
    # products of positive Q8 single-step laws by the full transition table.
    staple = rng.integers(0, 8, size=(128,6))
    densities = weight[m[inv[q][None,None,:],staple[:,:,None]]].prod(axis=1)
    row, prod = [1]+[0]*7, 1
    for d in densities:
        row = [sum(row[i]*int(d[m[inv[i],j]]) for i in q) for j in q]
        prod *= int(d.sum())
        assert sum(row) == prod
    assert max(abs(8*value-prod)*10**9 for value in row)<prod
    return cases, changes


def frame():
    # A rectangular surface test including full 4D face incidences.
    nframes = ne = nf = 0
    for d, h, k in product((2,3,5), (6,10,12), (3,4)):
        bottom, top, lo, hi = 0, h, -d-1-h, d+1+h
        for a in sorted({1, h//4, h//3}):
            # 0,1,2,3 = t,x,y,z. Cube geometry on t,x and two periodic axes.
            def nxt(p, axis):
                t = list(p)
                t[axis] += 1
                if axis>=2:
                    t[axis] %= k
                return tuple(t)
            def kind(p, i):
                t, x = p[:2]
                if t == bottom and i != 0:
                    return 'g' if (x<=d and x+(i==1)>=-d) else 'R'
                if (t==top and i!=0) or (x in (lo,hi) and i!=1):
                    return 'z'
                if (t==a and i!=0 and -d-1<=x<=d+1-(i==1)) or (
                        abs(x)==d+1 and t<=a-(i==0) and i!=1):
                    return 'cut'
                return 'P' if (t<a and -d-1<=x<=d+1-(i==1)) else 'M'
            for p in product(range(top+1),range(lo,hi+1),range(k),range(k)):
                dirs = [i for i in range(4) if not (i==0 and p[0]==top or i==1 and p[1]==hi)]
                ne += len(dirs)
                for i in dirs:
                    for j in dirs:
                        if i<j:
                            face = {kind(p,i), kind(p,j), kind(nxt(p,i),j), kind(nxt(p,j),i)}
                            assert not (face & {'g','P'} and face & {'z','M'}), (p,i,j,face)
                            nf += 1
            nframes += 1
    return nframes, ne, nf

def origins():
    # PA5–PA11 on non-rank-one strictly positive exterior Grams.
    rng = np.random.default_rng(199005)
    cases = lows = bad = 0
    mx = 0.0
    for n, k in product(range(2,10),range(4,16)):
        V = np.exp(rng.normal(size=(n,k))*2.2)
        D = np.exp(rng.normal(size=(k,k))*1.75)
        J = D @ D.T
        v = V/np.sqrt(np.diag(V @ J @ V.T))[:,None]
        nu = rng.dirichlet(np.ones(n))
        b = nu @ v
        T = v/b
        p = nu[:,None,None]*v[:,:,None]*J*v[:,None,:]
        xi = p.sum(axis=(0,2))
        np.testing.assert_allclose(nu@T,1,atol=1e-13)
        assert b@J@b <= 1+1e-12
        for x in (b, v[0], .37*v[n-1]+.63*v[0]):
            for t in (.001,.01,.1,.3,.8,1.,1.3,3,9,30):
                low = (v/x < t)
                one = (low*p.sum(axis=2)).sum()
                joint = (p*low[:,:,None]*low[:,None,:]).sum()
                assert one**2 <= joint+1e-11
                lows += 1
                u = np.log(1.111)
                d = 2*np.log(t)+u
                score = np.log(p/(nu[:,None,None]*p.sum(axis=0)))
                # when a marginal is negligible use actual subprobability tail
                e = np.log((x[:,None]*J*x[None,:])/p.sum(axis=0))
                assert joint <= p[score<d].sum()+p.sum(axis=0)[e>=u].sum()+1e-11
                assert p.sum(axis=0)[e>=u].sum() <= np.exp(-u)+1e-11
        A = np.ones(n)
        for iteration in range(10000):
            B = (nu / A) @ V
            new = V @ (xi/B)
            if np.max(abs(new/A-1)) < 8e-14:
                break
            A = new
        S = (V/B) / A[:,None]
        err = max(np.max(abs(S@xi-1)), np.max(abs(nu@S-1)))
        assert err <= 1.e-12
        mx = max(mx,err)
        bad += int((np.abs(S-T)>1.e-5).any())
        cases += 1
    return cases, lows, bad, mx


def ranks():
    rng = np.random.default_rng(199033)
    nsub = nchecks = 0
    for n, r in product(range(2,14),range(1,13)):
        # Small scaled odds, independent orientations per stratum.
        raw = rng.random((r,n,n))
        for a in raw:
            np.fill_diagonal(a, 0.)
        H = raw.sum(axis=0)
        eta = .1+rng.random()*.37
        E = raw*(eta / max((H+H.T).sum(axis=1)))
        C = E+np.eye(n)
        ii = rng.random(n)+.1
        jj = rng.random(n)+.1
        V = C / ii[None,:,None]*jj[None,None,:]
        for sub in (np.arange(n), np.arange(0,n,2), np.arange(1,n,2)):
            cost = tail = 0
            for w in V:
                w = w[np.ix_(sub, sub)]
                s = w.shape[0]
                sign, logdet = np.linalg.slogdet(w)
                assert sign == 1
                cost += abs(logdet - np.log(np.diag(w)).sum())
                k = rng.integers(1,s+1)
                Y = (rng.normal(size=(s,k))+1j*rng.normal(size=(s,k)))@rng.normal(size=(k,s))
                Y /= max((abs(Y)/w).ravel())
                assert np.linalg.matrix_rank(Y)<=k
                ratio = np.sort(abs(np.diag(Y))/np.diag(w))[::-1]
                tail += np.sum(ratio[k:]**2)
                nchecks += 1
            assert cost<=len(sub)*eta**2+1e-11
            assert tail<=len(sub)*eta**2+1e-11
            nsub += 1
    return nsub, nchecks

def local_prices():
    # Unnormalized moments, arbitrary data at either end. Allow both rare
    # rows and log interactions of either sign.
    rng = np.random.default_rng(199047)
    trials = switches = 0
    for rep, n in product(range(64), range(2,10)):
        m = n+3
        u = rng.normal(size=(n, n))
        v = rng.normal(size=(n, m))
        x = np.exp(rng.uniform(-5.,1.,size=n))
        e = float(rng.uniform(0,.01))
        E = rng.uniform(-e,e,size=(n,m))
        mat = u.T @ (x[:,None]*v)
        S = mat+E + rng.normal(size=(n,1)) + rng.normal(size=(1,m))
        M = np.exp(S)
        l, r = rng.random(n)>.2, rng.random(m)>.2
        l[0] = r[1] = True
        P = l[:,None]*M*r[None,:]
        P /= P.sum()
        p, q = P.sum(axis=1), P.sum(axis=0)
        info = np.log(np.maximum(P,1.e-300))-np.log(np.maximum(np.outer(p,q),1.e-300))
        I = np.sum(P*info)
        for y in (np.zeros(n), x.copy(), np.maximum(0, (4*x-1)/8), x*rng.random(n)):
            h = 1+4*y
            a = (np.log(h)+1/h-1)/2 + 4*y*(x-y)/h**2
            b = y/h+(x-y)/(2*h**2)
            assert np.all(a>=-1.e-14) and np.all(b>=0)
            cl = e+a.sum()/2 + b @ (u**2)
            cr = e+a.sum()/2 + b @ (v**2)
            assert I <= p@cl + q@cr+1.e-12
            trials += 1
        # Direct weighted SVD check of the single-kernel bound, under
        # independent and biased joint retention, using the kept marginal base.
        for z in (np.ones_like(M),rng.random(M.shape),np.exp(-abs(E)*250)):
            Q = z*P
            Q = Q / Q.sum()
            pl, qr = Q.sum(axis=1), Q.sum(axis=0)
            H = S-pl@S-(S@qr)[:,None]+pl@S@qr
            A, d, B = np.linalg.svd(np.sqrt(pl)[:,None]*H*np.sqrt(qr),full_matrices=False)
            w = np.maximum(0, (4*d-1)/8)
            h = 1+4*w
            a = (np.log(h)+1/h-1)/2 + 4*w*(d-w)/h**2
            b = w/h+(d-w)/(2*h**2)
            f = np.where(d<=.25,d,np.log((1+4*d)/2)/2+.25)
            assert np.max(abs(a+2*b-f))<1.e-12
            assert np.all(f<=np.minimum(d,np.log1p(4*d)/2)+1.e-12)
            # Check both actual marginal prices for arbitrary normalized columns.
            eps = 1.e-12
            u2 = (A*A)/np.maximum(pl[:,None],eps*1.e-100)
            v2 = (B*B)/np.maximum(qr,eps*1.e-100)
            price = a.sum() + pl @ (u2@b) + qr @ (b@v2)
            assert abs(price-f.sum())<1.e-10
            switches += 1
    return trials, switches


def nested_enumeration():
    # Adaptive refinement with two orders. Every step carries the previous
    # normalization. Sum the exact directed budgets over the real path law.
    rng = np.random.default_rng(199027)
    norders = 0
    for run in range(32):
        a, b, c = (rng.integers(1,11,size=(2,2)).astype(object) for _ in range(3))
        alpha = [F(int(rng.integers(1,5))) for _ in range(2)]
        H = a@b@c
        first = np.argmax(np.array(alpha)[:,None]*a,axis=0)
        second = np.argmax(np.array(alpha)[:,None]*(a@b),axis=0)
        pair = ((0,1),(1,0))
        for i, j in pair:
            C = alpha[i]*H[i,j]/(alpha[j]*H[j,j])
            for order in range(2):
                cost = F()
                for u, v, s, t in product(range(2), repeat=4):
                    if first[u]!=i or first[v]!=j or second[s]!=i or second[t]!=j:
                        continue
                    prob = (F(a[i,u]*b[u,s]*c[s,i],H[i,i])*
                            F(a[j,v]*b[v,t]*c[t,j],H[j,j]))
                    def cocycle(row, l, r):
                        n = alpha[row]
                        if order == 0:
                            w2 = n * H[row,row] / (b@c)[l,row]
                            w3 = w2*(b@c)[l,row]/c[r,row]
                        else:
                            w3 = n * H[row,row] / c[r,row]
                            w2 = n * (a@b)[row,r] / b[l,r]
                        return n, w2, w3
                    wi, wj = cocycle(i,u,s), cocycle(j,v,t)
                    cost += prob * (wi[0]/wj[0]*a[i,v]/a[j,v] +
                                    wi[1]/wj[1]*b[u,t]/b[v,t] +
                                    wi[2]/wj[2]*c[s,j]/c[t,j])
                assert cost <= C
                norders += 1
    return norders


def completion():
    # Exact finite geometry: keep t=-1,0,+1 and t=3,4,5 on an eight-cycle.
    # First complete each from its own triple. Then run reversible local averages.
    prng=np.random.default_rng(701199)
    trials=events=ordinals=0
    states=np.array(list(product(range(2),repeat=8)),int)
    groups=np.array([4,2,1])
    s0=states[:,[7,0,1]]@groups
    s1=states[:,[5,4,3]]@groups
    A,B=np.eye(8)[s0],np.eye(8)[s1]
    for trial in range(25):
        w=prng.integers(1,8,(2,2)); T=w@w.T+np.eye(2)*3
        p=np.prod(T[states,np.roll(states,1,axis=1)],axis=1)
        p/=p.sum()
        J=np.eye(2)[states[:,0]]
        pi=p@J
        U=A.T@(p[:,None]*B)
        W=U.sum(1)
        assert abs(U-U.T).max()<1.e-12
        assert np.linalg.eigvalsh(U).min()>-1.e-12
        h=U/np.outer(W,W)
        assert np.isclose(p@h[s0,s1],np.sum(U*h))
        trap=np.arange(256)
        def step(x):
            result=0.
            for e in range(8):
                alt=trap^(1<<e)
                weight=(p/(p+p[alt]))[:,None]
                result+=weight*x+(1-weight)*x[alt]
            return result/8
        F=J.copy()
        for m in range(6):
            H=F/pi
            M=(A.T@(p[:,None]*H))/W[:,None]
            C=M.T@U@M
            D=H.T@(p[:,None]*H)
            assert np.max(np.abs(C@pi-1))<1.e-12
            assert np.max(np.abs(D@pi-1))<1.e-12
            assert np.linalg.eigvalsh(C-1).min()>-1.e-12
            assert np.linalg.eigvalsh(D-C).min()>-1.e-12
            assert np.max(C**2@pi-D.diagonal())<1.e-12
            G=F.copy()
            for _ in range(m):
                G=step(G)
            assert np.max(abs((J/pi).T@(p[:,None]*(G/pi))-D))<1.e-12
            for mask in ([1.,0.],[0.,1.],[1.,1.]):
                q=pi*mask
                assert q@(D**2-C**2)@q>-1.e-12
                for t in (1.,1.1,1.5,2.0,5.0):
                    eta=pi@(C*(C<t))@pi
                    assert q@(D**2)@q>=(q.sum()**2-eta)*t-1.e-12
                    events+=1
            F=step(F)
            trials+=1
            if m and C[0,1]>D[0,1]+1.e-10:
                ordinals+=1
    assert ordinals>0
    return trials,events,ordinals


if __name__ == '__main__':
    print("PA5–11",origins())
    print("PA18–24",cavity())
    print("PA26",frame())
    print("PA27–30",directed(),nested_enumeration())
    print("PA31–33",ranks())
    print("PA34–35",q8_cell())
    print("PA37–49",local_prices())
    print("PA50–60",completion())
    if '--lean' in sys.argv:
        lean()
    print("PA199 PASS. Finite identities and diagnostics only, not a Wilson gap proof.")
