"""Independent deterministic finite checks for SK. No Wilson sampling."""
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
    results = re.findall(r"'Skeleton219\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Skeleton219\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 34
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)

def audit_paths():
    """Enumerate all path event indicator tables and the joint posterior over ordered walls."""
    counts = [0] * 9
    for stride in (1, 2, 3, 5, 11, 43):
        for tilt in (0, 1, 2, 3):
            alphas = []
            for j in range(5):
                a = 1 + (3*tilt + 5*j) % 13
                b = 1 + (2*tilt + 9*j) % 7
                alphas.append([[a + stride, b], [b + a % 2, a + stride * (1 + j % 2)]])
            paths = list(product((0, 1), repeat=len(alphas) + 1))
            q = [math.prod(a[x[i]][x[i+1]] for i, a in enumerate(alphas)) *
                 (1 + 2*x[0]) * (1 + tilt*x[-1]) for x in paths]
            total = sum(q)
            assert total > 0
            n = len(alphas)
            A = np.array(paths, dtype=int)
            w = np.asarray(q, dtype=float) / total
            table = [(A == v).astype(float).T for v in (0, 1)]
            marg = np.column_stack([a @ w for a in table])
            left = np.zeros((n + 1, 2, 2))
            right = left.copy()
            for u, v in product((0, 1), repeat=2):
                left[:, u, v] = table[u] @ (w * table[v][0]) / marg[:, u]
                right[:, u, v] = table[u] @ (w * table[v][n]) / marg[:, u]
            close(left.sum(axis=2), 1.)
            close(right.sum(axis=2), 1.)
            p = np.asarray([[w @ (table[u][0]*table[v][n]) for v in range(2)]
                            for u in range(2)])
            outer = np.outer(marg[0], marg[-1])
            L = p / outer
            J = np.log(L[A[:, 0], A[:, -1]])
            counts[0] += 1
            ss = np.zeros_like(p)
            for u, v, z, t in product((0, 1), repeat=4):
                ss[u,v] += p[z,t] * min(1, L[u,t]*L[z,v]/(L[u,v]*L[z,t]))
            assert np.all(ss * L <= 1.000000000001)
            for m in range(1,16):
                E = np.array([m >> t & 1 for t in range(4)]).reshape(2,2)
                eps = (outer * E).sum()
                ev = E[A[:,0],A[:,-1]]
                pE = w @ ev
                counts[1] += 1
                hh = np.einsum('iax,xy,jby->ijab', left, E, right)
                vals = np.ones(len(w))
                crossed = np.zeros((len(w),len(w)))
                first = np.zeros((len(w),len(w)))
                for i,j in product(range(n+1),repeat=2):
                    z = hh[i,j][A[:, i, None],A[None, :, j]]
                    crossed = np.maximum(crossed,z)
                    if i > j:
                        continue
                    vals = np.minimum(vals,z.diagonal())
                    R = (E @ right[j].T)[A[:,0],A[:,j]]
                    # independent enumeration of the two conditional expectations
                    for a,b in product((0,1),repeat=2):
                        rows = (A[:,i]==a)&(A[:,j]==b)
                        if rows.any():
                            close(w[rows] @ ev[rows],hh[i,j,a,b]*w[rows].sum())
                            close(w[rows] @ R[rows],w[rows] @ ev[rows])
                            counts[2] += 1
                    if i == 0:
                        first = np.maximum(first,(E @ right[j].T)[A[:,0,None],A[None,:,j]])
                close(w @ ev, pE)
                vmax = eps*(1+math.log(1/eps))
                amax = w @ crossed @ w
                assert w @ first @ w <= vmax+1.e-11
                assert amax <= eps*(1+math.log(1/eps))**2 + 1.e-11
                flag = (w @ (ev * (vals < .18)))
                assert flag <= 2*math.sqrt(.18)+1.e-11
                for t in (.01,.03,.11,.25,.4,.7,.93,1.):
                    lower = w @ (ev * (vals < t))
                    assert lower <= 2*math.sqrt(t)+1.e-11
                    upper = w @ (crossed>=t) @ w
                    assert upper <= min(vmax,2*eps*math.log(2/t))/t+1.e-11
                    counts[3] += 1
                B = (L*E).max()
                cycle = sum(math.prod(F0 for F0 in (p[i,j]*E[i,j],p[i,k]*E[i,k],
                               p[h,j]*E[h,j],p[h,k]*E[h,k])) /
                              (marg[0,i]*marg[0,h]*marg[n,j]*marg[n,k])
                             for i,h,j,k in product((0,1),repeat=4))
                assert (p*E*ss).sum()*B**2 +1.e-10 >= cycle >= pE**4-2.e-10
                counts[4] += 1
                # Create the two candidate law by keeping the two ends and resampling.
                corr = L[A[:,0,None],A[None,:,-1]]
                law = corr * np.outer(w,w)
                close(law.sum(axis=1),w)
                close(law.sum(axis=0),w)
                close((law * np.log(corr)).sum(),w @ J)
                assert np.all(crossed >= E[A[:,0,None],A[None,:,-1]])
                counts[5] += 1
                # Nontrivial change in one interior argument, test SK10
                for u,v in product((0,1),repeat=2):
                    dif = abs(hh[1,n-1,u,v] - hh[1,n-1,1-u,1-v])
                    tv1 = abs(left[1,0,0]-left[1,1,0])
                    tv2 = abs(right[n-1,0,0]-right[n-1,1,0])
                    assert dif <= tv1+tv2 + 1.e-13
                    counts[6] += 1
            # augment by an independent periodic return; original is NOT Markov on the arc
            for width in (.05,.25,.75,.995):
                ret = np.array([[1.,1-width],[1-width,1.]])
                weight = ret[A[:,0],A[:,-1]]
                gam = 1/(w @ weight)
                true = gam*weight*w
                ap = (gam*ret)*p
                K = ap/np.outer(ap.sum(1),ap.sum(0))
                dJ = np.log(K[A[:,0],A[:,-1]]) - J
                for sign in (-.5,.5):
                    assert true @ np.exp(sign*dJ) <= math.sqrt(gam)+1.e-10
                    counts[7] += 1
                # explicit folded path: split each return in two via a positive square root
                root = np.linalg.eigh(ret)
                r = (root[1]*np.sqrt(root[0]))@root[1].T
                assert r.min() > 0
                close(r@r,ret)
                for i,b,c in product(range(1,n), (0,1),(0,1)):
                    G = np.zeros_like(p)
                    for xx,yy in product((0,1),repeat=2):
                        G[xx,yy] = gam * r[xx,c]*r[c,yy]*w[
                            (A[:,0]==xx)&(A[:,n]==yy)&(A[:,i]==b)].sum()
                    close(np.linalg.det(G),0)
                    counts[8] += 1
    print("SK1-20 open laws, masks, ordered cuts, thresholds, cycles, entropies, TV, returns, folds",counts)

def tail_tests():
    """Biased competitors, signal-dependent selection and every choice of two retained sites."""
    bank = []
    samples = 0
    for j in range(7):
        u = j + 3
        paths = list(product(range(2), repeat=5))
        pts = np.array(paths)
        C = [[F(0) for _ in (0,1)] for _ in (0,1)]
        w = [math.prod([u*u if a == b else 1+int(a==1) for a,b in zip(x,x[1:])])
                  * (3 if x[0] == 0 else 1) for x in paths]
        den = sum(w)
        for x,weight in zip(paths,w):
            C[x[0]][x[-1]] += F(weight,den)
        mu = list(map(sum,C))
        nu = list(map(sum,zip(*C)))
        L = [[C[a][b]/mu[a]/nu[b] for b in (0,1)] for a in (0,1)]
        w = np.array(w)/den
        J = np.log([float(L[x[0]][x[-1]]) for x in paths])
        H = np.asarray(L,float)[pts[:,0,None],pts[None,:,-1]]
        a = np.outer(w,w)
        for z in (0.,.125,.35,.61,.999,1.):
            D = (1-z+z*H)*a
            ell = np.log(D/a)
            KL = (D*ell).sum()
            close(D.sum(1),w)
            close(D.sum(0),w)
            # if retaining both true endpoints, integrate out all intermediate values of U
            xp = np.array([[float(L[s][t]) for t in (0,1)] for s in (0,1)])
            assert np.min(xp) > 0
            # Coupling constructed by two disintegrations under the true endpoint probability.
            for mask in ([(0,4)],[(1,2),(0,3),(2,3)],
                         [(i,k) for i in range(5) for k in range(i,5)]):
                success = np.zeros_like(a)
                flag = np.zeros_like(a)
                for idx,x in enumerate(paths):
                    ok = np.zeros_like(a, bool)
                    for l,r in mask:
                        ok |= (pts[:,l,None]==x[l]) & (pts[None,:,r]==x[r])
                    all_e = (pts[:,0,None]==x[0]) & (pts[None,:,-1]==x[-1])
                    cond = (1-z)+z*all_e/float(mu[x[0]]*nu[x[-1]])
                    success += cond*w[idx]*ok*max(0,J[idx])
                    flag += cond*w[idx]*ok*(J[idx]>=.5)
                    close((cond*a).sum(),1)
                yy = (success*a).sum()
                assert yy <= KL + 5*math.log(1+yy)+10
                for v in (-.5,0.,.5):
                    for t in (.1,.25,.5):
                        actual = (flag*a*(ell<=v)).sum()
                        bound = 2*math.sqrt(t)+2*math.exp(v-.5)*math.log(2/t)/t
                        assert actual <= bound+1.e-11
                        samples += 1
                bank.append((yy,KL))
    assert max(d for _,d in bank) > .35
    print("SK8-17 biased competitor laws and postselected anchoring rules",len(bank),samples)


def light_cycles():
    # exact incidence count, direct enumerator on small fields, and a positive background
    cases = 0
    for q in (2,3,5,7):
        coords = list(product(range(q), repeat=3))
        n = len(coords)
        L = np.array([[int((x[2]+y[2]-x[0]*y[0]-x[1]*y[1])%q == 0)
                       for y in coords] for x in coords],dtype=np.int64)
        row = np.arange(n)
        col = np.array([coords.index((a,b,(a*a+b*b-r+1)%q)) for a,b,r in coords])
        assert len(set(col)) == n and L[row,col].sum() == 0
        assert np.all(L.sum(axis=1)==n//q) and np.all(L.sum(axis=0)==n//q)
        a = L @ L.T @ L
        assert np.all(a[L.astype(bool)] == (q**3-q+q*q))
        theta = (1-F(1,q**2))/q**3+F(1,q**4)
        assert F(int(a.max()),n*n) == theta
        for B in (F(1),F(q,2)):
            for M in (1,q**4):
                eta = F(1,q**12)
                N = n*M
                curr = B*(1-eta)+eta
                heavy = N*(1-B/q)*(1-eta)+eta
                assert (N//q)*curr + heavy + eta*(N-N//q-1) == N
                limit = (curr/q)**3/curr**2
                assert curr*theta == limit*(1+F(1,q)-F(1,q*q))
                # every class combination exact with hidden copy index when M=1
                if M==1:
                    z0 = eta.denominator*B.denominator
                    kinds = L.copy()
                    kinds[row,col] = 2
                    T = [int(t*z0) for t in (eta,curr,heavy)]
                    assert T[0] > 0
                    for i,j in zip(*np.where(L==1)):
                        if q>3 and cases%23 != 0 and i>0:
                            continue
                        types = (9*kinds+3*kinds[:,j,None]+kinds[i,None,:]).ravel()
                        weights = np.bincount(types,minlength=27)
                        s = sum(int(weights[9*x+3*y+z])*min(T[1]*T[x],T[y]*T[z])
                                for x,y,z in product(range(3),repeat=3))
                        acc = F(s,N*N*T[1]*z0)
                        assert curr*theta<=acc<=curr*theta+(2+curr)/N+eta
                        cases += 1
    print("SK26-27 exact positive triples and counts",cases)


def scale_audit():
    c = 0
    for G,j,r,hs,dc in product((1,2,5,19),range(14),range(1,53),
                                 (1,4,9,49),(F(1,32),F(1,8),F(1),F(2))):
        if dc>G:
            continue
        # SK19 conditional root normalization and adaptive budget
        assert dc*(G/dc)**2 == G*G/dc
        b = j+math.log(hs)+r+7*math.log(1+j)
        t = math.exp(-r/4)/(1+j)**4
        d = math.exp(-r/4)
        inner = 2*G*G*hs*math.exp(j-b)*math.log(2/t)/d/t
        simple = 2*G*G*math.exp(-r/2)/(1+j)**3 * (1+r+4*math.log(1+j))
        assert inner <= simple*(1+1.e-9)
        close(2*G*math.sqrt(t),2*G*math.exp(-r/8)/(1+j)**2)
        c += 1
    print("SK19-25 prices",c)
    for m in (7,13,19,29,61,127):
        n = m*m
        d = m**4
        assert math.prod(F(d-i,d) for i in range(n)) < 1
        flag = sum(math.log1p(-i/d) for i in range(n))
        assert abs(flag+.5)<1/n
        # entropic cap with all possible oriented pairs, finite d
        p = 1 - math.exp(flag)
        assert p*math.log(d) <= math.log(n*(n-1))+5*math.log1p(p*math.log(d))+10
    print("SK15 collision controls",6)


def rank_test():
    """SK31–38. Noncommuting diagonal factors, two frames, both marginal sums."""
    rng = np.random.default_rng(2193831)
    na = nb = nc = 0
    for s in (3, 5, 8, 13):
        for ell in (2, 4, 6, 10):
            for rep in range(12):
                arms = []
                for arm in range(2):
                    # A smooth positive PSD step. The two endpoint permutations
                    # of a given arm must be pulled back before multiplication.
                    raw = rng.uniform(.04, .85, size=(s,s))
                    B = raw @ raw.T + np.eye(s) * (rep+1)/9
                    B /= np.linalg.eigvalsh(B)[-1]
                    mult = rng.uniform(.4, 1.6, size=(ell+1,s))
                    cost = np.prod(mult.max(axis=1))
                    middle = np.diag(mult[0])
                    for d in mult[1:]:
                        middle = (middle @ B) * d[None,:]
                    xl = rng.permutation(s)
                    xr = rng.permutation(s)
                    left = B[xl,:]
                    right = B[:,xr]
                    whole = left @ middle @ right
                    u, sv, vh = np.linalg.svd(middle, full_matrices=False)
                    for h in (2,3,7):
                        trace = np.trace(np.linalg.matrix_power(B,h))
                        majorant = cost*(trace/np.arange(1,s+1))**(ell/h)
                        assert (sv <= majorant + 1.e-10*cost).all()
                        na += s
                    # Keep the smallest interior rank for the prescribed accuracy.
                    smooth = np.linalg.norm(B,axis=0).max()**2
                    tol = math.exp(-rep/5)
                    r = int((sv*smooth > whole.min()*tol/8).sum())
                    approx = left @ (u[:,:r]*sv[:r]) @ vh[:r] @ right
                    assert 1 <= r <= s
                    assert abs(approx/whole-1).max() <= tol/8+1.e-10
                    arms.append((whole,approx,r))
                    nb += 1
                full, low, rprod = [a*b for a,b in zip(*arms)]
                ind = np.arange(s)
                for n in (s, (s+1)//2):
                    ml, mr = [np.eye(n)[rng.permutation(ind)%n] for _ in range(2)]
                    Y = ml.T @ full @ mr
                    ref = ml.T @ low @ mr
                    assert abs(ref/Y-1).max() <= tol/2+1.e-10
                    assert np.linalg.matrix_rank(ref,tol=1.e-10*np.linalg.norm(ref)) <= rprod
                    # Normalize only once, then conjugate by the true marginals.
                    xy = np.sqrt(np.outer(Y.sum(axis=1),Y.sum(axis=0)))
                    sig = np.linalg.svd(Y/xy,compute_uv=False)
                    close(sig[0],1.)
                    close((Y**2/xy**2).sum(),sig@sig)
                    assert np.linalg.norm((ref-Y)/xy,2) <= tol/2+1.e-10
                    if rprod<n:
                        assert sig[rprod] <= tol/2+1.e-10
                    for tau in (.05,.15,.37,1.):
                        j = np.arange(1,n+1)
                        ea = max(j*sig**tau)
                        for q in (2*tau,4*tau,2.):
                            assert sum(sig**q) <= ea*q/(q-tau)+1.e-10
                            nc += 1
    print("SK31-38 singular bounds, arms and moment checks",na,nb,nc)


if __name__ == '__main__':
    audit_paths()
    tail_tests()
    light_cycles()
    scale_audit()
    rank_test()
    if '--lean' in sys.argv:
        lean()
    print("SK complete")
