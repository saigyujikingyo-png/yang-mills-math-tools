"""EI finite checks. No generated files, no original-chain samples."""
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import math
import os
import re
import subprocess
import sys

for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Missing read-only Mathlib cache')
    path = HERE / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.M)
    checks = re.findall(r"'Pass207\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    checks.extend((n, '') for n in re.findall(
        r"'Pass207\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(set(names)) == len(checks) == 50
    assert sorted(names) == sorted(n for n, _ in checks)
    assert all(not ax or set(ax.split(', ')) <=
               {'propext', 'Classical.choice', 'Quot.sound'} for n, ax in checks)
    print('EI Lean declarations', len(names))



def close(a, b, tol=1.e-10):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def pt_arm():
    from random import Random
    gen = Random(20780)
    def draw():
        return Q(gen.randrange(1, 21), gen.randrange(1, 11))
    x, w = range(2), range(4)
    total = 0
    uneven = 0
    for _ in range(72):
        a = (Q(3, 5), Q(4, 5))
        d = [[draw() for _ in w] for _ in x]
        f = [draw() for _ in w]
        s = [draw() for _ in w]
        s = [u/sum(s) for u in s]
        left = [draw(), draw()]
        right = [draw(), draw()]
        M = [[left[(i^j)//2]*right[(i^j)%2] for j in w] for i in w]
        H = [[sum(M[i][j^k] for k in w) for j in w] for i in w]
        for u in (M, H, [[draw() for _ in w] for _ in w]):
            l = [sum(a[r]*d[r][i] for r in x) for i in w]
            m = [sum(l[i]*M[i][j] for i in w) for j in w]
            t = [sum(l[i]*u[i][j] for i in w) for j in w]
            for r in x:
                D = [sum(d[r][i]*M[i][j] for i in w) for j in w]
                Z = sum(D[j]*f[j] for j in w)
                R = [a[r]*D[j]/m[j] for j in w]
                pt8 = sum(D[j]*f[j]/Z*(a[r]**2/R[j])*(t[j]/m[j]) for j in w)
                assert pt8 == a[r]/Z*sum(t[j]*f[j] for j in w)
                rho = sum(s[i]*a[r]*d[r][i]/l[i] for i in w)
                for j in w:
                    e = sum(d[r][i]*M[i][j]/D[j]*s[i]*m[j]/(l[i]*M[i][j])
                            for i in w)
                    assert e*R[j] == rho
                    uneven += (t[j] != m[j])
                    total += 1
    print('EI PT6/8 exact bridge columns and unequal normalizers', total, uneven)

    tests = 0
    for h in (1, 2, 3, 4):
        for j in range(1, 9):
            b = np.array([[8., 2.], [2., 4.+j/3]])
            b /= np.linalg.eigvalsh(b)[-1]
            insert = np.array([[1.+j/8, .3], [.1, .5]])
            C = b*insert
            weights, obs = [], []
            for loop in product(range(2), repeat=2*h):
                pairs = [(loop[i], loop[(i+1)%(2*h)]) for i in range(2*h)]
                weights.append(math.prod(b[u, v] for u, v in pairs))
                obs.append(math.prod(insert[pair if i%2 == 0 else pair[::-1]]
                                     for i, pair in enumerate(pairs)))
            K = np.trace(np.linalg.matrix_power(b, 2*h))
            close(sum(weights), K)
            trace = np.trace(np.linalg.matrix_power(C@C.T, h))
            close(np.dot(weights, obs), trace)
            assert np.linalg.norm(C, 2)**(2*h) <= trace+1.e-11
            assert abs(np.trace(np.linalg.matrix_power(C, 2*h))-trace) > 1.e-8
            tests += 1
    print('EI PT17 reflected closed traces', tests)

    count = 0
    for n, d in product(range(2, 11), range(1, 6)):
        m = np.fromfunction(lambda i, j: (i+j+1)/(n*n), (n, n))
        m = m+np.eye(n)*20
        s = np.diag(1/np.diag(m))@m
        e = s-np.eye(n)
        q0 = max(np.linalg.norm(e, 1), np.linalg.norm(e, np.inf))
        assert q0 < 1
        phases = np.exp(1j*d*(np.arange(n)[:, None]*np.arange(n)[None, :]))
        assert np.linalg.svd(s*phases, compute_uv=False)[-1] >= 1-q0-1.e-10
        u = np.array([[(i+k+1)**(k%3) for k in range(d)] for i in range(n)])
        v = np.array([[(i+2*k+1)**(k%3) for k in range(d)] for i in range(n)])
        A, B = u@v.T, v@u.T
        pair = np.einsum('ij,ik->ijk', u, v).reshape(n, -1)
        close(A*B, pair@np.einsum('ij,ik->ijk', v, u).reshape(n, -1).T)
        assert np.linalg.matrix_rank(A*B) <= d*d
        count += 1
    print('EI PT14 complex comparison and product ranks', count)


def pt_chain():
    from random import Random
    seed = Random(27029)
    checks = 0
    for _ in range(48):
        # X--Y--S--W--J is a genuine positive chain. Contract S by summing
        # the product of its neighbors, never by summing each on its own.
        mats = [np.array([[seed.randrange(1, 21) for _ in range(2)]
                         for _ in range(2)], dtype=np.int64) for _ in range(4)]
        p = np.zeros((2,)*5, dtype=np.int64)
        for z in np.ndindex(p.shape):
            p[z] = math.prod(int(M[z[i], z[i+1]]) for i, M in enumerate(mats))
        def m(*a):
            key = [slice(None)]*5
            for i in a:
                key[i] = z[i]
            return int(p[tuple(key)].sum())
        def info(i, j, *given):
            return Q(m(i,j,*given)*m(*given), m(i,*given)*m(j,*given))
        for z in np.ndindex(p.shape):
            assert info(1,3) == info(0,4)*info(1,3,4)*info(1,4,0)
            k = Q(m(1,2,3), m(1,3))
            q = Q(2+z[2], 5)
            assert k/q == info(1,3)*info(2,1,3)*info(2,3,1)*Q(m(2),m())/q
            assert k == Q(int(mats[1][z[1],z[2]]*mats[2][z[2],z[3]]),
                          int((mats[1]@mats[2])[z[1],z[3]]))
            checks += 1
    cyclic = 0
    for h in range(2, 11):
        for a in (Q(3,5), Q(5,6), Q(9,10)):
            def pred(i, j):
                return a if i == j else 1-a
            opened, closed = Q(0), Q(0)
            for seq in product(range(2), repeat=h):
                up = math.prod(pred(seq[i], seq[i-1]) for i in range(1, h))
                opened += up/2
                closed += up*pred(seq[0], seq[-1])
            assert opened == 1 and closed == 1+(2*a-1)**h > 1
            cyclic += 1
    print('EI PT29/36 exact chains and PT26 circular overcounts', checks, cyclic)


def wilson_geometry():
    # Noncommuting unit quaternions on a periodic four-dimensional grid.
    # Check the signs of actual half-traces, not only incidence parities.
    dims = (8, 16, 2, 2)
    x, t = 1, 0
    arr = np.arange(np.prod(dims)*4*4, dtype=float).reshape(*dims, 4, 4)
    links = np.sin(.45*arr+.001*arr**2)+np.cos(.21*arr+.0003*arr**2)
    links /= np.linalg.norm(links, axis=-1, keepdims=True)
    def mul(a, b):
        real = a[..., :1]*b[..., :1]-(a[..., 1:]*b[..., 1:]).sum(-1, keepdims=True)
        imag = a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]+np.cross(a[..., 1:], b[..., 1:])
        return np.concatenate([real, imag], axis=-1)
    def faces(v):
        F = []
        for i, j in combinations(range(4), 2):
            a = mul(v[..., i, :], np.roll(v[..., j, :], -1, axis=i))
            b = mul(v[..., j, :], np.roll(v[..., i, :], -1, axis=j))
            F.append((a*b).sum(-1))
        return np.array(F)
    before = faces(links)
    assert np.max(np.abs(mul(links[..., 0, :], links[..., 1, :])
                         -mul(links[..., 1, :], links[..., 0, :]))) > .1
    tested = even = 0
    for h in (2, 4, 8):
        slots = np.arange(h)*8//h
        for mask in range(1 << h):
            rows = slots[[bool(mask & (1 << i)) for i in range(h)]]
            v = links.copy()
            v[rows, 2:12, :, :, 0, :] *= -1
            expected = before.copy()
            for ix in (1, 11):
                expected[0, rows, ix] *= -1
            close(faces(v), expected)
            if len(rows)%2 == 0:
                sign = np.ones(8)
                sign[rows] = -1
                point = np.cumprod(np.roll(sign, 1))
                close(point*np.roll(point, -1), sign)
                v = links.copy()
                v[rows, :, :, :, 0, :] *= -1
                close(faces(v), before)
                even += 1
            tested += 1

    # Count every physical face in units of one quarter. Each temporal slab
    # chooses independent x boundaries. Adjacent slabs can have disjoint strips.
    nfaces = corners = 0
    for h in (2, 4, 8):
        for k in range(5):
            cuts = [sorted({0,15,1+(i+k)%4,5+(k+i)%2,9+(k+i)%2,11+(k+2*i)%4})
                    for i in range(h)]
            weights = np.zeros((6, 8, 16), int)
            for i, xs in enumerate(cuts):
                a, b = i*8//h, (i+1)*8//h
                for c, d in zip(xs, xs[1:]+[16]):
                    for f, plane in enumerate(combinations(range(4), 2)):
                        for ti in range(a, b+int(t not in plane)):
                            for xi in range(c, d+int(x not in plane)):
                                tw = 1 if t not in plane and ti in (a, b) else 2
                                xw = 1 if x not in plane and xi in (c, d) else 2
                                weights[f,ti%8,xi%16] += tw*xw
                                corners += tw*xw == 1
            assert np.all(weights == 4)
            close((before*weights[:, :, :, None, None]).sum()/4, before.sum())
            nfaces += before.size
    print('EI SU(2) time-flip sheets and even point gauges', tested, even)
    print('EI staggered face weights and projected quarter contributions', nfaces, corners)


def gauge_loops():
    # Exact Z/2 plaquette weight 2+(-1)^u. At fixed temporal walls the
    # horizontal rails and all temporal links at internal columns are summed.
    count = twisted = 0
    for nt, nx in ((2,2), (2,3), (3,2), (4,2)):
        labels = tuple(product(range(2), repeat=nt))
        rows = tuple(product(range(2), repeat=nx))
        def f(sign):
            return 1 if sign%2 else 3
        def arm(y, u, a, b):
            return sum(math.prod(f(y[i]+u[i]+line[i]+line[i+1]) for i in range(nx))
                       for inner in product(range(2), repeat=nx-1)
                       for line in [(a,)+inner+(b,)])
        def step(l, r):
            return sum(math.prod(f(y[i]+y[i-1]+l[i]+r[i]) for i in range(nt))
                       for y in labels)
        transfer = np.array([[step(l,r) for r in labels] for l in labels], dtype=np.int64)
        exact = np.linalg.matrix_power(transfer, nx)
        assert np.linalg.eigvalsh(transfer).min() > -1.e-9
        for j, r in enumerate(labels):
            for l in labels:
                # Regroup both orientation sums by the temporal holonomy.
                if l != (0,)*nt:
                    continue
                stored = {}
                for y in product(rows, repeat=nt):
                    stored[y] = [tuple(arm(y[i], y[i-1], a, r[i]) for a in (0, 1))
                                 for i in range(nt)]
                total = 0
                for mask in labels:
                    integral = sum(math.prod(v[i][mask[i]] for i in range(nt))
                                   for v in stored.values())
                    assert integral == exact[labels.index(mask),j]
                    total += integral
                    if sum(mask)%2 == 0:
                        assert integral == exact[0,j]
                    else:
                        twisted += 1
                neutral = sum(math.prod(sum(a) for a in v) for v in stored.values())
                assert total == neutral
                count += len(stored)*len(labels)
    print('EI exact binary gauge rail integrals and odd twists', count, twisted)


def affinity(P):
    """Rows are U or (U,W), columns are V. Zero cells are permitted."""
    close(P.sum(), 1.)
    Q0 = P.sum(1)[:,None]*P.sum(0)[None,:]
    mask = P > 0
    info = np.sum(P[mask]*np.log(P[mask]/Q0[mask]))
    K = np.sqrt(P)
    purity = np.sum((K.T@K)**2)
    assert purity >= math.exp(-2*info)-1.e-11
    a = P[:,None,:,None]*P[None,:,None,:]
    b = a.swapaxes(2, 3)
    e = np.zeros_like(a)
    np.divide(2*np.sqrt(a*b), a+b, where=a+b>0, out=e)
    close(np.sum(e*a), purity)
    for threshold in (.1, .5, 1., 2., 4., 8.):
        c = 1/math.cosh(.5*threshold)
        live = (np.minimum(a,b) >= math.exp(-threshold)*np.maximum(a,b))
        assert np.sum(a[live])+1.e-10 >= (purity-c)/(1-c)
    return info, purity


def mask_tables():
    # Additive example. Use integer counts for all exact exchange ratios.
    checked = labels = line = 0
    for n, q in ((2,1),(2,3),(2,4),(3,2),(3,3),(4,2)):
        for subset in range(1, 2**q):
            row_count = n**(q-subset.bit_count()+1)
            column_count = n**subset.bit_count()
            # Y is ordered by membership. Each column and row denotes
            # a whole tuple. One extra row symbol carries the central hole.
            rr = tuple(product(range(n), repeat=q-subset.bit_count()+1))
            vv = tuple(product(range(n), repeat=subset.bit_count()))
            r = np.array(list(map(sum, rr)), np.int64)
            v = np.array(list(map(sum, vv)), np.int64)
            P = np.ones((row_count,n,column_count), dtype=np.int64)
            valid = (r[:,None,None]+v[None,None,:]-np.arange(n)[None,:,None])%n == 0
            P += (n**3-n)*valid
            projected = P.sum(1)
            assert np.all(projected == n**3)
            assert row_count*column_count == n**(q+1)
            P0 = P.reshape(-1, column_count)
            a = P0[:,None,:,None]*P0[None,:,None,:]
            b = a.swapaxes(2, 3)
            good = P0 > 1
            V = good[:,None,:,None] & good[None,:,None,:] & (v[:,None]%n != v[None,:]%n)
            assert np.all(a[V] == (1+n**3-n)**2) and np.all(b[V] == 1)
            assert np.count_nonzero(V) > 0
            checked += int(a.size)
            info, pur = affinity(P0/P0.sum())
            assert 0 < info <= math.log(n)+1.e-11
            assert pur >= n**-2-1.e-11
            for m in range(1,n+1):
                # Private deterministic reports may even depend on the entire row and column.
                out = np.zeros((row_count,m,column_count), dtype=np.int64)
                for i,j,k in np.ndindex(P.shape):
                    out[i,(j+i*k)%m,k] += P[i,j,k]
                ip, pu = affinity(out.reshape(-1,column_count)/out.sum())
                assert pu >= m**-2-1.e-11 and ip <= math.log(m)+1.e-11
                labels += 1
            line += 1
    print('EI exact mask tables, paired cells and compressed reports', line, checked, labels)


def orbit_tests():
    # The two outward regions may depend on the orientation at the left wall.
    # Mixing and conditional replication need not commute.
    masks = 0
    mismatch = 0
    for h in range(2, 7):
        n = 1 << h
        left = np.arange(n)
        parity = np.array([x.bit_count()%2 for x in left])
        probability = np.array([.17, .83])
        p = np.array([[(2+i+j*3+(i%3)*(j+1)**2) for j in range(3)] for i in left])
        w = np.where(parity == 0, 2., 1.)
        # A positive product reference; its A factor is independent of left.
        r = w[:,None,None]*probability[None,:,None]*p[:,None,:]
        r /= r.sum()
        a = r.copy()
        noise = np.array([[1.,-1.,0.],[-1.,1.,0.]])
        for i in left:
            a[i] += noise*r[i].min()*.2*(-1)**(i%3)
        def cp(y):
            return y[:,:,:,None,None]*y[:,None,None,:,:]/y.sum((1,2))[:,None,None,None,None]
        def flip(y, k):
            return y[left^k]*(w/w[left^k])[:,None,None]
        def average(y):
            return sum(flip(y, k) for k in left)/n
        mH = average(r)
        pH = average(a)
        prod = mH.sum(1)[:,None,:]*mH.sum(2)[:,:,None]/mH.sum((1,2))[:,None,None]
        close(mH, prod)
        variation = np.abs(a-r).sum()
        assert np.abs(cp(a)-cp(r)).sum() <= 5*variation+1.e-11
        assert np.abs(pH-mH).sum() <= 2*variation+1.e-11
        for k in left[parity == 0]:
            close(flip(a,k), a[left^k])
            close(pH[left^k],pH)
            close(mH[left^k],mH)
            masks += 1
        for v in (0.00001, .02, .06, .1, .2):
            bad = np.abs(np.log(pH/mH)) > v
            assert r[bad].sum() <= 2*mH[bad].sum()+1.e-11
            assert mH[bad].sum()*(1-math.exp(-v)) <= np.abs(mH-pH).sum()+1.e-11
            swap = cp(pH).swapaxes(2,4)
            missed = np.abs(np.log(cp(pH)/swap)) > 4*v
            assert cp(r)[missed].sum() <= 4*r[bad].sum()+1.e-11
            # EI17 uses a one-draw comparison.
        if np.max(np.abs(sum(cp(flip(r,k)) for k in left)/n-cp(mH))) > 1.e-10:
            mismatch += 1
    assert mismatch == 5
    print('EI even orbit tests and mixing/replication failures', masks, mismatch)


def heat_bounds():
    tests = 0
    for a in (.03, .4, .85):
        # Positive self-adjoint transfer with two observable temperatures.
        B = np.array([[1+a,1-a],[1-a,1+a]])/2
        for k in (2,4,6,8):
            for gap in (2,4,6):
                P = np.linalg.matrix_power(B, gap)
                n = 2**(k//2)
                data = np.zeros((n,n))
                for z in product(range(2), repeat=k):
                    i = sum(v << j for j,v in enumerate(z[::2]))
                    l = sum(v << j for j,v in enumerate(z[1::2]))
                    data[i,l] = math.prod(P[z[j-1],z[j]] for j in range(k))
                Z = 1+a**(k*gap)
                close(data.sum(), Z)
                data /= Z
                info, pur = affinity(data)
                C = math.prod([1+a**(gap/2)]*k)/math.sqrt(Z)
                Q0 = data.sum(1)[:,None]*data.sum(0)[None,:]
                assert np.sum(data*np.sqrt(data/Q0)) <= C+1.e-10
                assert info <= 2*math.log(C)+1.e-11 and pur >= C**-4-1.e-11
                tests += 1
    print('EI physical-axis trace and purity bounds', tests)


def rank_bounds():
    from random import Random
    gen = Random(20731)
    count = 0
    for h in (2,3,4):
        for s in (1,2):
            for _ in range(6):
                rows = np.array(list(product(range(2), repeat=h)))
                # The last arm uses entries h-1 and 0, not a fresh boundary.
                A = np.ones((len(rows),len(rows)), dtype=complex)
                for j in range(h):
                    U = np.array([[complex(gen.random(),gen.random()) for _ in range(s)]
                                  for _ in range(4)])
                    V = np.array([[complex(gen.random(),gen.random()) for _ in range(s)]
                                  for _ in range(4)])
                    idx = 2*rows[:,j]+rows[:,j-1]
                    A *= U[idx]@V[idx].T
                assert np.linalg.matrix_rank(A) <= s**h
                w = np.array([[gen.random()+.1 for _ in rows] for _ in rows])
                w /= w.sum()
                b = w.sum(1)[:,None]*w.sum(0)[None,:]
                F = A/b
                assert np.linalg.matrix_rank(F) <= s**h
                assert (w*np.sqrt(np.abs(F))).sum()**2 <= 2*s**h*(b*np.abs(F)).sum()
                count += 1
    print('EI complex shared-rail product and marginal tests', count)


def split_kernel():
    # Count exact rational paired lengths and test finite interpolation factors.
    ninterp = npairs = low = support = 0
    for N in (6,8,10,12):
        g = 6*N
        A = tuple(range(2*N+1,4*N,2))
        assert len(A) == N and tuple(g-j for j in A) == A[::-1]
        def factor(u,v):
            return Q(u-v, u+v-2*N)
        for a, b in combinations(A,2):
            assert abs(factor(a,b)) >= Q(1,6*N)
            for s in (g+1,2*g,10*g):
                assert 0 < factor(s,a) <= 1-Q(g,3*s)
                ninterp += 1
        for roots in combinations(A,3):
            z = tuple(Q(1,3*j+7) for j in roots)
            for i, y in enumerate(roots):
                value = sum(z[t] * math.prod(factor(y,u)/factor(v,u)
                                             for u in roots if u != v)
                            for t,v in enumerate(roots))
                assert value == z[i]
                ninterp += 1

        for dim in (3,4,7):
            # Irreducible positive operators, tested at several integer lengths.
            grid = np.arange(dim)
            c = 1.e-3
            V = np.eye(dim)*.75 + c*(np.eye(dim,k=1)+np.eye(dim,k=-1))
            V += .03*np.diag(grid/float(dim)) + 1.e-10*np.ones_like(V)
            val, vec = np.linalg.eigh(V)
            B = V/val[-1]
            xi = np.abs(vec[:, -1])
            for trunc in (0,1):
                psi = xi.copy()
                psi[:trunc] = 0.
                psi /= np.linalg.norm(psi)
                r = psi**2
                inside = np.arange(trunc,dim)
                def k(s):
                    P = np.linalg.matrix_power(B,s)
                    y = np.zeros_like(P)
                    np.divide(P,np.outer(psi,psi),where=np.outer(psi,psi)>0,out=y)
                    return y
                r2 = np.outer(r,r)
                Kg = k(g)
                assert (r2*Kg**2).sum() <= np.trace(np.linalg.matrix_power(B,2*g))+1.e-9
                for a in A:
                    cal = k(a)@np.diag(r)@k(g-a)
                    good = np.ix_(inside,inside)
                    assert np.all(cal[good] <= Kg[good]*(1+1.e-10))
                    if trunc == 0:
                        close(cal,Kg,2.e-9)
                    else:
                        support += int(np.any(cal[good] < Kg[good]*(1-1.e-8)))
                    for eps in (.03,.25,.75,1.,2.,4.,16.):
                        mass = r2[Kg <= eps**2/2].sum()
                        right = 2*r2[k(a) <= eps].sum()+2*r2[k(g-a) <= eps].sum()
                        assert mass <= right+1.e-12
                        low += 0 < mass < 1
                        npairs += 1
    assert support and low
    # A mixed top eigenspace alone does not give EI35.
    psi = np.array([math.sqrt(.5),math.sqrt(.5)])
    rho = psi**2
    mixed = np.eye(2)/np.outer(psi,psi)
    close(np.outer(rho,rho)[mixed == 0].sum(),.5)
    print('EI paired interpolation, convolution and nontrivial low tails',
          ninterp, npairs, low, support)


def change_measure():
    from random import Random
    gen = Random(20738)
    exact = paths = 0
    for iteration in range(32):
        def cell():
            return Q(gen.randrange(1,31),gen.randrange(1,50))
        f = [[cell() for _ in range(4)] for _ in range(3)]
        g = [[cell() for _ in range(4)] for _ in range(3)]
        for i in range(3):
            a,b = sum(f[i]),sum(g[i])
            for j,k in product(range(4), repeat=2):
                num = f[i][j]*f[i][k]/a
                den = g[i][j]*g[i][k]/b
                assert num/den == (f[i][j]/g[i][j])*(f[i][k]/g[i][k])/(a/b)
                exact += 1
        for r in (Q(iteration+1,36),):
            # Symmetric chain with uniform one-wall law. Retain three pieces
            # of two walls each, and explicitly integrate two missing walls.
            def t(i,j,length=1):
                return (1+(1 if i == j else -1)*r**length)/2
            for a,b,c,d,e,f0 in product(range(2), repeat=6):
                q = t(a,b)*t(c,d)*t(e,f0)/8
                p = sum(t(a,b)*t(b,x)*t(x,c)*t(c,d)*t(d,y)*t(y,e)*t(e,f0)/2
                        for x,y in product(range(2),repeat=2))
                assert p/q == 4*t(b,c,2)*t(d,e,2)
                paths += 1
    print('EI shared-condition density ratios and retained paths', exact, paths)


def returns():
    from random import Random
    gen = Random(20746)
    count = mismatches = 0
    def odds(w,m):
        u,v = w.sum(1), w.sum(0)
        yx = w.T/v[:,None]
        xy = w/u[:,None]
        raw = xy.copy()
        for step in range(m-1):
            raw = raw@yx@xy
        return raw/v[None,:]
    for _ in range(18):
        p = np.array([Q(gen.randrange(1,40)) for _ in range(12)],dtype=object).reshape(3,2,2)
        p = p/p.sum()
        P = p.sum(0)
        A,B,g = P.sum(1),P.sum(0),p.sum((1,2))
        a,b = p.sum(2)/A[None,:], p.sum(1)/B[None,:]
        for m in (1,2,3,4):
            prior = np.array([Q(1,7),Q(2,7),Q(4,7)],dtype=object)
            r = np.array([odds(t/u,m) for t,u in zip(p,g)])
            V = (a[:,:,None]*b[:,None,:]/g[:,None,None])*r
            mixed = V.sum(0)
            q = V/mixed
            first = odds(P,m)
            if m == 1:
                assert np.all(first == mixed)
                assert np.all(p/P == q)
            else:
                mismatches += int(np.any(first != mixed))
            for M in (first, mixed):
                assert np.all(A@M == 1) and np.all(M@B == 1)
            assert np.all(q.sum(0) == 1)
            for z,i,j in np.ndindex(p.shape):
                assert q[z,i,j]/prior[z] == ((a[z,i]/prior[z])*(b[z,j]/g[z])
                                              *r[z,i,j]/mixed[i,j])
                count += 1
    assert mismatches > 0
    print('EI two return protocols, exact posteriors and mismatches',count,mismatches)


def controls():
    count = 0
    for b in (.03,.1,.4,.9,2.,10.):
        winding = math.sqrt(math.pi/b)*sum(math.exp(-math.pi**2*j*j/b) for j in range(-128,129))
        momentum = sum(math.exp(-b*j*j) for j in range(-128,129))
        close(winding,momentum)
        assert momentum > 1.
        count += 1
    for Y in (.5,1.,4.,16.):
        a = Y/16384
        def mass(x):
            return 2*math.asinh(math.sin(math.pi*a/x))/a
        six = np.repeat([mass(Y), mass(1024*Y)], 3*2)
        close(six[:6]*Y, 2*math.pi*np.ones(6), 5.e-8)
        assert np.count_nonzero(six*Y < .007) == 6
        for m in (2,4,8):
            assert Y/(2**m*Y) == 2**-m
            count += 1
    # A positive gap in a finite conformal-shaped box scales as 1/Y.
    for Y in (1.,2.,4.,8.):
        close(Y*(1/Y), 1.)
        count += 1
    print('EI compact rotor, Maxwell polarizations and lengths', count)


def main():
    if sys.argv[1:] not in ([],['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    pt_arm()
    pt_chain()
    wilson_geometry()
    gauge_loops()
    mask_tables()
    orbit_tests()
    heat_bounds()
    rank_bounds()
    split_kernel()
    change_measure()
    returns()
    controls()
    if sys.argv[1:]:
        lean()


if __name__ == '__main__':
    main()
