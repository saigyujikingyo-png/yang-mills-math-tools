"""Read-only independent verification of Local.md, Compression.md and the bridges."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import exp, log, pi, sqrt

import numpy as np

rng = np.random.default_rng(278127)
delta = 1/512


def local_moments():
    # x=chi_1-chi_0. Multiplication by x is the nearest-neighbor recursion
    # on nonzero spins, with a different rule at spin zero.
    powers = [[1]+[0]*6]
    for _ in range(6):
        last = powers[-1]
        new = [last[1]-last[0]]+[last[i-1]+last[i+1] for i in range(1,6)]+[last[5]]
        powers.append(new)
    a, b = ([powers[n][i]-5*powers[n-2][i]+4*powers[n-4][i]
             for i in range(7)] for n in (6,5))
    assert a == [-2,1,-1,-1,1,-1,1] and b == [1,-1,0,0,-1,1,0]
    sensitivity = sum((2*i+1)*(abs(a[i])+2*abs(b[i])) for i in range(1,7))
    assert sensitivity == 94
    assert F(3,4096)*sensitivity < F(1,6)
    assert F(6**4,3**8) < 1 and F(6**2,3**8) < F(1,3)
    print('U7 character coefficients and U11 explicit constants OK')


def inv_word(w):
    return tuple(-i for i in reversed(w))


def reduce_word(w):
    out = []
    for x in w:
        if out and out[-1] == -x:
            out.pop()
        else:
            out.append(x)
    return tuple(out)


def fibonacci_words():
    # X0=x, X1=zxz^{-1}. Check in a free group, before any representation.
    prev = (1,)
    current = (2, 1, -2)
    x, y = prev, inv_word(prev) + current
    for n in range(1, 17):
        x, y = x + y, inv_word(x) + inv_word(y)
        assert len(x) == 5 * 2**(n-1)
        assert reduce_word(x) == current
        prev, current = current, reduce_word(
            current + inv_word(prev) + inv_word(current) + prev
        )
    print('C2 free words through level 16, last unreduced length', len(x))


def tree_paths():
    count = [1, 1]
    for _ in range(20):
        count.append(count[-1]+count[-2])
    ranks = [2*n-1 for n in count]

    def states(r):
        if r < 2:
            yield (r,)
            return
        yield from states(r-1)
        for state in states(r-2):
            yield (r-1,) + state
        yield (r,)

    def length(s):
        # Choose h as a single symbolic letter. Includes every possible wrap.
        r = s[-1]
        cost = (1 if r == 0 else 5 * 2**(r-1)) + 4*ranks[r]
        rank = ranks[r]
        for r in reversed(s[:-1]):
            rank += ranks[r]
            left = (1 if r == 0 else 5 * 2**(r-1)) + 4*ranks[r]
            cost = 2*(left + cost) + 4*rank
        return cost

    old = None
    ancestors = births = compressions = max_length = 0
    top = len(count)-1
    for step, s in enumerate(states(top), 1):
        assert sum(ranks[j] for j in s) == step
        assert sum(count[j] for j in s) <= count[top]
        max_length = max(max_length, length(s))
        if old is None:
            old = s
            continue
        if len(s) > len(old):
            assert s[:-1] == old and s[-1] in (0, 1)
            prefix = s[:-2]
            births += 1
        else:
            assert old[:-2] == s[:-1] and old[-2:] == (s[-1]-1, s[-1]-2)
            prefix = s[:-1]
            compressions += 1
        for j, r in enumerate(reversed(prefix), 1):
            assert r+1 >= 2*j
            k = len(prefix)-j
            assert count[r] >= 2**(j-1)
            assert min(sum(count[i] for i in u[k+1:]) for u in (old, s)) >= 2**(j-1)
            # Capacity both at this parent and on its changed input.
            for h in (k, k+1):
                assert 2*sum(ranks[i] for i in s[h:]) == 2*sum(ranks[i] for i in old[h:])+2
            ancestors += 1
        old = s
    assert old == (top,) and step == ranks[top]
    assert births == compressions == count[top]-1
    assert max_length <= 100 * 2**top
    assert 8**3 * F(1, 512)**2 == F(1, 8)**3
    assert F(512, 6)-16 > 32
    print('C6 states', step, 'births', births, 'compressions', compressions,
          'ancestor comparisons', ancestors, 'max letters', max_length)


def unit(n=3):
    v = rng.normal(size=n)
    return v / np.linalg.norm(v)


def quaternion_angles():
    # Track unit directions and logarithmic magnitudes, including tiny angles.
    count = 0
    worst = 1.
    for case in range(128):
        a = np.array([1., 0., 0.])
        b = unit() if case % 2 else np.array([1., 10.**(-1-case), 0.])
        b /= np.linalg.norm(b)
        va = vb = log(700+case)
        for r in range(1, 22):
            # q = X_r, w = X_{r-1}^{-1}.
            xa, xb = .5*exp(-va), .5*exp(-vb)
            q, w = xb*b, -xa*a
            qr, wr = sqrt(1-xb*xb), sqrt(1-xa*xa)
            normal = np.cross(b, -a)
            sine = np.linalg.norm(normal)
            s = xa*xb*sine
            e = sine*sqrt(1-s*s)
            if r >= 2:
                worst = min(worst, e)
                assert .5 <= e <= 1+1e-14
            v = normal/sine
            # Relative error in the imaginary part of [q,w]-1.
            z = v*(qr*wr-q@w) + np.cross(v, -qr*w-wr*q+np.cross(q, w))
            assert np.linalg.norm(v-z) <= 2*delta
            assert abs(np.linalg.norm(z)**2-(1-s*s)) < 3e-14
            a, b = b, z/np.linalg.norm(z)
            va, vb = vb, va+vb-log(e)
            count += 1
    print('C2 scaled quaternion steps', count, 'minimum e_r after first', round(worst, 8))


def compression():
    # Test all transitions on exact rational logs in base 2, plus a parallel case.
    count = [1, 1]
    for _ in range(88):
        count.append(count[-2]+count[-1])
    H0, C0 = 36, 37
    H = 10*C0
    samples = []
    for u1 in [9, 17, 51, 2000, 10**7]:
        for initial in [0, 1, 10**3, 10**8]:
            u = [F(u1), F(u1), F(2*u1+initial)]
            for i in range(3, len(count)):
                loss = F(int(rng.integers(0, 4097)), 4096)
                u.append(u[-1]+u[-2]+loss)
            samples.append(u)
    extra = samples[0]
    assert all(v+1 <= C0*n for v, n in zip(extra, count))
    tests = 0
    for p, q in product(samples, repeat=2):
        for r in range(2, len(count)):
            old = p[r-1]+q[r-2]
            new = min(p[r], q[r], extra[r])
            if r <= 3:
                assert new-old <= 3*C0
            elif max(p[2], q[2]) > H:
                assert old >= C0*count[r] and new <= old
            else:
                assert new-old <= 18*H
            tests += 1
    # The p=q parallel choice can have t_1>0 and t_2=0. Only the new record
    # can preserve the current size at compression from [F_1,F_0] to F_2.
    assert extra[2] == 18 and 2*9 == extra[2]
    a = su([sqrt(1-2.**-20), 2.**-10, 0, 0])
    b = su([sqrt(1-2.**-20), 0, 2.**-10, 0])
    z = su([sqrt(.5), 0, 0, sqrt(.5)])
    assert np.linalg.norm(z@a@z.conj().T-b)<1e-14
    parallel = a@a.conj().T@a.conj().T@a
    rotated = a@b@a.conj().T@b.conj().T
    assert np.linalg.norm(parallel-np.eye(2)) < 1e-14
    assert np.linalg.norm(rotated-np.eye(2)) > 2.**-20
    with localcontext() as ctx:
        ctx.prec = 70
        phi = (Decimal(1)+Decimal(5).sqrt())/2
        assert abs(1/phi+1/(phi*phi)-1) < Decimal('1e-66')
        gamma = 2*Decimal(2).ln()/phi.ln()
        print('C3 rational log pairs', tests, 'gamma', str(gamma)[:17])


def kernel_checks():
    # Exact successive coefficient ratios in the integral for I_m.
    tested = 0
    for m in range(1, 41):
        for j in range(32):
            ratio = F(2*j+1, 2*(j+m+1)) / ((2*j+2)*(2*j+1))
            assert ratio == F(1, 4*(j+1)*(j+m+1))
            tested += 1
    # Repeated edges: u i u^{-1} i^{-1} along u=exp(theta*j) has real
    # part cos(2 theta). This is even under u -> -u and nonconstant.
    a = su([0.,1.,0.,0.])
    q = []
    for theta in np.arange(8)*pi/4:
        u = su([np.cos(theta),0.,np.sin(theta),0.])
        q.append(np.trace(u@a@u.conj().T@a.conj().T).real/2)
    q = np.array(q)
    assert np.max(abs(q-np.roll(q,4))) < 1e-14 and max(q)-min(q)>1.99
    assert np.max(abs(q - np.cos(2*np.arange(8)*pi/4))) < 1e-14
    print('A1 coefficient ratios', tested, 'repeated-edge witness OK')


def su(q):
    a,b,c,d = q
    return np.array([[a+1j*b, c+1j*d], [-c+1j*d, a-1j*b]])


def full_cycle_bridges():
    # A reflecting rectangle and ALL offsets of a three-site transverse cycle.
    # Every step uses three real shifted copies of the same table of links.
    points = list(product(range(2), range(3)))
    dim, nv = 8, len(points)
    field = {(x, y, e):su(unit(4)) for x,y in points for e in (0,1)}
    I = np.eye(dim, dtype=complex)
    rows = [[] for _ in points]
    for i, (x,y) in enumerate(points):
        for e in (0,1):
            pt = (x+int(e==0), y+int(e==1))
            if pt not in points:
                continue
            j = points.index(pt)
            W = np.array([[1.]])
            for shift in range(3):
                W = np.kron(W, field[x,(y+shift)%3,e])
            rows[i].append((j, 1/8, W))
            rows[j].append((i, 1/8, W.conj().T))
    P, K = np.zeros((nv,nv)), np.zeros((nv*dim,nv*dim), dtype=complex)
    ix = [slice(i*dim, (i+1)*dim) for i in range(nv)]
    for i, row in enumerate(rows):
        row.append((i, 1-len(row)/8, I))
        for j, p, W in row:
            P[i,j] += p
            K[ix[i],ix[j]] = p*W
    assert np.linalg.eigvalsh(K).min() >= -1e-13
    V = rng.normal(size=nv*dim)+1j*rng.normal(size=nv*dim)
    V /= np.linalg.norm(V)
    pairs = zeros = 0
    for m in (1, 2, 3):
        Km, Pm = [np.linalg.matrix_power(M,m) for M in (K,P)]
        lhs = rhs = 0.
        for x in range(nv):
            paths = [(x,1.,I)]
            for _ in range(m):
                paths = [(j,p*q,U@W) for i,p,U in paths for j,q,W in rows[i]]
            direct, kernel, variance = np.zeros_like(I), np.zeros_like(I), 0.
            vx = V[ix[x]]
            for y in range(nv):
                group = [(p,W) for i,p,W in paths if i==y]
                den = sum(p for p,W in group)
                assert den == Pm[x,y]
                if den == 0:
                    zeros += 1
                    continue
                H = Km[ix[x],ix[y]]
                kernel += H@H.conj().T/den
                mean = H.conj().T@vx/den
                for p,U in group:
                    variance += 2*p*np.linalg.norm(U.conj().T@vx-mean)**2
                    rhs += 2*p*np.linalg.norm(vx-U@V[ix[y]])**2
                    for q,W in group:
                        direct += (p*q/den)*(U@W.conj().T)
                        pairs += 1
            lhs += variance
            assert np.linalg.norm(kernel-direct) < 2e-13
            assert abs(variance-2*np.vdot(vx,vx-direct@vx).real)<2e-13
            assert np.linalg.eigvalsh(direct)[0] >= -1e-13
            # Bound without a positive lower estimate on the endpoint kernel.
            majorant = sqrt(nv * np.linalg.norm((Km@Km)[ix[x],ix[x]], 2))
            assert np.linalg.norm(direct, 2) <= majorant+1e-13
        assert lhs <= rhs+1e-13
        assert abs(rhs-4*np.vdot(V,V-Km@V).real) < 1e-12
        energy = 8*np.vdot(V,V-K@V).real
        assert rhs <= m*energy/2 + 1e-12
    print('U13–14 bridge pairs',pairs,'zero endpoint probabilities',zeros)


if __name__ == '__main__':
    local_moments()
    fibonacci_words()
    tree_paths()
    quaternion_angles()
    compression()
    kernel_checks()
    full_cycle_bridges()
