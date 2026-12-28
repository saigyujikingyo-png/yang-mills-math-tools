"""Offline finite identities for PSM. No sampling of the Wilson measure."""
from fractions import Fraction as F
from itertools import permutations, product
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
        raise RuntimeError('Mathlib cache required for --lean')
    path = here / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Prism258\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Prism258\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert len(expected) == len(set(expected)) == 46
    assert sorted(name for name, _ in results) == sorted(expected)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('PSM Lean declarations', len(expected))


def periods():
    counts = [0, 0, 0, 0, 0]
    for n in range(4, 97):
        for d in range(1, n//4+1):
            length = n+d
            a = (length-d, length+d)
            b = (length+d, length-d)
            assert a == (n, n+2*d) and b == (n+2*d, n)
            assert (a[1]+b[1]) % (2*length) == 0
            counts[0] += 1
        for m, shift in product(range(1, 8), range(-4, 5)):
            length = m*n+shift
            if length <= 0 or length % 2:
                continue
            uv = (length-shift, -length-shift)
            assert (uv[0]-m*n, uv[1]-m*n) == (0, -2*length)
            assert 2*n*length == abs(n*uv[1]-n*uv[0])
            counts[1] += 1
        for j in range(-n//4, n//4+1):
            length = 2*n+4*j
            assert length-2*(n+2*j) == 0
        for p in range(-((n-1)//2), n//2+1):
            b = (4*p+(n-1)//2) % n - (n-1)//2
            c = (4*p-b)//n
            assert -2 <= c <= 2
            assert 4*p == b+c*n and -n < 2*b <= n
            if n % 2:
                for q in (3, 5, 7, 9, 11):
                    w = max(1, 2*((n//q)//2)+1)
                    ref = q*w
                    residues = set()
                    for m in (1, 3, 5, 7):
                        length = m*ref+w
                        h = w + m*(ref-n)
                        assert length % 2 == 0 and length == m*n+h
                        residues.add(h % 4)
                        assert F(p*h, n) == F(b*h, 4*n) + F(c*h, 4)
                        assert (c*h % 4 == 0) == (c == 0)
                    assert residues == {(w+ref-n) % 4}
                    counts[2] += 1
    for p, q, L in product(range(1, 12), range(2, 13), range(2, 12)):
        if p >= q:
            continue
        R = 4*L
        assert (q*R-4*q*L, -q*R-4*q*L) == (0, -2*q*R)
        for h in (0, 2*L):
            axis = h+L//2
            for dx, dt in product(range(-2, 3), repeat=2):
                t, x = h-p*R+dt, p*R+dx
                tm, xm = axis-x, axis-t
                assert (axis-xm, axis-tm) == (t, x)
                assert (tm+xm, tm-xm) == (2*axis-(t+x), t-x)
                assert (t+p*R, x+p*R) == (h+dt, 2*p*R+dx)
                assert (tm+p*R, xm+p*R) == (axis-dx, axis-h+2*p*R-dt)
                counts[3] += 1
        for y, b in product(range(-4,5), repeat=2):
            assert ((y+b)+b,(y+b)-b) == (y+2*b,y)
            counts[4] += 1
    return tuple(counts)


def marked():
    # Positive moments at odd m, and marked spectra extracted without
    # splitting coincident values. All examples use deterministic labels.
    rng = np.random.default_rng(258041)
    labels = np.arange(-3, 4)
    moments, slots = 0, 0
    for trial in range(25):
        lam = np.array([.47, .71, .93, 1.16])
        groups = [rng.choice(labels, 2+(i+trial) % 5) for i in range(len(lam))]
        for s, q in product((.95, 1.7, 2.1), (3, 5, 11, 19, 27)):
            marks = np.array([np.exp(-2j*np.pi*row/q).sum() for row in groups])
            weights = lam**(s*(1+1/q))
            A = np.vander(lam**(2*s), increasing=True).T
            raw = [sum(l**(s*(m+1/q))*z for l,z in zip(lam,marks))
                   for m in (1,3,5,7)]
            sol = np.linalg.solve(A,raw)/weights
            np.testing.assert_allclose(sol,marks,atol=1e-10,rtol=1e-10)
            moments += 1
        for s in (2.0, 4.0, 4.1, 8.0):
            # The outer labels are zero. Distinct interior momenta
            # are recovered from adjacent differences.
            p = np.arange(-2, 3)
            pairs = [(a,b) for a,b in product(p,p)]
            coeff = rng.normal(size=len(pairs)) + 1j*rng.normal(size=len(pairs))
            diffs = [(-a,a-b,b) for a,b in pairs]
            assert len(set(diffs)) == len(pairs)
            y = s*np.arange(-4,5)/11
            phase = np.exp(2j*np.pi*np.outer(y, np.arange(-4,5))/s)
            response = np.zeros((9,9,9), complex)
            for (a,b),c in zip(pairs,coeff):
                response += c*np.exp(2j*np.pi*(-a*y[:,None,None] +
                             (a-b)*y[None,:,None] + b*y[None,None,:])/s)
            inv = np.linalg.inv(phase)
            z = np.einsum('ri,sj,tk,ijk->rst',inv,inv,inv,response,optimize=True)
            target = np.zeros_like(z)
            for d,c in zip(diffs,coeff):
                target[tuple(v+4 for v in d)] = c
            np.testing.assert_allclose(z,target,atol=3e-11,rtol=3e-11)
            slots += len(pairs)
    return moments,slots


def contract(parts, outgoing):
    # Eliminate one binary variable at a time, preserving both open rims.
    def merge(tensors, target):
        out = 1
        for arr, order in tensors:
            axes = sorted(order, key=target.index)
            shape = [2 if v in axes else 1 for v in target]
            out = out * np.asarray(arr).transpose([order.index(v) for v in axes]).reshape(shape)
        return out
    parts = list(parts)
    todo = set().union(*(set(order) for _, order in parts)) - set(outgoing)
    while todo:
        neighbors = {i:{i} for i in todo}
        for _,order in parts:
            for i in order:
                if i in todo:
                    neighbors[i].update(order)
        pick = min(todo,key=lambda i:(len(neighbors[i]), i))
        todo.remove(pick)
        group = [(arr,order) for arr,order in parts if pick in order]
        parts = [(arr,order) for arr,order in parts if pick not in order]
        labels = sorted(neighbors[pick]-{pick})
        assert len(labels) < 20
        parts.append((merge(group,labels+[pick]).sum(axis=-1),labels))
    return merge(parts,outgoing)


def lattice(L, M, K, C, g, rectangle, wrong=False, twist=True):
    """Nearest-neighbour toy lattice. L is the slanted width, 2M the x period.
    A vertical slit acts on two x-wall sites. Its mirror is a horizontal slit.
    The rectangle and strip are generated by independent sets of edges.
    """
    assert L >= 4 and M >= L and M % L == 0
    if rectangle:
        sites = list(product(range(L),range(2*M)))
        vertical = [(a,0) for a in (1,2)]
        horizontal = [(0,(-a) % (2*M)) for a in (1,2)]
        probes = [((1,1),g), ((L-1,L-1),g.conj())]
    else:
        sites = list(product(range(L+1),range(M)))
        vertical = [(a,0) for a in (1,2)]
        horizontal = []
        probes = [((2,1),g)]
    idx = {v:i for i,v in enumerate(sites)}
    duplicate = {v:len(sites)+i for i,v in enumerate(vertical+horizontal)}
    parts = []
    for point,probe in probes:
        assert point not in duplicate
        parts.append((probe,[idx[point]]))

    def add_edge(a,b,direction):
        # The split wall is parallel to a tangential edge.
        if direction == 'x':
            tangent, normal = horizontal, vertical
        else:
            tangent, normal = vertical, horizontal
        if a in tangent or b in tangent:
            assert a not in normal and b not in normal
            parts.append((np.sqrt(K),[idx[a],idx[b]]))
            parts.append((np.sqrt(K),[duplicate.get(a,idx[a]),duplicate.get(b,idx[b])]))
        else:
            parts.append((K,[duplicate.get(a,idx[a]),idx[b]]))

    if rectangle:
        for t,x in sites:
            add_edge((t,x),(t,(x+1)%(2*M)),'x')
            dest = (t+1,x) if t+1<L else (0,(x-(L if twist else 0))%(2*M))
            add_edge((t,x),dest,'t')
        outgoing = []
    else:
        for u,x in sites:
            if u < L:
                add_edge((u,x),(u+1,x),'t')
                add_edge((u,x),(u+1,(x+1)%M),'x')
        outgoing = [idx[a,x] for a in (0,L) for x in range(M)]
    parts.append((C.reshape((2,)*4),
                  [idx[v] for v in vertical]+[duplicate[v] for v in vertical]))
    if rectangle:
        # Left goes to future, right to past under (t,x) -> (L-x,L-t).
        mirror = C.conj() if wrong else C.conj().T
        parts.append((mirror.reshape((2,)*4),
                      [idx[v] for v in horizontal]+[duplicate[v] for v in horizontal]))
    return contract(parts,outgoing)


def mirror():
    rng = np.random.default_rng(258042)
    good, reject_transpose, reject_seam = 0, 0, 0
    # Asymmetric complex C tests the orientation rather than just positivity.
    for L,M in ((4,4),(4,8),(5,5),(6,6)):
        for _ in range(5):
            K = rng.uniform(.13,.4,size=(2,2))
            K = K+K.T+.3*np.eye(2)
            C = rng.normal(size=(4,4)) + 1j*rng.normal(size=(4,4))
            C /= np.linalg.norm(C,ord=2)
            g = rng.normal(size=2)+1j*rng.normal(size=2)
            args = (L,M,K,C,g)
            G = lattice(*args,False)
            target = np.vdot(G,G).real
            assert target>0
            test = lattice(*args,True)
            assert abs(test/target-1)<2e-11, (L,M,test,target)
            good += 1
            if abs(lattice(*args,True,wrong=True)/target-1) > 1e-7:
                reject_transpose += 1
            if abs(lattice(*args,True,twist=False)/target-1) > 1e-7:
                reject_seam += 1
    assert min(reject_transpose,reject_seam) >= good//2
    return good,reject_transpose,reject_seam


def compression():
    # Finite indicator ranks, selectors, cyclic groups, and proper exposed sets.
    plans = [(2,1), (2,3,1), (3,4,2), (2,2,2,3), (5,6), (7,4,3,2)]
    counts = [0,0,0,0]
    for sizes in plans:
        n = sum(sizes)
        U = np.zeros((n,n),complex)
        pieces = []
        pos = 0
        for k in sizes:
            a = np.arange(k)
            U[pos:pos+k,pos:pos+k] = np.exp(2j*np.pi*np.outer(a,a)/k)/np.sqrt(k)
            pieces.append(np.arange(pos,pos+k))
            pos += k
        np.testing.assert_allclose(U@U.conj().T,np.eye(n),atol=2e-13)
        rows = []
        for block in pieces:
            k = len(block)
            # The positive selector is not zero on the excluded blocks.
            H = np.eye(n)*.31
            H[block,block] = .8
            top = np.zeros(n)
            top[block] = 1
            spectral = np.diag(U.conj().T@H@U)
            np.testing.assert_array_equal(np.abs(spectral)>.799,top > 0)
            approx = np.linalg.matrix_power(H.T@H/.8**2,19)
            np.testing.assert_allclose(approx,np.diag(top),atol=1e-13)
            counts[0] += 1
            for j in range(1,k):
                R = np.eye(n)
                R[np.ix_(block,block)] = np.roll(np.eye(k),j,axis=0)
                z = np.diag(U.conj().T@R@U)
                np.testing.assert_allclose((U*z)@U.conj().T,R,atol=2e-12)
                assert abs(np.dot(top,z))<2e-12
                assert np.isclose(np.trace(R),n-k)
                assert np.max(abs(np.diag(np.diag(top)@R)))<2e-12
                rows.append(z*top)
                counts[1] += 1
            if k > 1:
                z = np.exp(2j*np.pi*np.arange(k)/k)*(.41+.23j)
                for j in range(1,3*k):
                    if j % k:
                        assert abs(np.sum(z**j)) < 1e-11
                        counts[2] += 1
        A = np.array(rows)
        assert np.linalg.matrix_rank(A,tol=1e-10)==n-len(pieces)
        for prefix in range(1,len(pieces)+1):
            ind = np.zeros(n)
            for b in pieces[:prefix]:
                ind[b] = 1
            assert np.linalg.norm(A@ind)<1e-11
            counts[3] += 1
    return tuple(counts)


def selectors():
    # Exact rational verification of all two-filter combinations and support costs.
    tests = [0,0,0]
    for n, d, a, b in product(range(2,10), range(1,7), (-1,0,1), (-1,0,1)):
        W,V = 1+F(a,n**9),1+F(b,n**10)
        co = {i:(-1)**(i-1)*math.comb(d,i) for i in range(1,d+1)}
        poly = sum(ci*cj*W**i*V**j for i,ci in co.items() for j,cj in co.items())
        assert poly == (1-(1-W)**d)*(1-(1-V)**d)
        assert abs(poly-1) <= F(3,n**(9*d))
        tests[0] += 1
    for n,j,v,na,nb in product(range(2,14),range(1,6),range(1,4),range(5),range(1,5)):
        L = n*(2*n+3)
        physical = ((na+1)*L+L)*j*n + nb*v*L
        marked_length = (na+2)*L*n*j + nb*L*v
        assert physical == marked_length
        assert F(1,n**12)*n*L <= F(4,n**9)
        assert F(1,n**12)*L <= F(4,n**10)
        tests[1] += 1
    for x,y,n in product((F(2,3),F(4,5),F(9,8),F(-1,2)),repeat=3):
        n = int(abs(n)*18)
        M = max(1,abs(x),abs(y))
        assert abs(x**n - y**n) <= n * abs(x-y)*M**n
        tests[2] += 1
    return tuple(tests)


def countertests():
    # A pointwise nonnegative leading matrix at every real parameter still
    # does not imply the BR estimate. The second derivative costs 2*T.
    samples = 0
    for T in range(1,31):
        for j in range(-8,9):
            h = F(j,16)
            power = (1+h*h)**T
            a,b = (power+1)/2,(power-1)/2
            assert min(a,b)>=0 and 2*b == power-1
            assert 2*b+1 == power
            assert 2*math.comb(T,1) == 2*T
            samples += 1
    # A norm-one positive-semidefinite projection can have negative entries.
    off = np.array([[1.,-1.],[-1.,1.]])/2
    np.testing.assert_allclose(off@off,off)
    assert np.min(np.linalg.eigvalsh(off)) >= 0 and off[0,1]<0
    return samples


def positive_operator_parts(T):
    U,s,Vh = np.linalg.svd(T)
    return (Vh.conj().T*s)@Vh, (U*s)@U.conj().T


def reduce_tensor(items):
    out = np.array([[1.]])
    for a in items:
        out = np.kron(out,a)
    return out


def product_bound():
    rng = np.random.default_rng(258043)
    count = [0,0]
    for m in (2,3,4):
        for simple in (True,False):
            for _ in range(10):
                r = rng.uniform(.05,1.2,(m,3))
                f = rng.normal(size=(m,3,3,2,2))+1j*rng.normal(size=(m,3,3,2,2))
                if simple:
                    f *= np.eye(3)[None,:,:,None,None]
                    f = f@np.swapaxes(f.conj(),-1,-2)
                bound = []
                for i in range(m):
                    S = np.zeros((2,2),complex)
                    for p,q in product(range(3),repeat=2):
                        left,right = positive_operator_parts(f[i,p,q])
                        S += np.sqrt(r[i-1,p]*r[i,q])*(left+right)
                    bound.append(S)
                S = reduce_tensor(bound)
                R = np.zeros_like(S)
                for q in product(range(3),repeat=m):
                    coeff = math.prod(r[i,q[i]] for i in range(m))
                    term = reduce_tensor(f[i,q[i-1],q[i]] for i in range(m))
                    R += coeff*term
                assert np.linalg.eigvalsh(np.block([[S,R],[R.conj().T,S]])).min()>-1e-7
                count[0] += 1
                if simple:
                    assert np.linalg.eigvalsh(S-R).min()>-1e-8
                    marg = [a.diagonal().real/a.trace().real for a in bound]
                    M = S.trace().real/R.trace().real
                    law = R.diagonal().real.reshape((2,)*m)/R.trace().real
                    actual = [law.sum(axis=tuple(j for j in range(m) if j!=i))
                              for i in range(m)]
                    ref = np.array([math.prod(marg[i][index[i]] for i in range(m))
                                    for index in np.ndindex(law.shape)])
                    assert np.max(law.ravel()-M*ref)<1e-10
                    base = np.array([math.prod(actual[i][index[i]] for i in range(m))
                                     for index in np.ndindex(law.shape)])
                    for u in np.linspace(0,5,16):
                        bad = law.ravel() > M*base*np.exp(m*u)
                        assert law.ravel()[bad].sum() <= m*np.exp(-u)+1.e-10
                        count[1] += 1
    return tuple(count)


def joint_motion():
    # A finite staggered-wall contraction. The joint C need not be separable.
    rng = np.random.default_rng(258044)
    count = [0,0]
    for _ in range(12):
        n = 3
        d = n*n
        p = rng.integers(-2,3,d)
        l = rng.uniform(.3,.95,d)
        M = rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        V = np.linalg.qr(M)[0]
        def marked_diag(z):
            return (V*z)@V.conj().T
        def heat(z):
            return marked_diag(l**z)
        P = marked_diag((np.arange(d)%2)==0)
        Q = np.eye(d)-P
        C = rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        C /= np.linalg.norm(C,2)
        L = C.reshape((n,)*4)
        def slit(X):
            return np.einsum('acdb,dijc->aijb',L,X.reshape((n,)*4)).reshape(d,d)
        np.testing.assert_allclose(slit(np.eye(d)),C,atol=2e-14)
        H = heat(2)
        A = H@C@H
        nodes = np.linspace(.201,.299,9)
        powers = np.arange(-4,5)
        phase = np.exp(2j*np.pi*np.outer(nodes,powers))
        for z in (0.,.3,.06,.01,.002):
            X = heat(z)
            left = H@slit(X)@heat(2-z)
            rows = []
            for angle in nodes:
                U = marked_diag(np.exp(2j*np.pi*angle*p))
                rows.append(np.trace(left@P@U@A.conj().T@U.conj().T@Q))
            coeff = np.linalg.solve(phase,rows)
            assert abs(np.sum(coeff)-np.trace(left@P@A.conj().T@Q))<2.e-9
            assert np.linalg.norm(Q@(left-A)@P) <= 4*z+1.e-12
            count[0] += 1
            if z:
                by_root = sum(l[j]**z*slit(np.outer(V[:,j],V[:,j].conj()))
                              for j in range(d))
                np.testing.assert_allclose(by_root,slit(X),atol=5.e-14)
                # Exact finite expansion after the x shift.
                expanded = np.zeros_like(C)
                for a,c,d0,b in product(range(n),repeat=4):
                    F = np.kron(np.outer(np.eye(n)[a],np.eye(n)[d0]),np.eye(n))
                    G = np.kron(np.eye(n),np.outer(np.eye(n)[c],np.eye(n)[b]))
                    expanded += L[a,c,d0,b]*F@X@G
                np.testing.assert_allclose(expanded,slit(X),atol=3.e-14)
                count[1] += n**4
    return tuple(count)


def permutations_example():
    total = 0
    for n in range(2,8):
        P = np.ones((n,n))/n
        R = np.eye(n)-P
        ref = P/2+R/(2*(n-1))
        rho = np.zeros((n*n,n*n))
        for pi in permutations(range(n)):
            v = np.eye(n)[list(pi)].ravel()/np.sqrt(n)
            rho += np.outer(v,v)/math.factorial(n)
            total += 1
        expected = np.kron(P,P)/n+np.kron(R,R)/(n*(n-1))
        np.testing.assert_allclose(rho,expected,atol=2.e-13)
        np.testing.assert_allclose(np.diag(rho),np.ones(n*n)/n**2,atol=2.e-13)
        assert np.linalg.eigvalsh(4*np.kron(ref,ref)-rho).min()>-1e-11
    return total


if __name__ == '__main__':
    for test in (periods, marked, mirror, compression, selectors, countertests,
                 product_bound, joint_motion, permutations_example):
        print('PSM',test.__name__,test(),flush=True)
    if '--lean' in sys.argv:
        lean()
