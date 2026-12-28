"""Deterministic finite checks for LFD. No production gauge fields."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache missing")
    src = here / "Audit.lean"
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    result = subprocess.run(["elan", "run", release, "lean", "-j1",
                             "-DwarningAsError=true", str(src)], env=env, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(result.stdout, end="")
    result.check_returncode()
    namespace = "LatticeFold257"
    facts = re.findall(r"'" + namespace + r"\.(\w+)' depends on axioms: \[([^\]]+)\]",
                       result.stdout)
    facts += [(name, "") for name in re.findall(
        r"'" + namespace + r"\.(\w+)' does not depend on any axioms", result.stdout)]
    declared = re.findall(r"^theorem (\w+)", src.read_text(), re.MULTILINE)
    assert len(facts) == len(declared) == 44
    assert sorted(t for t, _ in facts) == sorted(declared)
    assert all(not ax or set(ax.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for _, ax in facts)
    print("Lean finite lemmas", len(declared))


def adj(A):
    return A.swapaxes(-1, -2).conj()


def random_array(rng, shape):
    return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)


def directions(rng, dim, rank):
    frame = np.linalg.qr(random_array(rng, (dim, dim)))[0][:, :rank]
    return frame @ adj(frame)


def close(x, y, tol=3e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def hs2(A):
    return np.vdot(A, A).real


def direct_sum(array):
    d, n, _ = array.shape
    return np.einsum("st,sij->sitj", np.eye(d), array).reshape(d*n, d*n)


def doubled(M, N):
    # Counting coordinates, with normalized endpoint weights included in M and N.
    s = len(M)
    d = M.shape[-1] * N.shape[-1]
    return np.einsum("stzij,stzkl->siktjl", M, N).reshape(s*d, s*d)


def cycle_trace(A, B):
    current = np.eye(len(A[0]))
    for op, step in zip(A, B):
        current = current @ op @ step
    return np.trace(current)


def mixed_fold(rng):
    cycles = cases = omitted = 0
    for s, z, a, b, width in product((1, 2), (1, 2), (2, 3), (2, 3), (2, 3, 4)):
        M = rng.uniform(.2, 1.5, (s, s, z, a, a)) / (a*math.sqrt(s*z))
        N = rng.uniform(.2, 1.5, (s, s, z, b, b)) / (b*math.sqrt(s*z))
        # Each operator is controlled by the common record once per wall.
        E = np.array([[directions(rng, a, 1+(j % (a-1))) for _ in range(s)]
                      for j in range(width)])
        G = np.array([[directions(rng, b, 1) for _ in range(s)] for _ in range(width)])
        square = square_g = mixed = 0
        for line in product(range(s), repeat=width):
            pair = list(zip(line, line[1:]+line[:1]))
            for aux in product(range(z), repeat=width):
                path = list(zip(pair, aux))
                left = cycle_trace(E[np.arange(width), line],
                                   [M[i,j,k] for (i,j), k in path])
                right = cycle_trace(G[np.arange(width), line],
                                    [N[i,j,k] for (i,j), k in path])
                square += abs(left)**2
                square_g += abs(right)**2
                mixed += left * right.conjugate()
                cycles += 1

        def folded(U, V, A, B):
            ins = [direct_sum(np.array([np.kron(p, q) for p, q in zip(P, Q)]))
                   for P, Q in zip(U, V)]
            return cycle_trace(ins, [doubled(A, B)]*width)

        close(folded(E, E.conj(), M, M), square)
        close(folded(G, G.conj(), N, N), square_g)
        close(folded(E, G.conj(), M, N), mixed)
        missing = folded(E, E, M, M)
        omitted += int(abs(square - missing) > 1e-10)
        assert abs(mixed)**2 <= square*square_g+1e-12
        cases += 1
    assert omitted > cases//2
    return cases, cycles, omitted


def crossing_wall(rng):
    """A word g(b0,b1,b2) sees both sides of the wall, but not the private a."""
    terms = cases = 0
    for s, z, a, b in product((1, 2, 3), (1, 2), (2, 3), (2, 3, 4)):
        spec = (s, s, z)
        M = rng.uniform(.3, 1.2, spec+(a,a)) / (a*math.sqrt(s*z))
        N = rng.uniform(.3, 1.2, spec+(b,b)) / (b*math.sqrt(s*z))
        P = np.array([directions(rng, a, 1) for _ in range(s)])
        full_cost = aa = gg = true_hs = 0
        for first, last in product(range(s), repeat=2):
            left, right = [], []
            K = np.zeros((a*b, a*b), complex)
            for center, i, j in product(range(s), range(z), range(z)):
                A = M[first,center,i] @ P[center] @ M[center,last,j]
                g = np.exp(1j*rng.uniform(-np.pi, np.pi, (b,b,b)))
                B = np.einsum("ij,jk,ijk->ik", N[first,center,i],
                              N[center,last,j], g)
                left.append(A)
                right.append(B)
                K += np.kron(A, B)
                terms += 1
            true_hs += hs2(K)
            # Combine two x copies, then cut in t.
            AA = np.einsum("rij,sij->rs", np.conj(left), left)
            BB = np.einsum("rij,sij->rs", np.conj(right), right)
            full_cost += np.sum(AA*BB)
            aa += hs2(AA)
            gg += hs2(BB)
        close(true_hs, full_cost)
        assert true_hs**2 <= aa*gg+1e-12
        cases += 1
    return cases, terms


def near_budget(rng):
    pairs = misses = 0
    for n, rank, rho in product((4, 6, 8), (2, 3), (.4, .73)):
        # The laboratory has dormant directions with a nonzero but gapped tail.
        I = np.eye(n)
        X = np.diag([1.]*rank+[rho]*(n-rank))
        Q = np.diag([1.]*rank+[0.]*(n-rank))
        detectors = []
        for a in range(rank):
            E = np.zeros((n,n), complex)
            E[a,a] = 1
            E[rank:,rank:] = directions(rng, n-rank, 1)
            detectors.append(E)
        for a, E in enumerate(detectors):
            for b, H in enumerate(detectors):
                G = I-H if a == b else H
                close(np.trace(E@Q@G@Q), 0)
                for u, v in product((4, 9, 16), (4, 11)):
                    tr = np.trace(E@np.linalg.matrix_power(X,u)@G@np.linalg.matrix_power(X,v))
                    close(tr, np.trace(E[rank:,rank:]@G[rank:,rank:]) * rho**(u+v))
                    assert abs(tr) <= n*rho**min(u,v) + 1e-12
                    pairs += 1

        # Exact leakage with a non-preserving random projector.
        for m in range(1,n):
            E = directions(rng,n,m)
            A = Q@E@Q
            close(hs2((I-Q)@E@Q), np.trace(A - A@A))
            assert hs2((I-Q)@E@Q) > 1e-8
            misses += 1
    return pairs, misses


def short_tests(rng):
    """Y has short rows and long columns. Both endpoint records stay classical."""
    projected = dual = small = ramps = 0
    for rank, mul, c in product((2, 3, 4), (1, 3), (1, 2, 5)):
        m, n = rank*mul+1, rank*mul+3
        weights = rng.uniform(.5, 2, (rank, c, mul))
        weights /= np.linalg.norm(weights.reshape(rank, -1), axis=1)[:, None, None]
        for idx in range(c):
            U = np.linalg.qr(random_array(rng, (m,m)))[0]
            V = np.linalg.qr(random_array(rng, (n,n)))[0]
            Y, P = [], []
            for a in range(rank):
                sl = slice(a*mul, (a+1)*mul)
                L = U[:,sl]*weights[a,idx]
                Y.append(L@adj(V[:,sl]))
                P.append(L@adj(U[:,sl]))
            Q = sum(Z@Z for Z in P)
            for a in range(rank):
                vals, basis = np.linalg.eigh(2*P[a]@P[a]-Q)
                chosen = basis[:,vals>1e-11]
                E = chosen@adj(chosen)
                for b in range(rank):
                    close(E@Y[b], Y[b] if a==b else 0)
                    close(hs2(E@Y[b]), hs2(E@P[b]))
                    projected += 1
            # Perturb away from orthogonality. The trace-norm identity holds exactly.
            for eps in (0.,.0001,.05):
                Ys = [Y[a]+eps*random_array(rng, (m,n))/(m+n)
                      for a in range(rank)]
                Ps = []
                for Z in Ys:
                    u, sv, _ = np.linalg.svd(Z,full_matrices=False)
                    Ps.append((u*sv)@adj(u))
                for a,b in product(range(rank),repeat=2):
                    X = adj(Ys[b])@Ys[a]
                    L,sv,R = np.linalg.svd(X)
                    A = (adj(R)@adj(L)).T
                    close(np.vdot(Ys[b],Ys[a]@A.T),sv.sum())
                    close(np.linalg.svd(Ps[b]@Ps[a],compute_uv=False).sum(),sv.sum())
                    dual += 1
                    if eps==0 and a!=b:
                        close(sv.sum(),0)
                        small += 1
            # Tensor conventions, including nonzero leakage to the complement.
            A = np.kron(np.eye(m), directions(rng,n,1))
            E = np.kron(directions(rng,m,1), np.eye(n))
            Q = directions(rng,m*n,rank)
            B, C = Q@E@Q, Q@A@Q
            D = np.eye(m*n)-Q
            close(B@C-C@B,Q@A@D@E@Q-Q@E@D@A@Q)
    for i,j in product(range(1,20),range(1,15)):
        end, delta = F(i,10), F(j,40)
        steps = int((2-end)/delta)+1
        arr = [2-(2-end)*m/steps for m in range(steps+1)]
        assert arr[-1] == end
        for u,v in zip(arr,arr[1:]):
            assert 0 < v < u <= 2 and u + (4-v) < 4+delta
            ramps += 1
    return projected,dual,small,ramps


def individual_branches(rng):
    trials = hidden = polar = equal = 0
    # On a given short-arm label a, the two halves have vectors m_a(p),m_a(q).
    for r in range(2,7):
        slopes = np.linspace(-.6,.6,r)
        for p,q in product(range(16,25),repeat=2):
            pp = (p-20)/10
            qq = (q-20)/10
            basis_p = np.linalg.qr(random_array(rng,(r+1,r+1)))[0]
            basis_q = np.linalg.qr(random_array(rng,(r+2,r+2)))[0]
            P = np.exp(slopes*pp/2)
            Q = np.exp(slopes*qq/2)
            middle = (P*Q+1)/2
            middle[0] = P[0]*Q[0]
            for a in range(r):
                u,v = basis_p[:,a],basis_q[:,a]
                Y = np.outer(u,v.conj())
                E,G = np.outer(u,u.conj()),np.outer(v,v.conj())
                close(E@Y,Y)
                close(Y@G,Y)
                close(np.kron(E,G.conj())@Y.ravel(),Y.ravel())
                A = np.array([P[a],1.])/math.sqrt(2)
                B = np.array([Q[a],1.])/math.sqrt(2)
                if a == 0:
                    A = np.array([P[a]])
                    B = np.array([Q[a]])
                left = sum((x*E)@Y@adj(y*G) for x,y in zip(A,B))
                mid = np.vdot(Y,left)
                close(mid,np.dot(A,B))
                ends = np.dot(A,A)*np.dot(B,B)
                assert abs(mid)**2 <= ends+1e-12
                equal += int(abs(abs(mid)**2-ends) < 1e-12)
                close(mid,middle[a])
                hidden += int(middle[a] < max(middle)-1e-9)
                trials += 1
    # Check the Kraus Cauchy estimate for general rectangular polar factors.
    for m,n,d in product(range(2,7),range(2,7),range(1,6)):
        Y = random_array(rng,(m,n))
        Y /= np.linalg.norm(Y)
        u,sv,vh = np.linalg.svd(Y,full_matrices=False)
        P = (u*sv)@adj(u)
        Q = adj(vh)@(sv[:,None]*vh)
        A = random_array(rng,(d,m,m))
        B = random_array(rng,(d,n,n))
        mid = np.vdot(Y,np.sum(A@Y@adj(B),axis=0))
        left = np.vdot(P,np.sum(A@P@adj(A),axis=0))
        right = np.vdot(Q,np.sum(B@Q@adj(B),axis=0))
        close((left*right).imag,0)
        assert abs(mid)**2 <= (left*right).real+1e-10
        polar += 1
    assert 0 < hidden < trials and 0 < equal < trials
    return trials,hidden,equal,polar


def selected_loss():
    differences = losses = 0
    for i,j,u in product(range(-6,7),range(7),range(1,17)):
        d = F(u,64)

        def logmu(t):
            return i*t+j*t**2+t**4

        total = (logmu(2*d)+logmu(-2*d))/2-logmu(0)
        assert total == 4*j*d*d + 16*d**4
        assert max(logmu(2*d),logmu(-2*d)) == total+2*abs(i)*d
        differences += 1
    for i,j,k in product(range(11),range(11),range(1,11)):
        p,q,gap = F(i,10),F(j,10),F(k,10)
        x,y = 1-gap*p,1-gap*q
        assert gap*(p+q) <= 2*(1-x*y)
        losses += 1
    return differences,losses


def mulpoly(f, g):
    p = [F(0)] * (len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            p[i+j] += x*y
    return p


def long_projection():
    count = 0
    for r, delta, N, h in product(range(1,7), (1000, 10**9), (12, 30, 70), (0, 1)):
        nodes = [1+F(i,delta) for i in range(r)]
        co = [F(0)]*r
        for x in nodes:
            term = [x**(h-N)]
            for y in nodes:
                if y != x:
                    term = mulpoly(term, [-y/(x-y),1/(x-y)])
            co = [t+z for t,z in zip(co,term)]
        # Newton bound for t^(h-N), t>=1, all nodes below 2.
        upper = sum(math.comb(N-h+j-1,j)*3**j for j in range(r))
        assert sum(map(abs,co)) <= upper
        for x in nodes:
            assert sum(z*x**(N+j) for j,z in enumerate(co)) == x**h
        for low in (F(1,2), F(2,3), F(3,4)):
            assert abs(sum(z*low**(N+j) for j,z in enumerate(co))) <= upper*low**N
        count += 1
    # A tracked branch crosses another one twice, always with the same projector formula.
    crossings = switches = 0
    for i in range(-120,121):
        t = F(i,100)
        if abs(i) == 50:
            continue
        x, y = F(1), 1 + (t*t-F(1,4))/5
        P = [[1/(1+t*t),t/(1+t*t)], [t/(1+t*t),t*t/(1+t*t)]]
        for a, b in product(range(2), repeat=2):
            X = y*int(a==b)+(x-y)*P[a][b]
            assert (X-y*int(a==b))/(x-y) == P[a][b]
        switches += int(y>x)
        crossings += 1
    assert 0 < switches < crossings
    return count, crossings, switches



def shifts(rng):
    shifts = recurrences = tails = 0
    for m, d in product(range(2,14), (3,4,5,6)):
        freq = rng.integers(0, m, size=d)
        p = (freq[:,None]-freq[None,:]+m//2) % m - m//2
        B = random_array(rng,(d,d))
        G = random_array(rng,(d,d))
        c = B.conj()*G
        for r in range(m//2+1):
            mask = abs(p)>=r
            assert np.sum(np.abs(c[mask]))**2 <= hs2(B)*hs2(G[mask]) + 1e-10
            tails += 1
        for z in range(m):
            U = np.diag(np.exp(2j*np.pi*z*freq/m))
            close(np.vdot(B,U@G@adj(U)), np.sum(c*np.exp(2j*np.pi*z*p/m)))
            shifts += 1
        # Polynomial recurrence including multiplicities and aliased steps.
        for step in (1,2,3):
            roots = np.exp(2j*np.pi*step*freq/m)
            poly = np.poly(roots)[::-1]
            vals = rng.standard_normal(d)
            for start in range(m):
                seq = [np.sum(vals*np.exp(2j*np.pi*(start+j*step)*freq/m))
                       for j in range(d+1)]
                close(np.dot(poly,seq),0,tol=2e-9)
                recurrences += 1
    return shifts, tails, recurrences


def two_orders(rng):
    count = zero = 0
    for d, r in product((1,2,3,5), range(2,8)):
        n = r+3
        L, b = 4*d+12, 2*d+6
        mu = rng.uniform(.92,1.08,r)
        # The omitted spectrum includes an eigenvalue above every tracked branch.
        weights = np.r_[mu,.55,.91,1.12]
        change = np.linalg.qr(random_array(rng,(n,n)))[0]

        def conj(A):
            return change @ A @ adj(change)

        def X(t):
            assert t > 0
            return conj(np.diag(weights**t))

        Q = conj(np.diag(np.r_[np.ones(r),np.zeros(3)]))
        E = []
        for i in range(r):
            block = np.zeros((n,n),complex)
            block[i,i] = 1
            block[r:,r:] = directions(rng,3,1)
            E.append(conj(block))
        V = random_array(rng,(n,n)) / (2*n)
        W = conj(V)
        for i,j in product(range(r),repeat=2):
            if i == j:
                continue
            for z in (-d-1.8, -d-.5, .4, 1.6):
                assert -d-2 < z < 2
                if z < -d:
                    K = X(b+z) @ W @ X(-z-d) @ E[i] @ X(L-b)
                    target = 0
                    zero += 1
                else:
                    K = X(b) @ E[i] @ X(z) @ W @ X(L-b-z-d)
                    target = (mu[i]*mu[j])**(L-d)*abs(V[i,j])**2
                H = X(1) @ E[j] @ X(b+z-1) @ adj(W) @ X(L-b-z-d)
                close(np.trace(K@Q@H@Q),target)
                count += 1
    assert count == 2*zero
    A = np.diag([1,0])
    B = np.eye(2)-A
    W = np.fliplr(np.eye(2))
    assert np.trace(A@B@W@adj(W)) == 0
    assert np.trace(A@W@B@adj(W)) == 1
    return count, zero


def gap_examples():
    distributions = signals = atom_count = 0
    for m, n in product(range(2,7),range(2,6)):
        chars = np.exp(2j*np.pi*np.outer(np.arange(m),np.arange(m))/m) / np.sqrt(m)
        U = chars.copy()
        records = np.array(list(product(range(m), repeat=n)))
        label = records.sum(axis=1) % m
        for omitted in range(n):
            key = np.delete(records,omitted,axis=1) @ (m**np.arange(n-1))
            table = np.zeros((m,m**(n-1)),dtype=int)
            np.add.at(table,(label,key),1)
            assert np.all(table == 1)
            distributions += len(records)
        # Closing the last gap reveals a label with TV one.
        ordered = np.argsort(label)
        full = np.eye(m)[label[ordered]].T
        assert np.linalg.norm(full[0]-full[1], ord=1) == 2*m**(n-1)
        signals += 1
        for j in range(m):
            vec = chars[:,j]
            P = np.outer(vec,vec.conj())
            X = U[np.subtract.outer(np.arange(m),np.arange(m))%m,j] / np.sqrt(m)
            close(P,X)
            close(P@X@P,X)
            close(adj(U)@U,np.eye(m))
            atom_count += 1
    return distributions,signals,atom_count


def rewards():
    tested = 0
    for i,j,k in product(range(21),repeat=3):
        x,y,h = F(i,20),F(j,20),F(k,20)
        v = (h*(2*x-1)+h*(2*y-1))/2
        assert v == h*(x+y-1)
        assert max(F(0), v)**2 <= x*y
        tested += 1
    return tested


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    rng = np.random.default_rng(2571207)
    print("LFD6-9 folds, records, failures without conjugation", mixed_fold(rng))
    print("LFD10,16 polynomials, regular points, reordered roots", long_projection())
    print("LFD11-13 cross costs and leakage", near_budget(rng))
    print("LFD19 blocks and interior terms", crossing_wall(rng))
    print("LFD14,20-22 shifts, tail bounds, recurrences", shifts(rng))
    print("LFD23-24 traces and vanishing orders", two_orders(rng))
    print("LFD25 gap records, closed labels, atoms", gap_examples())
    print("LFD26 paired rewards", rewards())
    print("LFD15a-g projections, dualities, vanishing pairs, short steps", short_tests(rng))
    print("LFD15h-i selected roots, hidden, equalities, polar pairs", individual_branches(rng))
    print("LFD15j-k centered differences, losses", selected_loss())
    if "--lean" in sys.argv:
        lean()
