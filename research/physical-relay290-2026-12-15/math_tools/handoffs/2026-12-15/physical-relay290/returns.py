"""Finite algebra tests for CT.  Run with OPENBLAS_NUM_THREADS=1 python3 -IB."""
from collections import defaultdict
from itertools import product
from math import prod
import numpy as np

rng = np.random.default_rng(290)
largest = 0.0

def check(left, right):
    global largest
    err = float(np.max(np.abs(np.asarray(left) - np.asarray(right))))
    largest = max(largest, err)
    assert err < 1.0e-9, (left, right, err)

def below(left, right):
    assert left <= right + 1e-10 * max(1.0, abs(right)), (left, right)

def power(matrix, n):
    return np.linalg.matrix_power(matrix, n)

def runs(word, width):
    n = len(word)
    starts = [word[j] for j in range(n) if word[j-1] != word[j]
              and all(word[(j+k) % n] == word[j] for k in range(1, width))]
    return len(set(starts)) < len(starts)

def doubles(segment):
    return [x for x, y in zip(segment, segment[1:]) if x == y]

def orders(segment):
    seq = doubles(segment)
    return {(i, j) for k, i in enumerate(seq) for j in seq[k+1:] if i != j}

def exact_paths():
    # Integer strict diagonally dominant symmetric matrix.  Closed loop sums are exact.
    W = np.array([[8, 2, 1], [2, 7, 1], [1, 1, 6]], dtype=object)
    n, l, k = 10, 3, len(W)
    colours = np.array([[0, 1, 2], [1, 1, 2], [2, 2, 2]])
    Q = [W * (colours == i) for i in range(k)]
    assert min(np.linalg.eigvalsh(np.array(Q[1], float))) < 0
    all_paths = bad = isolated = witness = forced_fail = same_order = 0
    totals = defaultdict(int)
    post = defaultdict(lambda: [0, 0])
    partial = defaultdict(lambda: [0, 0])
    for p in product(range(k), repeat=n):
        edges = list(zip(p, p[1:] + p[:1]))
        mass = prod(W[x, y] for x, y in edges)
        seq = tuple(int(colours[x, y]) for x, y in edges)
        all_paths += mass
        hit = runs(seq, 2)
        bad += hit * mass
        isolated += runs(seq, 1) * mass
        if seq[0] == seq[1]:
            i = seq[0]
            for r in range(1, n-4):
                j = 2+r
                if seq[j] == seq[j+1] == i and any(t != i for t in seq[2:j]) and any(
                        t != i for t in seq[j+2:]):
                    assert hit
                    totals[i, r] += mass
        outside = seq[l:]
        active = outside[0] == outside[1] == outside[-2] == outside[-1] and len(set(outside)) > 1
        i = outside[0]
        good = all(x == i for x in seq[:l])
        assert (active and good) == (len(set(seq)) > 1 and
                                     all(x == i for x in seq[-2:] + seq[:l+2]))
        if active:
            witness += mass
            forced_fail += mass * (not good)
            assert good or hit
            # Exterior endpoints are p[l], p[0], including both boundary slices.
            ext = p[l:] + p[:1]
            for record, bucket in ((ext, post), (ext + (p[1],), partial)):
                bucket[record][0] += mass
                bucket[record][1] += mass * good
        if orders(seq[:5]) & orders(seq[5:]):
            same_order += mass
            assert hit
    assert all_paths == np.trace(power(W, n))
    assert 0 < forced_fail <= bad < isolated < all_paths
    assert 0 < same_order <= bad
    assert 0 < witness < all_paths
    for i, M in enumerate(Q):
        for r in range(1, n-4):
            v = n-4-r
            D, E = power(W, r)-power(M, r), power(W, v)-power(M, v)
            assert totals[i, r] == np.trace(M @ M @ D @ M @ M @ E)
    for table, extra in ((post, False), (partial, True)):
        assert sum(x-y for x,y in table.values()) == forced_fail
        for ext, (den, num) in table.items():
            x, y = ext[-1-extra], ext[0]
            colour = int(colours[ext[0], ext[1]])
            M = Q[colour]
            def weight(H):
                if extra:
                    return H[x, ext[-1]] * power(H, l-1)[ext[-1], y]
                return power(H, l)[x, y]
            assert num * weight(W) == den * weight(M)
    print("paths", k**n, "two-gap traces", k*(n-5), "bridge posteriors", len(post),
          "extra slice", len(partial), "bad mass", round(bad/all_paths, 8))

def heat_estimates():
    blocks = triples = 0
    for n in (8, 14, 23):
        for k in (4, 7, 11):
            for scale in (0.012, 0.15):
                R = rng.uniform(.2, 1, size=(k, k))
                W = R @ R.T
                W = np.eye(k) + W * (scale/np.linalg.norm(W, 2))
                z = float(np.linalg.norm(W, 2))
                labels = np.triu(rng.integers(0, k, size=(k, k)), 1)
                labels += labels.T
                np.fill_diagonal(labels, np.arange(k))
                powers = [power(W,j) for j in range(n+1)]
                pure, mixed, deficit = 0.0, 0.0, 0.0
                for i in range(k):
                    Q = W * (labels == i)
                    eig, vectors = np.linalg.eigh(Q)
                    rho, g = eig[-1], np.abs(vectors[:, -1])
                    G = np.outer(g, g)
                    check(Q @ g, rho*g)
                    Z = Q-rho*G
                    d = np.linalg.norm(Q-G)
                    alpha = d + np.linalg.norm((W-Q) @ g)
                    b = g @ (W-Q) @ g
                    B = Q*(Q>2*G)
                    H = Q-B
                    below(g @ B @ g, 8*d*d)
                    below(np.linalg.norm(B), 4*d)
                    check(Q@Q, rho**2 * G + Z@Z)
                    pure += np.trace(Q@Q@Q)
                    mixed += np.trace((W-Q) @ Q @ Q)
                    deficit += rho**2*b - z*np.linalg.norm(Z)**2
                    blocks += 1
                    for r in range(1,n-4):
                        v = n-4-r
                        D = powers[r]-power(Q,r)
                        E = powers[v]-power(Q,v)
                        Dh = powers[r]-power(H,r)
                        Eh = powers[v]-power(H,v)
                        below(np.linalg.norm(D@g), r*z**(r-1)*alpha)
                        below(g@D@g, r*rho**(r-1)*b + r*(r-1)/2*z**(r-2)*alpha**2)
                        below(g@(Dh-D)@g, r*rho**(r-1)*(g@B@g))
                        below(np.trace(H @ Dh @ H @ Eh), 4*(g@Dh@g)*(g@Eh@g))
                        check(np.trace(Q @ Q @ D @ Q @ Q @ E),
                              rho**4*(g@D@g)*(g@E@g)+
                              2*rho**2*(g@D@Z@Z@E@g)+np.trace(Z@Z@D@Z@Z@E))
                        below(abs(np.trace(Z@Z@D@Z@Z@E)), d**4*z**(r+v))
                        triples += 1
                below(deficit, mixed)
                below(pure+mixed, np.trace(powers[3]))
    print("label kernels", blocks, "power and cutoff tests", triples)

def center():
    tests = 0
    for m in (2, 4, 8):
        k = 3*m
        maps = [np.arange(k) ^ j for j in range(m)]
        for _ in range(4):
            H = rng.lognormal(0, 1.4, size=(k,k))
            H = H @ H.T
            D = sum(H[np.ix_(ind,ind)] for ind in maps)
            W = np.eye(k) + .6*D/np.linalg.norm(D, 2)
            for t, T in ((1, 6), (2, 9), (4, 15)):
                A, B = power(W,t), power(W,T-t)
                FT = np.trace(power(W,T))
                p, q = A*B/FT, A*A/np.trace(A@A)
                pp = sum(p[:,ind] for ind in maps)/m
                qq = sum(q[:,ind] for ind in maps)/m
                C = np.log(p/q)-np.log(pp/qq)
                check((p*np.exp(-C)).sum(), 1)
                below((p*np.maximum(C,0)).sum(), 2*np.log(m))
                below((p*np.maximum(-C,0)).sum(), 1)
                for ind in maps:
                    check((p*A[:,ind]/A).sum(), np.trace(power(W,T)[:,ind])/FT)
                    below((p*A[:,ind]/A).sum(), 1)
                    tests += 1
    # An arbitrary single hidden bit has no such upper bound.
    assert .5*np.log(.5/np.exp(-60)) > 2*np.log(8)
    print("center trace and quotient tests", tests)

def channel(k, m, noisy):
    if noisy:
        M = rng.lognormal(0, 1.5, size=(k,m))
    else:
        M = np.eye(m)[rng.permutation(np.arange(k)%m)]
    return M/M.sum(axis=1, keepdims=True)

def projected():
    tests = 0
    for k in (3, 5, 10, 16):
        for _ in range(4):
            H = rng.lognormal(0, 2.1, size=(k,k))
            H = H @ H.T
            W = np.eye(k) + .8*H/np.linalg.norm(H, 2)
            for t,T in ((1, 5), (2, 9), (3, 20)):
                A,B = power(W,t), power(W,T-t)
                FT,F2 = np.trace(power(W,T)), np.trace(A@A)
                p,q = A*B/FT,A*A/F2
                for nx,ny in ((1,1), (k,k), (2,k-1)):
                    for a,b in product((False,True),repeat=2):
                        X,Y = channel(k,nx,a),channel(k,ny,b)
                        P,Q = X.T @ p @ Y,X.T @ q @ Y
                        below(np.linalg.norm(np.sqrt(Q),2)**-2,
                              F2/np.linalg.norm(A,2)**2)
                        check(((X.T@q@Y)*(P/Q)).sum(),1)
                        mi = np.sqrt(Q/np.outer(Q.sum(axis=1),Q.sum(axis=0)))
                        check(np.linalg.norm(mi*np.sqrt(Q),2),1)
                        for weight in (np.ones_like(P),mi,rng.uniform(.1,4,P.shape)):
                            E = ((X.T@(p*np.sqrt(p/q))@Y)*weight*np.sqrt(Q/P)).sum()
                            rhs = np.trace(B)/FT*np.sqrt(F2)*np.linalg.norm(weight*np.sqrt(Q),2)
                            below(E,rhs)
                            tests += 1
    print("projected kernel tests", tests)

def singletons(seq):
    single = [x for j,x in enumerate(seq) if x!=seq[j-1] and x!=seq[(j+1)%len(seq)]]
    return len(single)!=len(set(single))

def raw_example():
    N,n = 3,8
    # W=4N*U and off-diagonal readout min+1.  Use unnormalized integer weights.
    W = 3*N*np.eye(N,dtype=object)+np.ones((N,N),dtype=object)
    a,b,c,d = 0,0,0,0
    for states in product(range(N),repeat=n):
        pairs = list(zip(states,states[1:]+states[:1]))
        seq = tuple(x if x==y else min(x,y)+1 for x,y in pairs)
        mass = prod(W[x,y] for x,y in pairs)
        a += mass
        b += mass*singletons(seq)
    for mask in product((0,1),repeat=n):
        k = sum(mask)
        if k == 0:
            c += N*(3*N)**n
            continue
        for fresh in product(range(N),repeat=k):
            state = fresh[-1]
            it = iter(fresh)
            seq = []
            for refresh in mask:
                nxt = next(it) if refresh else state
                seq.append(state if nxt==state else min(state,nxt)+1)
                state = nxt
            mass = (3*N)**(n-k)
            c += mass
            d += mass*singletons(seq)
    assert a == c == (N-1)*(3*N)**n+(4*N)**n
    assert b == d and b>0
    print("refresh decompositions", (N+1)**n+N-1, "singleton mass", round(b/a, 8))

def two_box_checks():
    tests = 0
    def info(P):
        return np.log(P/np.outer(P.sum(axis=1), P.sum(axis=0)))
    def mi(P):
        return (P*info(P)).sum()
    for count in (4, 9, 22, 48):
        for _ in range(40):
            b = rng.lognormal(0, 2, count)
            b /= b.sum()
            m = np.minimum(b, 1/count)
            omega = m.sum()
            x = channel(count, 6, True)
            y = channel(count, 7, True)
            pi = (x.T*m)@y /omega
            q = x.T @ y/count
            assert np.all(pi*omega <= q+1e-14)
            below(omega * mi(pi), omega*mi((x.T*m).T/omega))
            below(omega*mi((x.T*m).T/omega), mi((x.T*b).T))
            L = np.log(count)
            rank = np.linalg.norm(np.sqrt(q),2)**-2
            score = np.maximum(min(L,np.log(rank)), np.clip(info(q),0,L))
            c = np.log(pi/q)
            weight = np.exp(score/2)*np.sqrt(q)
            lhs = (pi*np.exp((score-info(pi)-c)/2)).sum()
            check(lhs, np.sqrt(pi.sum(axis=1))@weight@np.sqrt(pi.sum(axis=0)))
            below(lhs,np.linalg.norm(weight,2))
            below(np.linalg.norm(weight,2),2)
            check(info(q)-info(pi),-c+np.log(pi.sum(axis=1)/q.sum(axis=1))[:,None]
                  +np.log(pi.sum(axis=0)/q.sum(axis=0))[None,:])
            tests += 1
    paths = 0
    for k in (2, 3, 4):
        for r in (2,3,4):
            H = rng.uniform(.2,.8,(k,k))
            W = np.eye(k)+H@H.T/k
            for n in (2*r+1, 2*r+5):
                R, S = power(W,r), power(W,n-r)
                F, G = np.trace(R@R), np.trace(R@S)
                lhs = 0.
                for p in product(range(k),repeat=r+1):
                    w = prod(W[x,y] for x,y in zip(p,p[1:]))
                    lhs += w*abs(R[p[-1],p[0]]/F-S[p[-1],p[0]]/G)
                    paths += 1
                check(lhs,np.abs(R*R/F-R*S/G).sum())
                below(lhs,np.linalg.norm(R)*np.linalg.norm(R-S)/F+abs(G/F-1))
    print("two-box and common parts", tests, "same arc paths", paths)

if __name__=="__main__":
    exact_paths()
    heat_estimates()
    center()
    projected()
    raw_example()
    two_box_checks()
    print("OK, maximum absolute floating equality error", format(largest,".3g"))
