"""Check FI4–9 and FI11–12 in finite-dimensional orthogonal dilations.

No estimate on the actual Wilson conditional spectrum is asserted here.
"""
import numpy as np


def trial(rng, n, d):
    T, R, loss = [], [], []
    for _ in range(n):
        rot = np.linalg.qr(rng.normal(size=(d,d)))[0]
        other = np.linalg.qr(rng.normal(size=(d,d)))[0]
        q = rng.uniform(.37, .98, size=d)
        T.append((other * np.sqrt(q)) @ rot.T)
        R.append(T[-1].T @ T[-1])
        loss.append((rot * np.sqrt(1-q)) @ rot.T)
    # H_i embeds as a graph in the innovation blocks i,...,n-1 and final block n.
    size = (n+1)*d
    unit = np.eye(size).reshape(size,n+1,d)
    graph = [None]*n+[unit[:,n,:]]
    for j in reversed(range(n)):
        graph[j] = unit[:,j,:] @ loss[j] + graph[j+1] @ T[j]
    first = rng.normal(size=d)
    second = rng.normal(size=d)
    Y = np.stack([U @ (U.T @ graph[0] @ first) for U in graph])
    S = np.stack([U @ (U.T @ graph[0] @ second) for U in graph])
    A = np.sum(Y**2,axis=1)
    b = np.sum(Y*S,axis=1)
    d2 = np.sum(S**2,axis=1)
    L = 1/np.diff(1/A)
    # Determine W directly from the projection constraints, without spectral data.
    Z, g = [], []
    for j in range(n):
        U = unit[:,j,:]
        W = U @ np.linalg.solve(graph[j].T @ U, -graph[j].T @ Y[j+1])
        Z.append(Y[j+1]+W)
        g.append(W @ W)
    Z = np.stack(Z)
    g = np.array(g)
    exact = A[1:]+g
    err = np.max(np.abs(Z @ Z.T - np.diag(exact)))
    for i in range(n):
        for t in range(n+1):
            target = graph[t].T @ Y[t] if i < t else np.zeros(d)
            err = max(err, np.max(abs(graph[t].T @ Z[i]-target)))
        q, Q = np.linalg.eigh(R[i])
        mu = (Q.T @ (graph[i].T @ Y[i]))**2 / A[i]
        mean = mu @ q
        gap = A[i] * (mu @ ((q-mean)**2/(1-q)))/(1-mean)**2
        err = max(err, abs(g[i] - A[i]*(mu @ (q*q/(1-q)))),
                  abs(exact[i] - L[i] - gap))
        lhs = mu @ np.abs((1-q)/(1-mean)-1)
        assert lhs**2 <= mean*gap/L[i]+1.e-10
    da, db, dd = -np.diff(A), -np.diff(b), -np.diff(d2)
    gap = exact-L
    bound = (b[1:]-A[1:]*db/da)**2/(dd-db*db/da)
    assert np.all(gap>=bound-1.e-9)
    assert np.all(bound >= L*L*np.diff(b/A)**2/dd - 1.e-9)
    # Arbitrary nonnegative interval weights represent Hessian squares.
    intervals = np.tril(np.ones((n+1,n)),-1)
    hess = np.zeros((n,n))
    for i in range(n):
        for j in range(i+1,n+1):
            v = intervals[j] - intervals[i]
            hess += rng.uniform(0.,1.) * np.outer(v,v)
    r = np.sum(hess,axis=1)
    residual = np.diag(r)-hess
    assert np.linalg.eigvalsh(residual)[0]>=-1.e-10
    C = exact + r
    p = b/A
    for u in range(n):
        for v in range(u+1,n+1):
            w = np.zeros(n)
            w[u:v] = 1/L[u:v]
            lhs = (C-L) @ (w*w)
            rhs = (p[v]-p[u])**2/(d2[u]-d2[v]) + w @ hess @ w
            assert lhs >= rhs-1.e-8
    return err


if __name__ == "__main__":
    rng = np.random.default_rng(11105377)
    err = max(trial(rng, 1+i%8, 3+i%5) for i in range(256))
    print("FI: 256 finite orthogonal dilation tests, max absolute error",err)
    assert err < 1.e-9
