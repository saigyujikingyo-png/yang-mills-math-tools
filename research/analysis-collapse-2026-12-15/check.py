"""Deterministic checks for the finite-table supplement. No network, no output files."""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as Q
import math
import numpy as np

rng = np.random.default_rng(117_118_2026)
count = Counter()


def require(value, label):
    if not value:
        raise AssertionError(label)


def le(u, v, name, tol=2e-10):
    require(u <= v + tol * (1 + abs(u) + abs(v)), (name, u, v))


def close(u, v, name):
    le(u, v, name)
    le(v, u, name)


def decode(P, mu, a, L, X, r, g, delta):
    good = (r >= 0.75) & (g <= 1/96)
    agree = L >= 0.5
    unseen = good.copy()
    sets = []
    while unseen.any():
        i = int(np.argmax(unseen))
        group = good & agree[i]
        require(np.all(unseen[group]), "transitivity")
        require(L[np.ix_(group, group)].min() >= 7/8 - 2e-12, "in-group overlap")
        require(np.array_equal(agree[group] & good, np.broadcast_to(group, agree[group].shape)),
                "inconsistent row classes")
        unseen[group] = False
        sets.append(group)
    q = np.array([mu[h].sum() for h in sets])
    le(mu[~good].sum(), 100*delta, "discarded rows")
    le(q @ np.abs(X*q-1), 107*delta, "mass deviation")
    kept = [h for h, w in zip(sets, q) if X*w >= 0.5]
    m = len(kept)
    require(m > 0, "no class")
    le(abs(m/X-1), 528*delta, "class count")
    left = np.full(len(mu), -1, dtype=int)
    score = []
    for i, h in enumerate(kept):
        left[h] = i
        score.append((mu[h] @ a[h]) / math.sqrt(mu[h].sum()))
    right = np.argmax(np.array(score), axis=0)
    for j in np.flatnonzero(left < 0):
        left[j] = np.argmin(np.bincount(left[left >= 0], weights=mu[left >= 0], minlength=m))
    mismatch = P[left[:, None] != right[None, :]].sum()
    left_tv = abs(np.bincount(left, weights=mu, minlength=m)-1/m).sum()/2
    right_tv = abs(np.bincount(right, weights=P.sum(axis=0), minlength=m)-1/m).sum()/2
    le(mismatch, 319*delta, "decoding")
    le(left_tv, 528*delta, "left TV")
    le(right_tv, 847*delta, "right TV")
    count["decoded"] += 1
    count["nontrivial_discards"] += int((~good).any() or len(kept) != len(sets))
    return mismatch


def overlap(P, test=False):
    P = P[P.sum(axis=1)>0]
    mu = P.sum(axis=1)
    a = np.sqrt(P / mu[:, None])
    L = a @ a.T
    B = np.sqrt(P)
    p = np.linalg.svd(B, compute_uv=False)**2
    X = 1 / (p @ p)
    K = X*p[0]
    r = X*(L**2 @ mu)
    g = X*((L*(1-L)) @ mu)
    loss = X*(mu @ (L**2*(1-L)) @ mu)
    tau = mu @ g
    eta = mu @ np.maximum(1-r, 0)
    delta = max(eta, tau, 0.)
    close(mu @ r, 1, "normalization")
    close(K*K*(1-1/K-loss), K-X*(mu@L@mu)+X*(mu@(L*(K*L-1)**2)@mu), "remainder")
    le(r.max(), K, "row bound")
    le(loss, 1-1/K, "sharp overlap")
    le(delta, K-1, "one-sided diagnostic")
    le(loss, tau/(1+tau), "data-dependent overlap")
    count["overlaps"] += 1
    if test:
        require(delta <= 1/1024, ("not in small regime", delta))
    if delta <= 1/1024:
        decode(P, mu, a, L, X, r, g, delta)
    return X, K, loss


def tables():
    _, _, loss = overlap(np.array([[9/25, 16/25, 0], [81/625, 144/625, 16/25]])/2)
    close(loss, 9/85, "2 by 3 exact witness")
    for m in range(2, 26):
        t = 1/(m+1)
        P = np.zeros((2*m, 3*m))
        for i in range(m):
            P[2*i:2*i+2, 3*i] = (1-t)/(2*m)
            P[2*i, 3*i+1] = P[2*i+1, 3*i+2] = t/(2*m)
        X, K, loss = overlap(P)
        ell = 1-t
        close(X, 2*m/(1+ell*ell), "sharp X")
        close(K, (1+ell)/(1+ell*ell), "sharp cap")
        close(loss/(1-1/K), K*ell, "sharp ratio")
        P = np.zeros((m, m+m*(m-1)//2))
        P[np.arange(m), np.arange(m)] = (1-t)/m
        i, j = np.triu_indices(m, k=1)
        cols = np.arange(m, P.shape[1])
        P[i, cols] = P[j, cols] = t/(m*(m-1))
        _, K, _ = overlap(P)
        close(K, (1+t)/(1+t*t/(m-1)), "incidence cap")
        close(1-P.max(axis=0).sum(), t/2, "ambiguous columns")
        count["sharp_families"] += 2
    for j in range(160):
        m = 2+j%15
        H = np.zeros((2*m+2, 3*m+1))
        w = 1 + rng.uniform(-0.00002, 0.00002, m)
        for i in range(m):
            l, r = rng.dirichlet(np.ones(2)), rng.dirichlet(np.ones(3))
            H[2*i:2*i+2, 3*i:3*i+3] = np.outer(l, r) * w[i]/w.sum()
        if j%2:
            H[-2] = 0.00001 * H.sum(axis=0)
        if j%3:
            H[-1,-1] = 0.00001
        if j%4:
            H += 1e-12 * rng.random(H.shape)/H.size
        H /= H.sum()
        overlap(H, True)
        overlap(H.T, True)


def exact_checks():
    for m in range(2, 24):
        for shift in range(3):
            weights = [Q(1+(j*j+shift)%9) for j in range(m)]
            p = [w/sum(weights) for w in weights]
            X = 1/sum(w*w for w in p)
            u = [X*v for v in p]
            V = sum(r*(r-1)**2 for r in u)
            for q in [3,4,5,7,9,16,33]:
                diff = sum(r**q for r in u)-X
                require(0 <= diff <= Q((q-2)*(q-1),2)*max(u)**(q-3)*V, "rational moment")
                count["rational_moments"] += 1
    for n in range(5, 33, 2):
        N = n*(n-1)//2
        diag, adj, dis = [(Q(x)+Q(1,N))**2 for x in (3,1,0)]
        row = diag+2*(n-2)*adj+(N-1-2*(n-2))*dis
        lam = (diag+(n-4)*adj-(n-3)*dis)/row
        require(lam == (Q(n+5)+Q(2*n-2,N))/(2*n+5+Q(4*n-1,N)), "B- correction")
        require(lam != Q(n+5,2*n+5), "omitted projector not detected")
        count["johnson"] += 1


def power(B, q):
    C = B.copy()
    G = B @ B.T
    for _ in range((q-1)//2):
        C = G @ C
        C /= np.linalg.norm(C)
    return C


def top_trim(P, k):
    d = np.sort(np.diag(P))
    return d[:max(0, len(d)-k)].sum()


def powers():
    for j in range(180):
        m, n = rng.integers(2, 18, size=2)
        B = rng.random((m,n))**3
        if j%2:
            B *= rng.random(B.shape) < .38
        if j%3 == 0:
            B = np.eye(m,n) + 0.03*B
        if not B.any():
            B[0,0] = 1.
        B /= np.linalg.norm(B)
        C = B + 10**rng.uniform(-11,-3) * rng.random(B.shape)
        C /= np.linalg.norm(C)
        delta = np.linalg.norm(B-C)
        X, K, _ = overlap(B**2)
        if X <= 1 + 1e-10:
            continue
        l, s, r = np.linalg.svd(B, full_matrices=False)
        u = X*s**2
        V = u @ ((u-1)**2)
        p = np.linalg.svd(C, compute_uv=False)
        d = max(s[0], p[0])
        Y = 1/sum(p**4)
        for t in [2, 3, 5, 11, 33, 101]:
            w = (u/K)**(t/2)
            amp = (l*(w/np.linalg.norm(w))) @ r
            P = amp**2
            F = sum(u**t)
            alpha2 = X/F
            h = u > 1 + 1/t
            rank = int(h.sum())
            head = (l*(h*w/np.linalg.norm(w))) @ r
            eps = 2*t*math.sqrt(V/X)
            bound = 3*math.sqrt(K*rank/X) + 2*eps+eps**2
            le(np.linalg.norm(amp-head-math.sqrt(alpha2)*B), eps, "HS bound")
            le(abs(P-B**2).sum()/2, 1-alpha2+bound, "upper TV")
            le(1-alpha2, abs(P-B**2).sum()/2+bound, "lower TV")
            k = int(math.sqrt(X))
            le(abs(top_trim(P,k)-alpha2), 1-top_trim(B**2,k)+bound+rank/(k+1), "trim")
            count["finite_times"] += 1
            if t%2:
                U, W = power(B,t), power(C,t)
                le(np.linalg.norm(amp-U), 0, "positive integer power")
                le(np.linalg.norm(U-W), 2*t*delta/d, "A25 telescope")
                close((B*U).sum(), sum(u**((t+1)//2))/math.sqrt(X*F), "affinity")
                if math.sqrt(X)*delta < .5:
                    le(abs(math.log(F/X)-math.log(sum((Y*p**2)**t)/Y)),
                       12*t*math.sqrt(X)*delta, "log moments")
                count["power_transfer"] += 1


def logsum(values):
    m = max(values)
    return m+math.log(sum(math.exp(v-m) for v in values))



def common_head():
    # Work in the singular coordinates. The head must be independent of t.
    for i in range(240):
        n = int(rng.integers(3, 70))
        energies = rng.uniform(0, rng.choice([.001, .1, .7, 3.]), n)
        energies[0] = 0
        if i%4 == 0:
            energies[2:] = energies[1]
        p = np.exp(-energies)
        p /= p.sum()
        X = 1/(p@p)
        u = X*p
        c = math.log(u.max())
        V = u@((u-1)**2)
        logs = np.log(u)
        l, r = 2., math.log(2*X)/c
        for _ in range(70):
            t = (l+r)/2
            if logsum(t*logs) < math.log(2*X):
                l = t
            else:
                r = t
        T = (l+r)/2
        h = u > 1+1/(3*T)
        eps = 3*T*math.sqrt(V/X)
        le(int(h.sum()), 9*T*T*V, "common head rank")
        for t in [2., 2.5, T*.95+.1, T, T+1, 2*T, 5.4*T, 10*T, 1000*T]:
            z = np.exp(.5*(t*logs-logsum(t*logs)))
            alpha = math.exp((math.log(X)-logsum(t*logs))/2)
            le(np.linalg.norm(z*(~h)-alpha*np.sqrt(p)), eps, "uniform HS")
            count["common_head_times"] += 1


def panels():
    # For the geometric bound this makes the pressure inequality an equality.
    for k in range(10, 74):
        eps = 2.**(-k)
        r = k//8
        a = eps
        seq = []
        for _ in range(r+1):
            seq.append(a+eps)
            a *= 16
        le(sum(seq), (16**(r+1)-1)*eps/15+(r+1)*eps, "pressure sum", 1.e-18)
        le(sum(seq), 3*math.sqrt(eps), "forward panel", 1.e-18)
        count["pressure_sums"] += 1
    # A fixed coefficient can fail for a noncollapsing spectrum with smaller c.
    for k in range(18, 121):
        le(layer(4**k,1/32)[-1], 1e-5, "too short a probe")
        count["fixed_small_c"] += 1


def center(delta):
    # With N=2^8192 the -1 in log(N/2-1) is beneath double precision.
    L0, g = 8192*math.log(2), .25
    d = delta*g/L0
    levels, logs = (0, -g, -g-2*d), (0, L0-math.log(2), L0-math.log(2))

    def k(t):
        return logsum([a+t*b for a,b in zip(logs, levels)])

    L, c = 2*k(1)-k(2), k(1)-k(2)
    for balance in (True, False):
        l, r = 2., 2*L/g
        for _ in range(72):
            t = (l+r)/2
            below = k(t)>math.log(2) if balance else c*t+k(t)<L+math.log(2)
            if below:
                l = t
            else:
                r = t
        value = (1-math.exp(-k(t)))*(1+1/math.cosh(t*d))/2
        target = (1+1/math.cosh(delta))/4 if balance else (1+min(2,math.cosh(delta)))/4
        le(abs(value-target), 0.004, "two peak centers")
        count["pair_centers"] += 1


def layer(n, g):
    N = float(n)
    a, z = math.exp(g), math.exp(g-1)
    D = N-2+a*a+z*z
    missing = ((N-2)*((a-1)**2+(z-1)**2)+(a-z)**2)/D
    X = N-missing
    shift = math.log1p((a+z-a*a-z*z)/D)
    c = g+shift
    V = sum(m*math.exp(w)*math.expm1(w)**2 for m,w in
            [(1,c),(N-2,shift),(1,c-1)])
    cross = (N-2)*((a**16-a**.5)**2+(z**16-z**.5)**2)+(a**16*z**.5-z**16*a**.5)**2
    E = X/2*math.log1p(cross/(N-2+a**16.5+z**16.5)**2)
    q = 1+2*math.ceil(4*math.log(X))
    F = logsum([q*c, math.log(N-2)+q*shift, q*(c-1)])
    return missing, c, V, E, 1-math.exp(math.log(X)-F)


def counterexample():
    for n in (4,7,9,30,63):
        P = np.ones((n,n))/n
        v = np.eye(n)[0]-np.eye(n)[1]
        D = np.outer(v,v)/2
        for g in [1/100, 1/16, 1/4]:
            def Qmat(t):
                return P+math.exp(-g*t)*(np.eye(n)-P-D)+math.exp(-t)*D
            for t in [1/64,1/8,1,11,31]:
                C = Qmat(t)
                require(C.min()>0, "positive transfer")
                le(np.linalg.norm(C@Qmat(.5)-Qmat(t+.5)), 0., "semigroup")
                close(np.trace(C), 1+(n-2)*math.exp(-t*g)+math.exp(-t), "trace")
                count["semigroup_checks"] += 1
            B = Qmat(.5)/math.sqrt(np.trace(Qmat(1)))
            X, cap, _ = overlap(B**2)
            mis, c, V, E, _ = layer(n,g)
            close(X,n-mis,"toy X")
            close(math.log(cap),c,"toy c")
            close(X*(np.log(np.trace(Qmat(1))*np.trace(Qmat(32)))/2
                     -np.log(np.trace(Qmat(16.5)))),E,"toy E")
            le(1-np.trace(B**2), 3/n, "common labels")
    worst, prev = 0., None
    for n in range(4, 65537):
        k = (n.bit_length()-1)//2
        period = n == 4**k and k>=3
        g = 1/(4*k) if period else .25
        while True:
            missing,c,V,E,_ = layer(n,g)
            if prev:
                pn, pm, pg, pe = prev
                le(g,2*pg,"pressure ceiling")
                worst = max(worst,(abs(n-pn+pm-missing)+E)/pe)
            le(V, 1., "V bound")
            le(1/2000,E,"positive cost")
            prev = (n,missing,g,E)
            count["successive_layers"] += 1
            if g==.25:
                break
            g = min(.25,2*g)
    require(worst<20000, "increment check")
    for k in range(3,161):
        n = 4**k
        cold, warm = layer(n,1/(4*k)),layer(n,.25)
        if k>=12:
            le(cold[-1], 1e-4, "cold integer probe")
            le(1-1e-4, warm[-1], "warm integer probe")
        count["large_scales"] += 1
    print(f"sample max of (|delta X|+E')/E = {worst:.6g}")


if __name__ == "__main__":
    exact_checks()
    tables()
    powers()
    common_head()
    panels()
    for delta in [.05,.25,.5,1.,1.25,math.acosh(2),1.34,1.75,2.,3.]:
        center(delta)
    counterexample()
    require(count["nontrivial_discards"]>0, "no discarded rows tested")
    for key in sorted(count):
        print(f"{key} = {count[key]}")
