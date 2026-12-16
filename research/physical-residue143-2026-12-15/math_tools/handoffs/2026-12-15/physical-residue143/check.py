"""Finite checks for RS1–17. No fields are sampled from the four-dimensional limit."""
from fractions import Fraction as F
from itertools import product
from math import exp, fsum, log
from random import Random

import numpy as np

rng = Random(143031)
gen = np.random.default_rng(77143)


def norm(a, axis=None):
    return a / a.sum(axis=axis, keepdims=True)


def take(t, axes):
    f = tuple(i for i in range(t.ndim) if i not in set(axes))
    return t.sum(axis=f, keepdims=True)


def tiny(a, tol=2e-11):
    assert np.max(np.abs(a)) < tol, a


def ll(p, a, b, c):
    return np.log(take(p, a+b+c)) + np.log(take(p, c)) - np.log(take(p, a+c)) - np.log(take(p, b+c))


def rs3():
    count = 0
    for m, nc in product(range(1, 6), range(1, 5)):
        for _ in range(40):
            w = norm(gen.random((m, nc))**3)
            ra = norm(gen.random((m, nc, 5))**6, 2)
            rb = norm(gen.random((m, nc, 7))**7, 2)
            q = np.einsum("uc,uca,ucb->abc", w, ra, rb)
            t = 10**gen.uniform(-7, -.5)
            p = (1-t)*q + t*norm(gen.random(q.shape)**27)
            eps = .5*np.sum(np.abs(p-q))
            lp = ll(p, [0], [1], [2])
            lq = ll(q, [0], [1], [2])
            assert np.max(take(q*np.exp(lq), [2])/take(q, [2])) <= m+1e-10
            tiny(np.sum(p*np.exp(-lp))-1)
            for a in (1., 5., 12., 21.):
                assert np.sum(p*np.minimum(a, lp)) <= np.sum(q*lq)+64*a*eps+exp(-a)+1e-12
                assert p[lp > a].sum() <= 64*(eps+m*exp(-a))+1e-13
                count += 1
    return count


def paths():
    count = 0
    # The deterministic truncated increment inequality before integration in RS5.
    for steps in product((-6, -1, 0, 1, 3, 6), repeat=6):
        a = 2
        s = min(a, sum(steps)) - sum(min(a, x) for x in steps)
        d = sum(x>a for x in steps)
        tails = sum(max(0, -a-sum(steps[i:j+1])) for i in range(6) for j in range(i, 6))
        assert s <= 2*a*d + tails
        count += 1
    # Complete conditional paths, including reverse likelihoods.
    for j in range(1, 8):
        for _ in range(12):
            p = norm(gen.random((2,)*(j+3))**7)
            # Coordinates 0=A,1=E,2=W. Integrate to the conditional independence model.
            p = take(p, [0,1,2]) * norm(take(p, list(range(1, j+3))), tuple(range(3, j+3)))
            tiny(np.sum(p)-1)
            z = [2]
            d0 = ll(p, [0], [1], z)
            increments = []
            for t in range(3,j+3):
                increments.append(ll(p, [0], [t], z))
                z.append(t)
                for k in range(len(increments)):
                    r = sum(increments[k:])
                    tiny(np.sum(p*np.exp(-r))-1)
            end = ll(p, [0], [1], z)
            tiny(d0 - sum(increments) - end)
            assert np.sum(p*end) + 2 + np.sum(p*sum(increments)) >= np.sum(p*np.clip(d0,0,3))
            count += 1
    return count


def fork():
    total = 0
    for b in range(2, 6):
        # Joint law U, A_1,...,A_b, W_1,...,W_b. Independent given U.
        for _ in range(24):
            prior = norm(gen.random(3)**2)
            row = norm(gen.random((3,2,2))**4, (1,2))
            a = list(range(1,b+1))
            w = list(range(b+1,2*b+1))
            q = prior.reshape([-1]+[1]*(2*b))
            for i in range(b):
                shape = [3]+[1]*(2*b)
                shape[a[i]] = shape[w[i]] = 2
                q = q*row.reshape(shape)
            for walls in (False, True):
                c = w if walls else []
                den = take(q,a+c)/take(q,c)
                for j in range(b):
                    cj = c[j:j+1]
                    den *= take(q,cj)/take(q,[a[j]]+cj)
                ic = np.sum(q*ll(q,[0],[1],c[:1]))
                ia = np.sum(q*ll(q,[0],a,c))
                score = np.log(den)
                val = np.sum(q*score)
                tiny(val - b*ic + ia)
                assert val <= (b-int(not walls))*ic+1e-11
                for l in (.1, 1., 5.):
                    sub = [ll(q,[a[j]],[0],c[j:j+1]) for j in range(b)]
                    d = sum(sub)-score
                    cut = sum(np.clip(x,0,l) for x in sub) - sum(np.maximum(-x,0) for x in sub)
                    assert np.all(np.clip(d,0,b*l)+1e-11 >= cut - np.clip(score,0,b*l))
                total += 1
    # C_i alone can reveal the other child's hidden bit, leaving no B-1 gain.
    # U=(u,v), A1=u, A2=v, C1=v, C2=u. Exact conditional product.
    sparse = [(u,v,v,u) for u,v in product(range(2),repeat=2)]
    assert len(set(s[2:] for s in sparse)) == 4
    assert all(len(set(s[i] for s in sparse if s[i+2]==w)) == 2
               for i,w in product(range(2),repeat=2))
    return total


def wilson():
    # 2 x 4 periodic Z2. Horizontal h_tx and vertical v_tx, time-major.
    # Interior horizontal edges at (0,0),(2,0) have no common plaquette.
    states = np.arange(1 << 16, dtype=np.int64)
    g = 1-2*((states[:,None] >> np.arange(16))&1)
    h, v = [a.reshape((-1,4,2)) for a in np.hsplit(g, 2)]
    faces = h*np.roll(h,-1,1)*v*np.roll(v,-1,2)
    power = (faces>0).sum((1,2))
    order = [0,4,1,5,2,3,6,7]+list(range(8,16))
    index = ((g[:,order]<0) @ (1<<np.arange(15,-1,-1)))
    obs = []
    for z in range(2, 7):
        t = np.zeros(1<<16, dtype=np.int64)
        t[index] = z**power
        t = t.reshape(2,2,2,2,-1)
        assert np.array_equal(t[0,0]*t[1,1],t[1,0]*t[0,1])
        p = norm(t.astype(float))
        m,w,e = [0,1],[2,3],[4]
        score = ll(p,m,e,w)
        d1 = ll(p,[0],e+[3],[2])
        d2 = ll(p,[1],e+[2],[3])
        penalty = (np.log(take(p,m+w)/take(p,w))
                   - np.log(take(p,[0,2])/take(p,[2]))
                   - np.log(take(p,[1,3])/take(p,[3])))
        tiny(d1+d2-penalty-score)
        assert np.sum(p*penalty)>1e-6
        g1 = ll(p,[0],e,[1]+w)
        assert np.sum(p*g1)<np.sum(p*d1)
        obs.append([z,float(np.sum(p*score)),float(np.sum(p*penalty))])
    return obs

def widths():
    counts = 0
    for p in range(2, 9):
        b = 1<<(p-1)
        B = b**4
        for J in range(1, 9):
            assert sum(F(B-1,B**j) for j in range(1,J+1)) == 1-F(1,B**J)
            assert sum(B**(J-j)*B**j for j in range(1,J+1)) == J*B**J
            counts += 1
        k0 = 128
        f = [rng.randrange(11) for _ in range(2*k0+12)]
        for i in range(len(f)-2,-1,-1):
            f[i] += f[i+1]
        for j in range(1, 2*k0//p):
            total = sum(f[k-(j-1)*p]-f[k+10] for k in range(k0,2*k0) if j*p<=k)
            assert total <= ((j-1)*p+10)*f[0]
            counts += 1
        for k in range(80,260):
            d = k//4 - (k//4-k)%p
            steps = list(range(k,d,-p))
            assert d>0 and steps[-1] == d+p
            assert sum(f[x]-f[x+p] for x in steps[1:]) == f[d+p]-f[k]
            assert F(4*(p-1)*(k-d),p) >= F(3*(p-1)*k,p)
            counts += 1
    # G39 wall multiplicities. No choice of a continuous shift is assumed.
    for k in (101, 252, 576, 810, 1111):
        for m in range(3,20):
            points = [(j*k)//m for j in range(m+1)]
            for h in range(2,k//4,7):
                for j in range(m):
                    touched = sum(int((points[j]-q)%k<h or points[j]<=q<points[j+1])
                                  for q in points[:-1])
                    assert touched <= F(m*h,k)+3
                    counts += 1
    return counts


if __name__ == "__main__":
    print("RS3",rs3(),"RS4–6",paths(),"RS12–14",fork())
    print("RS9,11,15 G39",widths())
    for item in wilson():
        print("Z2 z, I, penalty",*item)
    print("RS passed")
