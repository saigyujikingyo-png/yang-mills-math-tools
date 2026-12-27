"""EXV 233, offline finite tests. No lattice samples or extra source files."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
import os
from pathlib import Path
import re
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(23320261227)
COUNTS = Counter()

def lean():
    stamp = "leanprover/lean4:v4.32.0"
    env = os.environ.copy()
    libraries = list(filter(None, env.get("LEAN_PATH", "").split(os.pathsep)))
    roots = [Path(env["VERIFIED_CORE"])] if env.get("VERIFIED_CORE") else []
    for base in (HERE, Path.cwd()):
        roots.extend(p / "VerifiedCore" for p in (base, *base.parents))
    for root in roots:
        toolchain = root / "lean-toolchain"
        if toolchain.is_file() and toolchain.read_text().strip() == stamp:
            dirs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p / "Mathlib").is_dir() for p in dirs):
                libraries = [str(p) for p in dirs] + libraries
                break
    if not any((Path(p) / "Mathlib").is_dir() for p in libraries):
        raise RuntimeError("Set VERIFIED_CORE to the project with Mathlib built for Lean 4.32.0, or set LEAN_PATH.")
    env["LEAN_PATH"] = os.pathsep.join(libraries)
    code = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(?:sorry|admit|axiom|unsafe|partial)\b", code)
    names = re.findall(r"^theorem (\w+)", code, re.M)
    assert len(names) == len(set(names)) > 0
    assert names == re.findall(r"^#print axioms Covers233\.(\w+)$", code, re.M)
    run = subprocess.run(["elan", "run", stamp, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
                         cwd=HERE, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(run.stdout, end="")
    run.check_returncode()
    used = re.findall(r"'Covers233\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    used += [(n, "") for n in re.findall(r"'Covers233\.(\w+)' does not depend on any axioms", run.stdout)]
    assert sorted(n for n, _ in used) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in used)
    print(stamp, "checked", len(names))


def geom(k,h,w):
    tlen=xlen=4*k
    R=3*k
    a=k//2
    XL=a-w
    XR=a+w
    assert 0<XL<XR<2*k
    @lru_cache(None)
    def name(t,x,d):
        t%=tlen; x%=xlen
        if d!=1 and x==R:return 'known'
        if x>=0 and x+(d==1)<=2*k and t in (0,2*k) and d!=0:return 'known'
        inside=XL<=x and x+(d==1)<=XR
        def side(x):
            return 'left' if x<a or x>=R else 'right'
        for row,sgn in ((0,1),(0,-1),(2*k,1),(2*k,-1)):
            q=(sgn*(t-row))%tlen
            if inside and ((d==0 and ((0<=q<h and sgn==1) or (1<=q<=h and sgn==-1))) or (d!=0 and q==h)):
                return 'known'
            if d!=0 and inside and 1<=q<h:
                return 'c'+str(row)+str(sgn)
        if x==a and d!=1:return 'known'
        return side(x)
    counts={}
    for x,t in product(range(xlen),range(tlen)):
        for i,j in combinations(range(4),2):
            es=[(t,x,i),(t+(i==0),x+(i==1),j),(t+(j==0),x+(j==1),i),(t,x,j)]
            types=set(name(*e) for e in es)-{'known'}
            assert not {'left','right'}.issubset(types),(k,h,w,t,x,i,j,types)
            corr=[s for s in types if s[0]=='c']
            assert len(corr)<=1
            if corr and 'left' in types: assert x in (XL-1,XL)
            if corr and 'right' in types: assert x in (XR-1,XR)
            idx=tuple(sorted(types))
            counts[idx]=counts.get(idx,0)+1
    name.cache_clear()
    return sum(counts.values())

def dual_test():
    rng=RNG
    n=0; minrat=10
    for h in (3,4,6,7,20,49):
        delta=.01*h**-2
        r=1e-3/h
        sigma=np.sqrt(h)*delta
        A=5
        d=h-1
        for amp in (0,.5,.9,1.5,2.5,10):
            for repeat in range(10):
                z=r*rng.uniform(-.9,.9,size=d)
                p0=rng.normal(size=d)*amp*delta
                # toy Hessian test (scalar column)
                def chi(u):
                    s=np.linalg.norm(u)/sigma
                    if s<=1:return 0,np.zeros_like(u)
                    if s>=2:return 1,np.zeros_like(u)
                    t=s-1
                    return t**3*(10-15*t+6*t*t),30*t*t*(1-t)**2*u/(sigma**2*s)
                def dual(z):
                    E=.25*z*z
                    P=p0+0.5*delta/r*z+E
                    u=P
                    for j in range(100):
                        c,dc=chi(u)
                        s=np.sqrt(delta**2+u*u)
                        B=np.sum(A*s*z*z-u*E)
                        nu=P+c*(A*(u/s)*z*z-E)+B*dc
                        if np.linalg.norm(nu-u)<1e-22:break
                        u=nu
                    c,dc=chi(u)
                    s=np.sqrt(delta**2+u*u)
                    B=np.sum(A*s*z*z-u*E)
                    grad=(.5*delta/r+.5*z)*u+c*(2*A*s*z-.5*u*z)
                    return np.sum(u*P-.5*u*u)+c*B,grad,P
                val,grad,P=dual(z)
                F=.5*np.dot(P,P)
                assert val>=F-1e-18
                if np.linalg.norm(P)<=sigma: assert abs(val-F)<1e-18
                v=rng.normal(size=d); v/=np.linalg.norm(v)
                e=r*1e-5
                cp,dp,_=dual(z+e*v)
                cm,dm,_=dual(z-e*v)
                assert abs((cp-cm)/(2*e)-grad.dot(v))<1e-9
                hd=v.dot(dp-dm)/(2*e)
                assert hd>=-h*delta*np.max(v*v)-1e-8
                minrat=min(minrat, hd+h*delta*np.max(v*v))
                n+=1
    return n,minrat

def chain_test():
    rng=RNG
    p=rng.uniform(.05,1.0,size=(2,3,2,3,2,2))
    p/=p.sum()
    def logp(*args):
        return np.log(p.sum(axis=tuple(j for j in range(6) if j not in args),keepdims=True))
    def I(xs,ys,C):
        return logp(*xs,*ys,*C)+logp(*C)-logp(*xs,*C)-logp(*ys,*C)
    B,X,P,Q,Y,R=[[j] for j in range(6)]
    J=I(X,Y,B)
    rhs=I(P,Q,B)-I(P,Y,B+X)-I(P,Q,B+Y)
    for M,G in [(X,P),(P,Q)]:
        rhs=rhs+I(M+B+G,R,[])-I(B+G,R,[])+I(M,Y,B+G+R)-I(M,R,B+G+Y)
    assert np.max(abs(rhs-J))<1e-12
    return np.max(abs(rhs-J))


def equal(x, y, tol=2e-10):
    np.testing.assert_allclose(*np.broadcast_arrays(x,y), rtol=tol, atol=tol)


def le(x, y, tol=3e-10):
    assert np.all(np.asarray(x) <= np.asarray(y) + tol*(1+np.abs(y)))


def transfer_test():
    # A true closed return, not an independently chosen endpoint weight.
    for n in (3, 5, 12, 17):
        for ell in (2, 4, 6, 12):
            S = RNG.uniform(.05, 1, (n, n))
            S = S @ S.T
            S /= np.linalg.eigvalsh(S).max()
            L = np.linalg.matrix_power(S, ell)
            d = np.sqrt(np.diag(L))
            M = d @ L @ d
            Z = np.trace(L @ L)
            A = np.trace(L)**2 / Z
            G = M/Z
            p = L*L / Z
            q = np.outer(d, d)*L/M
            r = p/q
            equal(q.sum(), 1)
            equal(p.sum(), 1)
            le(1, G)
            le(G, A)
            le(r, G)
            equal(np.sum(p/r**2), A/G**2)
            equal(np.sum(q/r), A/G**2)
            for axis in (0, 1):
                le(np.sum(q.sum(axis)**2/p.sum(axis)), A/G**2)
            COUNTS["transfer"] += 1


def exhaustive():
    # Fixed outer history at [0,3]. The two interior letters are binary.
    # At a width-two interval each revealed letter may select its own action.
    F = Fraction
    paths = list(product((0, 1), repeat=2))
    for i in range(19):
        mass = [1]*4 if not i else list(map(int, RNG.integers(1, 21, 4)))
        probs = {c: F(w, sum(mass)) for c, w in zip(paths, mass)}
        rewards = {}
        for u, v in combinations(range(4), 2):
            for a, b in paths:
                # Hide all letters strictly inside [u,v].
                key = (u, v, None if u < 1 < v else a, None if u < 2 < v else b)
                if not i:
                    val = int((u, v) == ((0, 1) if a == b else (2, 3)))
                    assert rewards.setdefault(key, F(val)) == val
                else:
                    rewards.setdefault(key, F(int(RNG.integers(0, 20)), 19))

        def payoff(state, path):
            u, v = state
            a, b = path
            return rewards[u, v, None if u < 1 < v else a, None if u < 2 < v else b]

        def expected(state):
            return sum(probs[c]*payoff(state, c) for c in paths)

        pure = [expected(iv) for iv in [(0, 3), (0, 1), (1, 2), (2, 3)]]
        bellman = pure.copy()
        for iv, bit in [((0, 2), 1), ((1, 3), 0)]:
            choices = list(combinations(range(iv[0], iv[1]+1), 2))
            for cp in product(choices, repeat=2):
                pure.append(sum(probs[c]*payoff(cp[c[bit]], c) for c in paths))
            bellman.append(sum(max(sum(probs[c]*payoff(sel, c)
                                      for c in paths if c[bit] == z) for sel in choices)
                               for z in (0, 1)))
        assert len(pure) == 22 and max(pure) == max(bellman)
        if not i:
            assert max(pure) == F(1, 2)
            assert all(max(payoff(s, c) for s in combinations(range(4), 2)) == 1 for c in paths)
        COUNTS['fixed-history policies'] += len(pure)


def hidden_letters():
    # Anti-chain: under the matching branch, all other tests fail on no accidental matches.
    for n in (2, 3, 8, 17, 31):
        for s in range(1, n+1):
            for t in range(1, n+1):
                left, right = t+1 <= s, n-t+1 <= n-s
                assert (left, right) == (t < s, t > s)
                COUNTS['anti-chain'] += 1
            assert Fraction(1, 2) * (1 + Fraction(n, n)) == 1


def compare_models(n=7):
    # The first coordinate is B. All projections below retain it.
    states = list(combinations(range(n), 2))
    outer = {(i, j): (*range(i+1), *range(j, n)) for i, j in states}
    inner = {(i, j): tuple(range(i, j+1)) for i, j in states}
    moves = {s: [v for v in combinations(inner[s], 2) if v != s] for s in states}
    root = (0, n-1)

    def project(P, ids):
        axis = tuple(1+i for i in range(n) if i not in ids)
        return P.sum(axis, keepdims=True)

    def cond(P, f, ids):
        return project(P*f, ids)/project(P, ids)

    def H(P, s):
        i, j = s
        return project(P, s)*project(P, ())/(project(P, (i,))*project(P, (j,)))

    def snell(P, rewards):
        best, policy = {}, {}
        for s in sorted(states, key=lambda v: v[1]-v[0]):
            array = [rewards[s]] + [cond(P, best[v], outer[s]) for v in moves[s]]
            # Both the payoff and all continuation values only use outside letters.
            array = np.stack(np.broadcast_arrays(*array))
            policy[s] = np.argmax(array, axis=0)
            best[s] = np.max(array, axis=0)
            equal(best[s], cond(P, best[s], outer[s]))
            for v in moves[s]:
                le(cond(P, best[v], outer[s]), best[s])
                COUNTS['Bellman edges'] += 1
        return best[root], policy

    def play(policy):
        # A separate forward evaluation, possible mergers do not double-count a path.
        reach = {s: np.zeros((2,)*(n+1), bool) for s in states}
        reach[root][:] = True
        stop = {}
        for s in sorted(states, key=lambda v: v[0]-v[1]):
            stop[s] = reach[s] & (policy[s] == 0)
            for a, v in enumerate(moves[s], 1):
                chosen = reach[s] & (policy[s] == a)
                assert not (reach[v] & chosen).any()
                reach[v] |= chosen
        assert np.all(sum(stop.values()) == 1)
        return stop, reach

    for trial in range(11):
        # Make an exactly Markov sequence, then add a non-Markov perturbation.
        q = RNG.uniform(.1, 1, (2, 2))
        q /= q.sum()
        for i in range(n-1):
            m = RNG.uniform(.04, 1, (2, 2, 2))
            m /= m.sum(-1, keepdims=True)
            q = q[..., None]*m.reshape((2,)+(1,)*i+(2, 2))
        if trial:
            q *= np.exp(RNG.normal(size=q.shape)*(.01 if trial < 5 else 1.6))
            q /= q.sum()
        Q = project(q, (0,))
        ell = np.ones_like(q)
        stopped = np.zeros_like(q, bool)
        D, stopped_sum = 0., 0.
        L = np.ones_like(q)
        tri = lambda x: (x-1)**2/(1+x)
        partial = 0.
        for i in range(1, n):
            kr = project(q, (i-1, i))/project(q, (i-1,))
            kt = project(q, range(i+1))/project(q, range(i))
            step = kr/kt
            equal(cond(q, step, range(i)), 1)
            change = tri(L*step)-tri(L)-(1-4/(1+L)**2)*L*(step-1)
            equal(change, 4*L**2*(step-1)**2/((1+L)**2*(1+L*step)))
            le(change, 4*(np.sqrt(step)-1)**2)
            partial += np.sum(q*change)
            L = L*step
            C = np.sqrt(ell)*(np.sqrt(step)-1)**2
            stopped_sum += np.sum(q*np.where(stopped, 0., C))
            D += np.sum(q*(np.sqrt(step)-1)**2)
            ell = np.where(stopped, ell, ell*step)
            stopped |= (ell > 4) | (ell < 1/4)
            Q = Q*kr
        equal(stopped_sum, np.sum(q*(np.sqrt(ell)-1)**2))
        le(stopped_sum, 2*D)
        equal(q[stopped]@ell[stopped], Q[stopped].sum())
        for P in (q, Q):
            le(P[stopped].sum(), 8*D)
        for i in range(n):
            equal(project(Q, (i,)), project(q, (i,)))
            if i:
                equal(project(Q, (i-1, i)), project(q, (i-1, i)))

        equal(L, Q/q)
        triangle = np.sum((q-Q)**2/(q+Q))
        hellinger = np.sum((np.sqrt(q)-np.sqrt(Q))**2)
        equal(partial, triangle)
        le(hellinger, triangle)
        le(triangle, 4*D)
        ep = lambda a: np.maximum(q-a*Q, 0).sum()
        em = lambda a: np.maximum(Q-a*q, 0).sum()
        le(max(ep(4), em(4)), 8*D)
        le(max(ep(2), em(2)), 9/8*triangle)
        tv = ep(1)
        equal(tv, em(1))
        r = RNG.uniform(.001, 1, (2, 2, 2)).reshape((2, 2)+(1,)*(n-2)+(2,))
        r /= np.sum(q*r)
        p = q*r
        G = r.max()
        A = G**2*np.sum(q/r)
        W = p/Q
        Wi = {i: project(p, (i,))/project(Q, (i,)) for i in range(n)}
        Wij = {s: project(p, s)/project(Q, s) for s in states}
        for i in range(n):
            le(Wi[i], G)
            le(np.sum(p/Wi[i]**2), A/G**2)
        le(np.sum(p/(Wi[0]*Wi[n-1])), A/G**2)
        out = {s: H(Q, root)/H(Q, s) for s in states}
        drop = {s: np.log(H(p, root)/H(p, s)) for s in states}
        for i, j in states:
            s = (i, j)
            equal(np.exp(drop[s]), out[s]*Wij[root]*Wi[i]*Wi[j]
                  /(Wij[s]*Wi[0]*Wi[n-1]))
            for v in [s] + moves[s]:
                equal(cond(Q, out[v], outer[s]), out[s])
                COUNTS['nested bridges'] += 1

        rewards = {s: RNG.uniform(size=project(Q, outer[s]).shape) for s in states}
        # The comparison uses the SAME rewards on both laws.
        V, policy = snell(p, rewards)
        Vq, policy_q = snell(Q, rewards)
        le(abs(np.sum(p*V)-np.sum(Q*r*Vq)), G*tv)
        def conditional_value_difference(s):
            ids = outer[s]
            pp = project(q, ids)
            qq = project(Q, ids)
            ct = .5*project(np.abs(q/pp-Q/qq), ids)
            affinity = project(np.sqrt(q*Q), ids)/np.sqrt(pp*qq)
            le(ct**2, 1-affinity**2)
            le(ct**2, 1 + qq/pp - 2*np.sqrt(qq/pp)*affinity)
            return ct
        differences = {s: conditional_value_difference(s) for s in states}
        le(np.abs(V-Vq), differences[root])
        for law, value, action in ((p, V, policy), (Q, Vq, policy_q)):
            stop, reach = play(action)
            z = sum(stop[s]*rewards[s] for s in states)
            equal(cond(law, z, outer[root]), value)
            equal(cond(Q, sum(stop[s]*out[s] for s in states), outer[root]), 1)
            stopped_tv = sum(stop[s]*differences[s] for s in states)
            le(np.sum(q*stopped_tv), 2*tv)
            le(np.sum(q*stopped_tv**2), hellinger)
            maximum = np.maximum.reduce([reach[s]*differences[s] for s in states])
            for threshold in (.001, .05, .25, .7):
                bad = p[maximum > threshold].sum()
                le(bad*threshold, 2*G*tv)
                le(bad*threshold**2, 4*G*D)
                COUNTS['stopped TV'] += 1
            barrier = np.maximum.reduce([reach[s]*out[s] for s in states])
            for u in (1, 2, 5, 17):
                event = barrier > u*Wi[0]*Wi[n-1]
                bound = np.minimum(1., 1/(u*Wi[0]*Wi[n-1]))
                le(cond(Q, event, outer[root]), bound)
                for a in (1, 1.2, 4):
                    le(p[event].sum(), a*a*A/(u*G**2)+G*(ep(a)+a*em(a)))
            for b in (.02, .1, .4, 1.1):
                f = np.maximum(1-W/(3*b), 0)
                first = np.maximum.reduce(np.broadcast_arrays(*[
                    cond(Q, f, range(j+1)) for j in range(n)]))
                second = np.maximum.reduce(np.broadcast_arrays(*[
                    cond(Q, first, range(i, n)) for i in range(n)]))
                le(np.sum(Q*first**2), 4*np.sum(Q*f**2))
                le(np.sum(Q*second**2), 16*np.sum(Q*f**2))
                hit = np.zeros(q.shape, bool)
                for s in states:
                    i, j = s
                    h = cond(Q, cond(Q, f, range(j+1)), range(i, n))
                    equal(h, cond(Q, f, inner[s]))
                    equal(cond(Q, h, outer[s]), cond(Q, f, s))
                    le(1-Wij[s]/(3*b), cond(Q, second, outer[s]))
                    hit |= reach[s] & (Wij[s] < b)
                le(Q[hit].sum(), 9/4*np.sum(Q*second**2))
                for a in (1, 1.2, 4):
                    le(np.sum(Q*f**2), 4*b*a*a*A/(9*G**2)+em(a))
                    le(p[hit].sum(), 16*a**3*b*A/G+G*(ep(a)+36*a*em(a)))
                COUNTS['adaptive cutoffs'] += 1

        # Optimal event reports pay one on any permitted threshold crossing.
        for d in (0, .15, .5, 1, 3, 15):
            test = {s: (drop[s] > d).astype(float) for s in states}
            opt, exercise = snell(p, test)
            stop, reach = play(exercise)
            reached = np.logical_or.reduce([reach[s] & (drop[s] > d) for s in states])
            equal(p[reached].sum(), np.sum(p*opt))
            for a in (1, 1.2, 4):
                le(np.sum(p*opt), 8*np.sqrt(2)*a**3*A*np.exp(-d/2)+G*(4*ep(a)+37*a*em(a)))
            COUNTS['optimal crossings'] += 1


def quaternion_test():
    def mult(x, y):
        a, b, c, d = np.moveaxis(x, -1, 0)
        e, f, g, h = np.moveaxis(y, -1, 0)
        return np.stack([a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                         a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e], -1)

    def inv(x):
        return x*np.array([1., -1., -1., -1.])

    def exp(x):
        a = np.linalg.norm(x, axis=-1, keepdims=True)
        return np.concatenate((np.cos(a), x*np.sinc(a/np.pi)), -1)

    def tangent(x):
        return np.concatenate((np.zeros_like(x[..., :1]), x), -1)

    def face(a):
        return mult(mult(a[:, 0], a[:, 1]), inv(mult(a[:, 3], a[:, 2])))

    for h in (3, 7, 13, 29):
        delta = .1/h**2
        sigma = np.sqrt(h)*delta
        r = .002/h
        A = 10.
        for amp in (0, .5, 1.4, 2.5, 8, 25):
            for _ in range(4):
                base = RNG.normal(size=(4, 4))
                base /= np.linalg.norm(base, axis=-1, keepdims=True)
                base[3] = mult(exp(np.array([-amp*delta, 0., 0.])),
                               mult(base[0], mult(base[1], inv(base[2]))))
                z = r*.2*RNG.uniform(-1, 1, size=(h-1, 4, 3))
                v = RNG.normal(size=z.shape)
                v /= np.linalg.norm(v)
                t = .02*r

                def envelope(x):
                    P = face(mult(exp(x), base)) - np.array([1., 0, 0, 0])
                    E = P - face(base[None, ...]) + np.array([1., 0, 0, 0])
                    dx = mult(tangent(x), base)
                    for col in range(4):
                        L = np.broadcast_to(base, dx.shape).copy()
                        L[:, col] = dx[:, col]
                        E = E-face(L)
                    x2 = np.sum(x*x, axis=(1, 2))
                    le(np.linalg.norm(E, axis=1), A*x2)
                    u = P
                    for _ in range(100):
                        a = np.linalg.norm(u)/sigma
                        y = np.clip(a-1, 0., 1.)
                        c = y**3*(10-15*y+6*y*y)
                        dc = 30*y*y*(1-y)**2 * u/(sigma**2*a)
                        s = np.sqrt(np.sum(u*u, axis=1)+delta*delta)
                        B = A*(x2@s)-np.sum(E*u)
                        le(0, B)
                        u2 = P + c*(A*(x2/s)[:, None]*u-E)+B*dc
                        if np.linalg.norm(u2-u) < 1e-16:
                            break
                        u = u2
                    else:
                        raise RuntimeError("stationary equation did not converge")
                    val = np.sum(u*P-u*u/2)+c*B
                    F = .5*np.sum(P*P)
                    le(F, val, 1e-14)
                    if np.linalg.norm(P) <= sigma:
                        equal(val, F, 1e-14)
                    return val, int(a > 1)+int(a >= 2)

                G, zone = envelope(z)
                Gp = envelope(z+t*v)[0]
                Gm = envelope(z-t*v)[0]
                d2 = (Gp+Gm-2*G)/(t*t)
                le(-10*h*delta*np.max(np.sum(v*v, axis=(1, 2))), d2, 5e-5)
                le(d2, 50)
                COUNTS[f"quaternion zone {zone}"] += 1

                def electric(x):
                    return .5*np.sum((exp(x[:, 0])-exp(x[:, 1]))**2)

                d2 = (electric(z+t*v)+electric(z-t*v)-2*electric(z))/(t*t)
                le(np.sum((v[:, 0]-v[:, 1])**2) - 8*r*r, d2, 1e-10)
                COUNTS["electric"] += 1
    for i in range(3):
        assert COUNTS[f"quaternion zone {i}"]


def decorated_bridges():
    # B, four gates, three gaps, two unrevealed corridors. Corridors have parents on BOTH sides.
    gate = [1, 2, 3, 4]
    gap = [5, 6, 7]
    corridor = {1: 8, 2: 9}
    states = list(combinations(range(4), 2))

    def marg(t, ids):
        return t.sum(axis=tuple(i for i in range(t.ndim) if i not in ids), keepdims=True)

    def cond(t, x, ids):
        return marg(t*x, ids)/marg(t, ids)

    def left(j):
        return {0, *gate[:j+1], *gap[:j], *(z for a, z in corridor.items() if a < j)}

    def right(i):
        return {0, *gate[i:], *gap[i:], *(z for a, z in corridor.items() if a > i)}

    for trial in range(10):
        raw = RNG.uniform(.01, 1., size=(2,)*8 + (1, 1))
        raw /= raw.sum()
        base = marg(raw, left(0))
        for i in range(3):
            now = {0, gate[i]}
            step = now | {gap[i], gate[i+1]}
            base = base*marg(raw, step)/marg(raw, now)
        full, Q = raw, base
        for i, d in corridor.items():
            shape = tuple(2 if a in {0, gate[i], gap[i-1], gap[i], d} else 1 for a in range(10))
            trans = RNG.uniform(.01, 1., size=shape)
            trans /= trans.sum(axis=d, keepdims=True)
            full = full*trans
            Q = Q*trans
        equal(np.abs(full-Q).sum(), np.abs(raw-base).sum())
        equal(np.sum(full*np.log(full/Q)), np.sum(raw*np.log(raw/base)))
        f = RNG.uniform(size=Q.shape)

        def H(u, v):
            A, B = {0, gate[u]}, {0, gate[v]}
            return marg(Q, A|B)*marg(Q, {0})/(marg(Q, A)*marg(Q, B))

        for i, j in states:
            internal = left(j) & right(i)
            external = left(i) | right(j)
            pair = {0, gate[i], gate[j]}
            equal(cond(Q, cond(Q, f, left(j)), right(i)), cond(Q, f, internal))
            equal(cond(Q, cond(Q, f, internal), external), cond(Q, f, pair))
            for u, v in combinations(range(i, j+1), 2):
                equal(cond(Q, 1/H(u, v), external), 1/H(i, j))
                COUNTS['decorated bridges'] += 1
        # Premature disclosure in a toy model does change the interior law.
        before = left(1) | right(3)
        if trial == 0:
            assert np.max(np.abs(cond(Q, 1/H(2, 3), before | {corridor[1]})-1/H(1, 3))) > 1e-6



def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--lean", action="store_true")
    options = args.parse_args()
    COUNTS["faces"] = sum(geom(k, h, w) for k in (8, 9, 12, 15, 17, 21, 26)
                          for h in range(2, min(6, k)) for w in range(1, min(7, k//2)))
    COUNTS["scalar"], _ = dual_test()
    COUNTS["chain cells"] = 144
    print("six-column chain error", chain_test())
    quaternion_test()
    transfer_test()
    exhaustive()
    hidden_letters()
    compare_models()
    decorated_bridges()
    print("EXV 233 finite checks", dict(COUNTS))
    if options.lean:
        lean()


if __name__ == "__main__":
    main()

