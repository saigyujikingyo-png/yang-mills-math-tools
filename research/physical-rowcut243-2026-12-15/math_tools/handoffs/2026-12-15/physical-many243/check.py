"""Offline tests of MNY. Synthetic tables, no Wilson samples or writes."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

count = Counter()
max_violation = 0.
rng = np.random.default_rng(243371)


def upper(x, y, name):
    global max_violation
    excess = float(np.max(np.asarray(x) - np.asarray(y)))
    assert excess < 1e-10, (name, excess)
    max_violation = max(max_violation, excess)
    count[name] += 1


def spectral(p):
    p = p[p.sum(axis=1) > 0]
    p = p[:, p.sum(axis=0) > 0]
    k = p / np.sqrt(p.sum(axis=1)[:, None] * p.sum(axis=0)[None, :])
    return np.linalg.svd(k, compute_uv=False)


def marginal(p, axes):
    return p.sum(axis=tuple(i for i in range(p.ndim) if i not in axes))


def chain(m, steps, eps, mode):
    # Coordinates D, Y1, Y2, X_1,...,X_N, D'. Each anchor is optional.
    shape = (m,) * (steps + 4)
    ids = np.ogrid[tuple(slice(n) for n in shape)]
    d, y, z = ids[:3]
    p = (rng.random(m) + 1.)[d]
    if mode == 0:
        p = p * (1 + .2 * ((y+z) % m == d))
    elif mode == 1:
        p = p * (eps + (y == d)) * (eps + (z == d))
    else:
        p = p * (eps + (y == d)) * (1 + .1*(z == d))
    prev = d
    for new in ids[3:]:
        p = p * ((new == prev) * (1-eps) + eps/m)
        prev = new
    p /= p.sum()
    # A small nonlocal factor breaks the exact reverse filtration under true law.
    t = p * (1 + eps * (d == (ids[-1]+ids[-2]+y) % m))
    t /= t.sum()
    delta = np.abs(p-t).sum() / 2
    disagree = np.broadcast_to(d != ids[-1], shape)
    alpha = t[disagree].sum()
    beta = 3*alpha + 4*delta
    omega = np.abs(marginal(t, [0]) - 1/m).sum()/2
    v_total = 0.
    cuts = tuple(range(3, 3+steps))
    thresholds = [.05, .3, .7]
    event = np.zeros(len(thresholds))
    for j in (1, 2):
        fail = np.zeros(shape, bool)
        fail_end = np.zeros(shape, bool)
        for i in cuts:
            pred = marginal(p, (0, j, i)).argmax(axis=0)
            lab = pred[ids[j], ids[i]]
            fail |= (lab != d)
            fail_end |= (lab != ids[-1])
        upper(p[fail_end].sum(), 2*p[disagree].sum(), 'first_failure')
        upper(t[fail].sum(), beta, 'MNY4')
        for a in range(m):
            mask = np.broadcast_to(ids[j] == a, shape)
            mass = t[mask].sum()
            wt = t * mask / mass
            post = marginal(wt, [0])
            v = 1-np.dot(post, post)
            v_total += mass*v
            err = wt[fail].sum()
            s_min = min(spectral(marginal(wt, pair))[1] for pair in combinations(cuts, 2))
            upper((1-s_min)*v, 4*err, 'MNY6')
            for idx, th in enumerate(thresholds):
                event[idx] += mass * (s_min >= 1-th)
    r = spectral(marginal(t, (1, 2)))
    lack = 1-r.sum()/m
    upper(lack-2*omega, v_total, 'MNY7')
    for prob, th in zip(event, thresholds):
        upper(lack, prob+8*beta/th+2*omega, 'MNY8')
        upper(th*max(0, 1-np.count_nonzero(r>=1-th)/m), lack, 'MNY9')
    count['chain_atoms'] += p.size


def projection_tables():
    # Includes incomplete observations, zero rows, ragged alphabets and missing labels.
    for m, a, b in product((2, 5, 9, 16), (2, 5, 11), (4, 7, 19)):
        for q in range(9):
            w = rng.random((m, a, b))**(1+q*q)
            w *= rng.random(w.shape) > .5
            w[0, 0, 0] = .1
            if q == 1:
                w[-1] = 0
            w /= w.sum()
            d = w.sum(axis=(1, 2))
            total = 0.
            for v in (w.sum(axis=1), w.sum(axis=2)):
                den = v.sum(axis=0)
                total += 1 - ((v[:, den>0]**2) / den[den>0]).sum()
            r = spectral(w.sum(axis=0))
            upper(1-r[:m].sum()/m-np.abs(d-1/m).sum(), total, 'MNY7_sparse')


def hashing(m, size, r):
    # Exact enumeration of every report, including collisions and the case R=1.
    weights = {(d,y,z): 1+int(rng.integers(25)) + 300*(d%3 == y)*(d%3 == z)
               for d,y,z in product(range(m), range(3), range(3))}
    total = sum(weights.values())
    p = {k: Q(v, total) for k,v in weights.items()}
    marginal_d = [sum(v for k,v in p.items() if k[0]==d) for d in range(m)]
    tv = sum(abs(x-Q(1,m)) for x in marginal_d)/2
    lists = {}
    delta = Q(1, 4)
    for j,a in product((1,2), range(3)):
        wt = [sum(v for k,v in p.items() if k[0]==d and k[j]==a) for d in range(m)]
        top = sorted(range(m), key=lambda d: -wt[d])[:size-1]
        kept = sum(wt[d] for d in top)
        if kept > (1-delta)*sum(wt):
            lists[j,a] = top
    gate = {k: v for k,v in p.items() if (1,k[1]) in lists and (2,k[2]) in lists}
    acc = Q(0)
    for g in product(range(r), repeat=m):
        bad = [Q(0)]*r
        hist = [[Q(0)]*m for _ in range(r)]
        for (d,y,z),v in gate.items():
            hist[g[d]][d] += v
            for j,a in ((1,y),(2,z)):
                good = [u for u in lists[j,a] if g[u]==g[d]]
                if good != [d]:
                    acc += v
        for i,w in enumerate(hist):
            if 2*sum(sorted(w,reverse=True)[:1]) > sum(w):
                bad[i] = sum(w)
        assert sum(bad) <= 2*(Q(r,m)+tv)
        count['MNY12_exact'] += 1
    assert acc / (r**m) <= 2*delta + Q(2*(size-2),r)
    count['MNY11_exact'] += 1
    count['gate_atoms'] += len(gate)


def rank_estimate(d, theta):
    n = 2*d
    z = .5
    probs = rng.random(n) + .6
    probs /= probs.sum()
    assert probs.min() >= z/(4*d)
    e = z*theta / 180
    u = rng.random((n,n,n))
    u /= u.sum(axis=(1,2))[:,None,None]
    t = e*u
    for i in range(n):
        t[i,i,i] += 1-e
    t *= probs[:,None,None]
    s = spectral(t.sum(axis=0))
    upper(1-theta, s[d-1]**2, 'MNY13')


def lists_direct():
    # The information score in MNY19 uses the unscreened joint law.
    for size in (2, 3, 6):
        for n in (31, 201, 1201):
            for delta in (.1, .2, .45):
                d = np.arange(n)
                prior = (.7 + rng.random(n)) / n
                prior[0] *= 4
                prior /= prior.sum()
                omega = np.abs(prior - 1/n).sum()/2
                a = np.arange((n+size-2)//(size-1))
                outputs = []
                for shift in (0, 1):
                    encoded = ((d+shift)%n)//(size-1)
                    k = (encoded[:,None] == a) * .999 + .001/len(a)
                    post = prior[:,None] * k
                    post /= post.sum(axis=0)
                    ids = np.argsort(-post,axis=0)[:size-1,:]
                    top = np.zeros_like(post, dtype=bool)
                    top[ids,a] = True
                    gate = ((~top)*post).sum(axis=0) < delta
                    trim = top & (post>=delta/size) & (prior[:,None]<=2/n)
                    outputs.append((k, gate, trim))
                (k,g,u), (l,h,v) = outputs
                # Product-law bound by the sum of inclusion probabilities.
                pk, pl = prior @ k, prior @ l
                joint = (k.T * prior) @ l
                independent = pk[:,None] * pl[None,:]
                upper((u @ pk) @ (v @ pl), 2*size**2/(n*delta**2), 'MNY19_product')
                witness = prior @ ((u*k*g).sum(axis=1) * (v*l*h).sum(axis=1))
                gate = g[:,None] & h[None,:]
                upper(joint[gate].sum()-witness, 4*delta+2*omega, 'MNY19_coverage')
                threshold = n*delta**2/(2*size**2) * .1
                upper(joint[gate & (joint < independent*threshold)].sum(),
                      4*delta+2*omega+.1, 'MNY19')


def controls():
    for m in (4, 5, 7, 11):
        choices = list(combinations(range(m), 2))
        k = np.array([[1/(m-1) if d in pair else 0.0 for pair in choices]
                      for d in range(m)])
        roots = spectral((k.T @ k)/m)
        expected = np.array([1.] + [(m-2)/(2*(m-1))]*(m-1)
                            + [0.]*(len(choices)-m))
        upper(abs(roots-expected), 0., 'two_list_obstruction')
        assert np.all((k>0).sum(axis=0) == 2)
    for m in (2, 3, 7):
        coins = [(d,z,(d+z)%m) for d,z in product(range(m),repeat=2)]
        for i in [1,2]:
            assert len(set((a[0],a[i]) for a in coins)) == m*m
        assert all((y-z)%m == d for d,z,y in coins)
        assert all(len({d for d, y in product(range(m),repeat=2)
                        if d==y and y==a})==1 for a in range(m))
        count['controls'] += 1


def lean():
    here = Path(__file__).resolve().parent
    core = Path(os.getenv('VERIFIED_CORE', here.parents[3] / 'VerifiedCore'))
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert libs
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str,libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan','run',release,'lean','-j2','-DwarningAsError=true',str(path)],
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env=env)
    print(proc.stdout,end='')
    proc.check_returncode()
    res = re.findall(r"'Many243\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    res += [(x, '') for x in re.findall(
        r"'Many243\.(\w+)' does not depend on any axioms",proc.stdout)]
    assert len(res) == 15
    assert sorted(x for x,_ in res) == sorted(re.findall(
        r'^theorem (\w+)',path.read_text(),flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext','Classical.choice','Quot.sound'}
               for _,ax in res)
    count['lean'] = len(res)


if __name__ == '__main__':
    for args in product((2,3,4),(2,3,4),(1e-7,.015,.2),range(3)):
        chain(*args)
    projection_tables()
    for args in product((5,6),(2,3,4),(1,2,3)):
        hashing(*args)
    for args in product((2,3,7,15),(.02,.3,.9)):
        rank_estimate(*args)
    lists_direct()
    controls()
    if '--lean' in sys.argv:
        lean()
    print(dict(sorted(count.items())), 'max_floating_violation=',max_violation)
