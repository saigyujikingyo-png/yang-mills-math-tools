"""Offline checks of the LP finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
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
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Loops241\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Loops241\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 42
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)








def kl(p, q):
    mask = p > 0
    return p[mask] @ (np.log(p[mask]) - np.log(q[mask]))


def prob(x, axis=None):
    return x / x.sum(axis=axis, keepdims=True)


def joint(p, labels, dim):
    return np.bincount(labels, weights=p, minlength=dim)


def pij(m, x):
    z = m @ x
    return np.prod(np.where(x, z, 1-z), axis=1)


def check_bridge(rng):
    # LP5-10, LP28 on two distinct conditioning classes, by independent
    # enumeration of the reversible polygon on whole configuration rows.
    ma = 0.
    count = 0
    for n in (2, 4):
        x = np.array(list(product(range(2), repeat=n)))
        d, l = len(x), n//2
        y = np.indices([d]*n).reshape(n, -1).T
        zi = x[y, np.arange(n)] @ (1 << np.arange(n-1, -1, -1))
        for _ in range(42):
            a = prob(rng.random(2))
            b = prob(rng.random(2))
            ds, rhs = kl(a, b), kl(a, b)
            for ai, bi in zip(a, b):
                f = rng.normal(size=(n,2,2))
                logw = f[np.arange(n), x, np.roll(x, -1, axis=1)].sum(1)
                p = prob(np.exp(logw))
                gamma = np.outer(p,p)
                w = np.exp(rng.normal(size=gamma.shape))
                omega = prob((w+w.T)*gamma)
                m = omega.sum(1)
                reference = pij(m,x)
                j = kl(omega,np.outer(m,m))
                ds += ai*kl(omega,gamma)
                rhs += ai*(2*kl(m,p)+j)
                transition = omega/m[:,None]
                half = np.linalg.matrix_power(transition,l)
                yy = np.roll(y,-1,axis=1)
                v = transition[y,yy].prod(1)*m[y[:,0]]/half[y[:,l],y[:,0]]
                # first half forward from Y0, second half reverse from Y_l
                # conditional on the bridge back to Y0
                assert abs(v.sum()-1)<1e-11
                for i in range(n):
                    w = joint(v,d*y[:,i]+yy[:,i],d*d).reshape(d,d)
                    assert np.max(np.abs(w-omega))<1e-11
                cost = kl(v,m[y].prod(1))
                endcost = kl(m[:,None]*half, np.outer(m,m))
                ma = max(ma,abs(cost-(n*j-endcost)))
                z = joint(v,zi,d)
                assert kl(z,reference) <= cost + 1e-11
                assert np.max(abs(m@x-z@x))<1e-11
                fxy = f[np.arange(n),x[:,None,:],np.roll(x[None,:,:],-1,axis=2)].sum(2)
                cross = (logw[:,None]+logw[None,:]-fxy-fxy.T)*.5
                value = (cross*omega).sum()
                ma = max(ma,abs(value - (m-z)@logw))
                budget = kl(m,reference)-kl(m,p)
                ma = max(ma,abs(value-budget+kl(z,reference)-kl(z,p)))
                assert value >= budget-n*j+endcost-1e-11
                pi = pij(p,x)
                ma = max(ma,abs((cross*gamma).sum()-kl(p,pi)-kl(pi,p)))
                # arbitrary comparison cycle; same selection
                t = rng.normal(size=(n,2,2))
                lab = t[np.arange(n),x[:,None,:],np.roll(x[None,:,:],-1,axis=2)].sum(2)
                q = prob(np.exp(np.diag(lab)))
                c = m@np.diag(lab)-(lab*omega).sum()
                assert kl(m,q) >= kl(m,reference)-c-n*j-1e-11
                count += 1
            ma = max(ma,abs(rhs-ds))
    assert ma < 2e-11
    return count, ma


def check_markers(rng):
    # Construct mixtures with a shared marker and independent one-row
    # projections after removing one slit in every other row.
    ma = 0.
    count = 0
    for n in (2,3,4):
        geom = np.array(list(product(range(4), repeat=n)))
        A, G = geom//2, geom%2
        axis = 1 << np.arange(n)
        aa, gg = A@axis, G@axis
        d = 2**n
        for _ in range(60):
            r = 3
            mix = prob(rng.random(r)+1)
            baseA = prob(rng.random((r,2)),axis=1)
            pi = np.repeat(mix@baseA,2)*.5
            pri = np.prod(pi[geom],1)
            pm = []
            pm0 = []
            for v,b in enumerate(mix):
                ref = baseA[v,A].prod(1)/d
                mask = (-1.)**G.sum(1)
                full = ref*(1+mask*rng.uniform(-.98,.98,size=d)[aa])
                pm0.append(b*full)
                pm.append(b*full*rng.uniform(.01,1,len(full)))
            pm = np.array(pm)
            pm0 = np.array(pm0)
            xi = pm.sum()
            mat = pm/xi
            m = mat.sum(0)
            prev = pm0.sum(0)
            maA = joint(m,aa,d)
            tail = np.ones_like(m)
            for i in range(n):
                p = joint(m,aa*2+G[:,i],2*d)
                tail *= (p[aa*2+G[:,i]]/maA[aa])
                for v in range(r):
                    ref = baseA[v,A].prod(1)/d
                    check = joint(pm[v],aa*2+G[:,i],2*d)
                    assert np.all(check <= mix[v]*joint(ref,aa*2+G[:,i],2*d)+1e-12)
                ident = 4*(aa-A[:,i]*axis[i])+geom[:,i]
                piRi = pi[geom[:,i]] * joint(m,aa-A[:,i]*axis[i],d)[aa-A[:,i]*axis[i]]
                Ri = kl(joint(m,ident,4*d),joint(piRi,ident,4*d)/2**(n-1))
                assert Ri <= np.log(2*r/xi)+1e-10
            total = kl(m,maA[aa]*tail)
            assert total >= kl(m,pri)-n*np.log(2*r/xi)-1e-11
            assert kl(m,pri) >= m@(np.log(prev)-np.log(pri))-1e-11
            # LP17, LP35
            jointa = np.array([joint(v,aa,d) for v in mat])
            jg = kl(mat, jointa[:,aa]*m/maA[aa])
            inc = 0.
            for i in range(n):
                pair = np.array([joint(v,aa*2+G[:,i],2*d) for v in mat])
                inc += kl(pair, np.repeat(jointa/maA,2,axis=1)*pair.sum(0))
            mix_total = 0.
            for sub in mat:
                sm = sub.sum()
                probx = sub/sm
                mag = joint(probx,aa,d)
                per = mag[aa].copy()
                for i in range(n):
                    ix = aa*2+G[:,i]
                    per *= joint(probx,ix,2*d)[ix]/mag[aa]
                mix_total += sm*kl(probx,per)
            ma = max(ma,abs(mix_total-total-jg+inc))
            assert total <= mix_total+(n-1)*np.log(r)+1e-12
            # arbitrary symmetric tilt of two completions given A
            rows = np.empty((d,d),dtype=int)
            rows[aa,gg] = np.arange(len(m))
            om = np.empty((d,d,d))
            for a in range(d):
                law = m[rows[a]]/maA[a]
                q = np.outer(law,law)
                om[a] = maA[a]*(.5*q+.5*np.diag(law))
            debt = kl(om,m[rows][:,:,None]*m[rows][:,None,:]/maA[:,None,None])
            R = []
            for i in range(n):
                mats = joint(m,4*(aa-A[:,i]*axis[i])+geom[:,i],4*d).reshape(d,4)
                R.append(kl(mats,mats.sum(1)[:,None]*pi))
            for i in range(n):
                j = (i+1)%n
                x, y = geom[rows,i], geom[rows,j]
                lab = 4*x[:,:,None]+y[:,None,:]
                lam = joint(om.ravel(),lab.ravel(),16)
                assert kl(lam,np.outer(pi,pi).ravel()) <= R[i]+R[j]+debt+1e-11
            count += 1
    assert ma<1e-10
    return count, ma

def check_strip(rng):
    count = cuts = 0
    worst = 0.
    for d, n in product((2,3,5,7),(4,6,8,12,16)):
        for _ in range(24):
            w = rng.uniform(.01,2,(d,d))
            s = w@w.T/d + np.diag(rng.random(d))
            s /= np.linalg.eigvalsh(s)[-1]
            z = np.array([np.trace(np.linalg.matrix_power(s,i)) for i in range(1,n+1)])
            long = np.linalg.matrix_power(s,n-1)
            p = s*long/z[-1]
            h = np.sqrt(np.diag(long))
            U = s*np.outer(h,h)
            norm = U.sum()
            q = U/norm
            assert z[-1] <= norm+1e-12 and norm <= z[-2]+1e-12
            assert np.all(p<=U/z[-1]+1e-12)
            a, b = rng.integers(2,size=(2,d))
            X, Y, V, W = np.indices((d,d,d,d)).reshape(4,-1)
            mat = joint(p.ravel(), (2*a[:,None]+b).ravel(),4)
            gamma = np.where((a[X]==a[V]) & (b[Y]==b[W]),
                             p[X,Y]*p[V,W]/mat[2*a[X]+b[Y]],0.)
            c = .5*np.log(s[X,Y]*s[V,W]/(s[X,W]*s[V,Y]))
            k = .5*np.log(long[X,Y]*long[V,W]/(long[X,W]*long[V,Y]))
            worst = max(worst,abs(gamma.sum()-1),abs(gamma@np.exp(-2*(c+k))-1))
            assert gamma@np.exp(-c) <= norm/z[-1]+1e-10
            # choose two-completion events which favor small crosses
            for t in (-2.,-.5,1.):
                om = prob(gamma*np.exp(t*c))
                m = joint(om,X*d+Y,d*d).reshape(d,d)
                aa = joint(m.ravel(),(2*a[:,None]+b).ravel(),4)
                mx = np.array([m[:,b==j].sum(1) for j in range(2)])
                my = np.array([m[a==i,:].sum(0) for i in range(2)])
                ind = mx[b[None,:],np.arange(d)[:,None]]*my[a,:]/aa[2*a[:,None]+b]
                debt = kl(om,gamma)
                total = kl(m,ind)
                assert om@c >= total-debt-math.log(norm/z[-1])-1e-10
                assert total <= debt+math.log(d)+1e-10
                count += 1

    for n in (2,3,4,5,6):
        x = np.array(list(product(range(2),repeat=n)))
        xp = np.roll(x,-1,axis=1)
        for _ in range(20):
            f = rng.uniform(-2,2,(n,2,2))
            T = f[np.arange(n),x[:,None,:],xp[None,:,:]]
            lab = T.diagonal(axis1=0,axis2=1).T
            cc = lab[:,None,:]+lab[None,:,:]-T-T.transpose(1,0,2)
            m = prob(np.exp(lab.sum(1)))
            for mask in product(range(2),repeat=n):
                if sum(mask)%2: continue
                v = m@np.exp(-(cc@mask))@m
                worst = max(worst,abs(v-1))
                cuts += 1
    assert worst<1e-10
    return count, cuts, worst


def check_rank(rng):
    count = flats = 0
    worst = 0.
    for n in (2,3,4,5,6):
        d = 3
        x = np.array(list(product(range(d),repeat=n)))
        axis = d**np.arange(n)
        for _ in range(40):
            R = rng.integers(1,d+1,size=n)
            R = np.roll(R,n-1-np.argmin(R))
            T = np.ones(len(x))
            for i, r in enumerate(R):
                a = rng.random((d,r)) + .05
                b = rng.random((r,d)) + .05
                T *= (a@b)[x[:,i],x[:,(i+1)%n]]
            s = prob(T)
            mu = prob((.75+s*len(T))*rng.uniform(.01,2,len(T)))
            debt = kl(mu,s)
            same, chain, ck = 0., 0., 0.
            for j in range(1,n):
                flat = x[:,j]*d**j + x[:,:j]@axis[:j]
                p, q = [joint(v,flat,d**(j+1)).reshape(d,-1) for v in (mu,s)]
                sig = np.linalg.svd(q/np.sqrt(np.outer(q.sum(1),q.sum(0))),compute_uv=False)
                rank = R[j-1]*R[-1]
                assert np.sum(sig>1e-10)<=rank and sig.sum()<=rank+1e-10
                info = kl(p,np.outer(p.sum(1),p.sum(0)))
                worst = max(worst,info-kl(p,q)-np.log(sig.sum()))
                assert kl(p,q)<=debt+1e-11
                W = q * (p.sum(0)/q.sum(0))
                assert np.linalg.matrix_rank(W, tol=1e-11)<=rank
                inc = kl(p,W)
                assert info<=inc+math.log(rank)+1e-11
                ck += inc
                chain += info
                same += math.log(rank)
                flats += 1
            assert abs(same-np.log(R).sum()-(n-2)*math.log(R[-1]))<1e-12
            assert ck<=debt+1e-11 and chain<=debt+same+1e-11
            count += 1
    assert worst<1e-10
    return count, flats, worst


def check_examples():
    ising = 0
    for t,n in product((.01,.075,.25,.35,.7,.8),(2,4,6,8)):
        k = math.atanh(t)
        x = np.array(list(product((-1,1),repeat=n)))
        p = prob(np.exp(k*(x*np.roll(x,-1,axis=1)).sum(1)))
        b = -math.log(2*p[0])
        j = k*t-math.log(math.cosh(k))
        lhs = (n-1)*math.log(2)-b-n*k*(1-t)
        assert abs(lhs-n*j+math.log1p(t**n))<1e-11
        if n == 2:
            tt = math.tanh(2*k)
            assert abs(math.log(2)-b-2*k*(1-tt)-(2*k*tt-math.log(math.cosh(2*k))))<1e-11
        ising += 1
    count = 0
    for n, m, a in product((3,4,5,6),(1,2,3),(2,3,4)):
        layers = {}
        for digits in product(range(a),repeat=m):
            val = sum(z*(a*n)**j for j,z in enumerate(digits))
            layers.setdefault(sum(z*z for z in digits),[]).append(val)
        S = max(layers.values(),key=len)
        # Dynamic count of step tuples, no sampling or search cutoff.
        from collections import Counter
        u = Counter({0:1})
        for _ in range(n-1):
            v = Counter()
            for z,w in u.items():
                for s in S:
                    v[z+s] += w
            u = v
        R = 2*n*(a*n)**m
        assert all(u[(n-1)*s]==1 for s in S)
        assert sum(R-(n-1)*s for s in S)*2 >= R*len(S)
        assert len(S)*(m*a*a+1) >= a**m
        count += 1
    dense = 0
    for n,R in product((3,4,5),(6,7,8)):
        S = [0,1]
        states = [[(j,j+z) for j in range(R) for z in S if j+z<R] for _ in range(n-1)]
        states += [[(j+(n-1)*z,j) for j in range(R) for z in S if j+(n-1)*z<R]]
        D = sum(map(len,states))
        pad = np.cumsum([0]+list(map(len,states)))
        eps = F(1,8)
        lam = eps/(16*D*D)
        assert (2*lam*D)**2/(1-2*lam*D) < lam*eps
        gen = np.full((D,D),float(eps))
        for i, row in enumerate(states):
            j = (i+1)%n
            W = np.array([[1 if b==c else float(eps) for c,_ in states[j]]
                          for _,b in row])
            assert np.linalg.matrix_rank(W)<=R
            gen[pad[i]:pad[i+1],pad[j]:pad[j+1]]=W
            gen[pad[j]:pad[j+1],pad[i]:pad[i+1]]=W.T
        gen -= np.diag(gen.sum(1))
        vals, vec = np.linalg.eigh(np.eye(D)+float(lam)*gen)
        H = (vec*np.log(vals))@vec.T
        assert np.min(H[~np.eye(D,dtype=bool)])>0
        for t in (.125,.5,1.3,5.):
            assert ((vec*vals**t)@vec.T).min()>0
            dense+=1
    return ising,count,dense


if __name__ == '__main__':
    if sys.argv[1:] == ['--lean']:
        lean()
    elif sys.argv[1:]:
        raise SystemExit('check.py [--lean]')
    rng = np.random.default_rng(241)
    print('bridge', check_bridge(rng))
    print('markers', check_markers(rng))
    print('short strip, even cuts',check_strip(rng))
    print('rank, prefix',check_rank(rng))
    print('Ising, layers, powers',check_examples())
    print('PASS LP241')
