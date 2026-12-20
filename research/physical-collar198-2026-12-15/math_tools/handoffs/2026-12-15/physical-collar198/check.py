"""Independent deterministic finite checks for CL. No Wilson sampling."""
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
    results = re.findall(r"'Window198\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window198\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 33
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)







def disintegration():
    # label i, segment g, remaining chord r, exterior e, record h, upper and lower halves
    nex = 0
    extreme = 0
    for z in range(1, 9):
        w = {(i,g,r,e,h): 1+(3*i*g+4*i+g*r+2*e*i+e*h+z*(e+g+2*i+1)) % 17
             for i,g,r,e,h in product(range(2), repeat=5)}
        weights = sum(w.values())
        def prob(i,g,r,e,h,x):
            y = [(1+((z*(i+1)*(x+1)+e+x*(2*g+h)+r+3*g*i)%7))**2
                 for x in range(3)]
            return F(y[x],sum(y))
        pi = {(*a,x,y): F(v,weights)*prob(*a,x)*prob(*a,y)
              for a,v in w.items() for x,y in product(range(3),repeat=2)}
        def marginal(fields):
            out = {}
            for root,p in pi.items():
                q = tuple(root[j] for j in fields)
                out[q] = out.get(q,0)+p
            return out
        T = marginal([1,2,3,4])
        X = marginal([1,2,3,4,5])
        XY = marginal([1,2,3,4,5,6])
        C = marginal([2,3,4])
        CX = marginal([2,3,4,5])
        CXY = marginal([2,3,4,5,6])
        R = marginal([2,4])
        GR = marginal([1,2,4])
        neg = [F() for _ in range(4)]
        for (i,g,r,e,h,x,y),p in pi.items():
            a = (i,g,r,e,h)
            v = a[1:]
            c = a[2:]
            base = GR[g,r,h]/R[r,h]
            both = XY[(*v,x,y)]/CXY[(*c,x,y)]/base
            gp = X[(*v,x)]/CX[(*c,x)]/base
            gm = X[(*v,y)]/CX[(*c,y)]/base
            outer = T[v]/C[c]/base
            sc = CXY[(*c,x,y)]*C[c]/(CX[(*c,x)]*CX[(*c,y)])
            st = XY[(*v,x,y)]*T[v]/(X[(*v,x)]*X[(*v,y)])
            assert gp*gm == both*outer*sc/st
            alpha = F(w[a],weights)/T[v]
            cost = XY[(*v,x,y)]/(T[v]*prob(*a,x)*prob(*a,y))
            assert st*alpha**2 <= cost
            for j,amt in enumerate((1/outer,1/sc,cost,alpha)):
                neg[j] += p*amt
            nex += 1
        assert neg[:3] == [1]*3 and 0 < neg[3] <= 1
        for q in (F(2,3),F(7,8),F(1),F(13,11),F(2)):
            bad = {(*v,x) for (*v,x) in X
                   if X[(*v,x)]/CX[(*v[1:],x)]*R[v[1],v[3]] < q*GR[v[0],v[1],v[3]]}
            fail = sum(p for k,p in X.items() if k in bad)
            bothfail = sum(p for (*v,x,y),p in XY.items() if (*v,x) in bad and (*v,y) in bad)
            second = sum(F(v,weights)*sum(prob(*a,x) for x in range(3)
                            if (*a[1:],x) in bad)**2 for a,v in w.items())
            assert fail**2 <= bothfail == second
            extreme += 1
    # Exchangeable false inference without conditional independence
    for q in (2,7,31,257):
        law = {(g, g if side else -1, -1 if side else g): F(1,2*q)
               for g,side in product(range(q),(True,False))}
        assert sum(p for (g,x,y),p in law.items() if x == -1) == F(1,2)
        assert all(max(x,y) == g and p == law[g,y,x] for (g,x,y),p in law.items())
    return nex,extreme


def four():
    # Conditional density of four separated segments given their rings.
    # Cycle with hidden variables. Enumerate V (query), A (caps), B (rings), G.
    bits = tuple(product(range(2), repeat=4))
    cases = 0
    for seed in range(1,8):
        factors = [[[(2+seed+2*b+j*(g+1)+b*g)**2
                     for g in range(2)] for b in range(2)] for j in range(4)]
        G = {g:0 for g in bits}
        GV, V, rows = {}, {}, {}
        for v,b in product(range(3),bits):
            rows[v,b] = {}
            for g in bits:
                val = (3+v+seed+sum(b)+v*b[0]+b[1]*b[3])**3
                val *= math.prod(factors[j][b[j]][g[j]] for j in range(4))
                GV[g,v] = GV.get((g,v),0)+val
                G[g] += val
                V[v] = V.get(v,0)+val
                rows[v,b][g] = val
        tot = sum(G.values())
        loss = [F(),F()]
        for (v,b), row in rows.items():
            Q = [(1+j+seed, 9+j*j) for j in range(4)]
            for g,n in row.items():
                true = F(n,sum(row.values()))
                den = F(G[g],tot)
                prod = math.prod(F(factors[j][b[j]][u],sum(factors[j][b[j]]))
                                 for j,u in enumerate(g))
                assert prod == true
                pred = math.prod(F(Q[j][u],sum(Q[j])) for j,u in enumerate(g))
                oracle = F(GV[g,v],V[v])
                ratio = F(GV[g,v],G[g])*tot/V[v]
                assert prod/pred == (true/oracle)*ratio*(den/pred)
                loss[0] += F(n,tot)*(oracle/true)
                loss[1] += F(n,tot)*(pred/den)
                cases += 1
        assert loss == [1,1]
    return cases

def geometry():
    # Two coordinates are cyclic. It suffices to test one orbit for the last two.
    incidence = 0
    tested = 0
    for width,rad in product(range(1,6),range(2,10)):
        width *= 2
        b = width+rad+1
        def classify(edge):
            t,x,d = edge
            u, y = t+int(d==0), x+int(d==1)
            if min(t,u) < -rad or max(t,u)>rad or min(x,y)<-b or max(x,y)>b:
                return 'E'
            if t==u==0:
                return 'G' if -width <= x <= width or -width <= y <= width else 'R'
            if abs(t)==rad and u==t or abs(x)==b and x==y:
                return '+' if t+u>0 else '-'
            return 'I'
        def plus(t,x,d):
            return (t+int(d==0),x+int(d==1))
        for t,x in product(range(-rad-1,rad+2),range(-b-1,b+2)):
            for d1 in range(4):
                for d2 in range(d1+1,4):
                    edges = ((t,x,d1),(*plus(t,x,d1),d2),(*plus(t,x,d2),d1),(t,x,d2))
                    labels = {classify(edge) for edge in edges}
                    assert not ({'G','I'} & labels and 'E' in labels)
                    assert not {'+','-'} <= labels
                    for i,j,d in edges:
                        if classify((i,j,d)) in {'+','-'}:
                            assert abs(i+F(d==0,2))>=rad or abs(j+F(d==1,2))>=b
                    incidence += 1
        tested += 1
    return tested,incidence


def rank_test():
    rng = np.random.default_rng(105198)
    tested = 0
    for n,r,c in product((8,19,34),(1,2,4),(1,2,3)):
        assert n>r
        for j in range(8):
            # P is a mixture with a random permutation, both margins are nonuniform
            p = rng.uniform(.02,.08,(n,n))
            p[np.arange(n),rng.permutation(n)] += rng.uniform(.7,3,n)
            p /= p.sum()
            den = np.outer(p.sum(1),p.sum(0))
            thresh = (n+1)/3
            event = p>=thresh*den
            eps = p[~event].sum()
            left = rng.normal(size=(n,2,r))
            right = rng.normal(size=(r,n,3))
            if c == 2:
                left = left+1j*rng.normal(size=left.shape)
            if c == 3:
                left = np.abs(left)
                right = np.abs(right)
            u = np.einsum("ijr,rkm->ijkm",left,right)
            q = (np.abs(u)**2).sum((1,3))
            q /= q.sum()
            assert np.sqrt(p*q).sum() <= math.sqrt(eps)+math.sqrt(r/thresh)+1e-12
            amp = u[:,0,:,1]
            for w in (.1,.5,1,1.3):
                nu = amp*w/np.abs(amp).sum()
                assert np.minimum(np.abs(nu),p).sum() <= eps+math.sqrt(w*r/thresh)+1e-12
                assert np.abs(nu-p).sum() >= 1+w-2*eps-2*math.sqrt(w*r/thresh)-1e-12
                tested += 1
    # The row estimate before averaging, exact signed entries.
    exact = 0
    for n,m,x in product(range(1,25),range(25),range(18)):
        if m>n:
            continue
        big = F(n,10)
        frac = F(m,n)
        p = F(x,17)
        b = frac
        a = F(m,10)
        rowerr = abs(a-p)+abs((big-a)-(1-p))
        assert p <= b+rowerr
        assert min(F(1),big*b)**2 <= big*b
        exact += 1
    return tested,exact


def cuts():
    count = 0
    for n in (12,17,26):
        def dist(x,y):
            return min(abs(x-y),n-abs(x-y))
        G = {0,n//2}
        for face in product(range(n),repeat=3):
            height = tuple(min(4,min(dist(x,y) for y in G)) for x in face)
            use = sum(min(height)<t<=max(height) for t in range(1,5))
            assert use == max(height)-min(height)
            assert use <= max(dist(x,y) for x in face for y in face)
            count += 1
    return count


def rp():
    rng = np.random.default_rng(852198)
    controls, cases, events = 0,0,0
    for n,k in product((2,4,9,17),(2,5,11)):
        for _ in range(12):
            raw = rng.uniform(.2,1,(n,6))**3
            J = raw@raw.T
            # prevent inadvertent assumption of diagonal coupling
            v = rng.uniform(.03,1,(k,n))**4
            v /= np.sqrt(np.sum((v@J)*v,axis=1))[:,None]
            P = (v[:, :, None]*J)*v[:,None,:]
            assert np.max(abs(P.sum((1,2))-1))<2e-14
            w = rng.uniform(.1,1,k)
            w /= w.sum()
            full = (w[:,None,None]*P).sum(0)
            m = full.sum(1)
            b = np.sqrt(m/(J@np.ones(n)))
            for _ in range(300):
                b = np.sqrt(b*m/(J@b))
            assert np.max(abs(b*(J@b)-m))<1e-13
            rhs = np.log(P/full)
            lhs = np.log(P.sum(2)/m)
            assert np.max(v@(J@b)) < 1+1e-13
            assert np.max(abs(((J@b)/(v@J)*P.sum(2)).sum(1)-v@(J@b)))<2e-14
            cases += 1
            for j in range(7):
                z0 = (1+j)/8
                t = .12*(j+1)
                mask = (np.log(v/b)<t/2-z0)
                single = (P.sum(2)*mask).sum(1)
                double = (P*(mask[:,None,:]&mask[:,:,None])).sum((1,2))
                assert np.max(single**2-double)<2e-13
                assert (w[:,None]*P.sum(2)*(lhs<t/2-2*z0)).sum() <= (
                    np.sqrt((w[:,None,None]*P*(rhs<t)).sum()+np.exp(-z0))+np.exp(-z0)+1e-13)
                events += 1
    # Strictly positive symmetric star. One endpoint almost always a common hub.
    for k in (4,16,64,128):
        n=k+1
        j=np.full((n,n),1e-8)
        j[0,1:]=1
        j[1:,0]=1
        assert np.linalg.eigvalsh(j)[0] < -.9
        v=np.full((k,n),1e-8)
        v[:,0]=1
        v[:,1:] += np.eye(k)
        M = v[:,:,None]*v[:,None,:]*j
        M /= M.sum((1,2))[:,None,None]
        assert np.max(M[:,0,0])<1e-7
        assert np.max(abs(M[:,0,:].sum(1)-.5))<1e-6
        assert np.min(M[np.arange(k),0,np.arange(k)+1])>.49999
        assert np.max(abs(M[:,0,:].sum(1)/M.mean(0)[0].sum()-1))<1e-12
        controls += 1
    return cases,events,controls


if __name__ == '__main__':
    print('CL34-38',rp())
    print('CL7 CL8',four(),'CL26 CL32',disintegration())
    print('CL4 CL7',geometry(),'CL18 CL21 CL23',rank_test(),'CL25',cuts())
    if '--lean' in sys.argv:
        lean()
    print('CL OK')
