"""HLF finite checks only. Run with python3 -IB. No production sampler."""
from fractions import Fraction as F
from itertools import product
from math import log
from pathlib import Path
import os
import re
import subprocess
import sys

import numpy as np
from scipy.optimize import linprog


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
    out = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                          '-DwarningAsError=true', str(path)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, env=env)
    print(out.stdout, end='')
    out.check_returncode()
    names = re.findall(r"'HalfLink248\.(\w+)' depends on axioms: \[([^\]]+)\]", out.stdout)
    names.extend((name, '') for name in re.findall(
        r"'HalfLink248\.(\w+)' does not depend on any axioms", out.stdout))
    wanted = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert len(names) == len(wanted) == 67 and sorted(n for n, _ in names) == sorted(wanted)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in names)
    print("Lean declarations:", len(wanted))


def geometry():
    # One time circle has 2*h slots. A cut is placed at a slot midpoint.
    total = split = 0
    for h in range(3, 9):
        for mask in range(1, 1 << (2*h)):
            if mask.bit_count() >= h:
                continue
            total += 1
            occupied = [i for i in range(2*h) if mask >> i & 1]
            good = [i for i in range(h) if i not in occupied and i+h not in occupied]
            assert good
            half = [[i for i in occupied if (i-c) % (2*h) < h]
                    for c in [good[0], good[0]+h]]
            if not all(half):
                continue
            split += 1
            rel = [sorted((i-c) % (2*h) for i in group)
                   for group, c in zip(half, [good[0], good[0]+h])]
            u, v = [group[-1]-group[0]+1 for group in rel]
            assert 0 < u < h and 0 < v < h
            gap = h+rel[1][0]-rel[0][-1]-1
            left = 2*h-u-v
            assert 0 < gap < left
            # Transfer all but 1/2 slot. Filling the residual joins two blocks.
            assert F(1,2)+len(occupied) < h
            for twice in {1, 2*gap, left, 2*left-1}:
                # Work in units of a half slot for s, then smaller units for cuts.
                lo, hi = max(2*u, 2*u+twice+2*v-2*h), min(2*u+twice, 2*h)
                assert lo < hi
                r4 = lo+hi
                for shift8 in (-1, 0, 1):
                    # Positions in sixteenths of a slot. The axis moves at half speed.
                    a = r4*4+shift8
                    U = [0,16*u]
                    V = [16*u+8*twice+2*shift8,16*(u+v)+8*twice+2*shift8]
                    assert a-16*h < U[0] <= U[1] < a < V[0] <= V[1] < a+16*h
                    first = [2*a-x for x in V]
                    second = [2*a-x for x in U]
                    assert a-16*h < min(first) <= max(first) < a
                    assert a < min(second) <= max(second) < a+16*h
                    if shift8 == 0:
                        continue
                    # The relative orientations stay fixed within each insertion.
                    assert first[0] == 8*r4-16*u-8*twice
                    assert second[1]-2*shift8 == 8*r4-16*u
    return total, split


def transfer(rng):
    checks = 0
    for n in (3, 4, 6, 8):
        for _ in range(6):
            m = rng.normal(size=(n,n))
            m = m*m + np.eye(n)
            s = m @ m.T + np.eye(n)
            w, q = np.linalg.eigh(s)
            w /= w[-1]
            def heat(z):
                return (q * np.exp(z*np.log(w))) @ q.T
            # Here one physical unit has four lattice steps.
            z4 = sum(w**16)
            for a, b in ((1,7),(2,3),(5,6),(7,7),(3,2)):
                x = heat(a)*rng.uniform(-1,1,size=(n,n))
                y = heat(b)*rng.uniform(-1,1,size=(n,n))
                for _ in range(10):
                    u = rng.uniform(0, 8-a)
                    v = rng.uniform(0, 8-b)
                    t = rng.uniform(-7, 7)
                    X = heat(u) @ x @ heat(8-a-u)
                    Y = heat(v) @ y @ heat(8-b-v)
                    for T in (X,Y):
                        assert np.linalg.norm(T)**2 <= z4+2e-11
                    direct = np.trace(x @ heat(8-a-u+v+1j*t) @ y @ heat(8-b-v+u-1j*t))
                    padded = np.trace(X @ heat(1j*t) @ Y @ heat(-1j*t))
                    assert abs(direct-padded) < 2e-11
                    assert abs(direct) <= z4+2e-11
                    checks += 1
    return checks


def orbits():
    count = 0
    for r in (1,2,3,4,5):
        # One fixed involution per r. Simultaneously relabeling components is harmless.
        sig = [r-i-1 for i in range(r)]
        for x in product(range(7),repeat=r):
            z = [F(t,6) for t in x]
            sq = sum(t*t for t in z)
            mix = sum(z[i]*z[j] for i,j in enumerate(sig))
            gaps = [abs(z[i]-z[j]) for i,j in enumerate(sig) if i < j]
            assert sq-mix == sum(g*g for g in gaps)
            reg = sum(z)
            assert (reg-sum(gaps))**2 <= r*mix
            assert reg*reg <= r*(mix+sum((g*g for g in gaps),F(0))/2)
            count += 1
    return count


class Mass:
    """Rational marginals on a finite table, keyed by arbitrary named variables."""
    def __init__(self, names, rows):
        self.names = names
        self.rows = rows
        self.total = sum(rows.values())
        self.cache = {}

    def proj(self, names, row):
        return tuple(row[self.names.index(a)] for a in names)

    def marg(self, names):
        if names not in self.cache:
            out = {}
            for row, w in self.rows.items():
                key = self.proj(names, row)
                out[key] = out.get(key, 0)+w
            self.cache[names] = out
        return self.cache[names]

    def cond(self, obs):
        num, den = self.marg('a'+obs), self.marg(obs)
        return {k:v/den[k[1:]] for k,v in num.items()}


def laws(rng):
    # a=A, r=bottom remainder, b=B, h=positive cap, c=cropped walls,
    # x and y=two different completions. Order is chosen for marginal checks.
    names = "arbhcxy"
    raw = {k:int(rng.integers(1,50)) for k in product((0,1),repeat=len(names))}
    cut = Mass(names, {k:F(5*w,7*sum(raw.values())) for k,w in raw.items()})
    sources = {}
    for i in 'xy':
        keys = "arbhc"+i
        proj = cut.marg(keys)
        noise = {k:int(rng.integers(1,70)) for k in proj}
        s = sum(noise.values())
        rows = {k:v+F(2*noise[k],7*s) for k,v in proj.items()}
        sources[i] = Mass(keys,rows)
        assert sources[i].total == 1
    return cut,sources


def gains(tab, sources):
    # Compute actual source posteriors and recompute all projected posteriors.
    out = {}
    for h,obs in enumerate(('rc','rbhc')):
        shared = obs+'xy'
        common = tab.cond(shared)
        for i in 'xy':
            own = obs+i
            p = sources[i].cond(own)
            keep = tab.cond(own)
            for row in tab.rows:
                key = tab.proj('a'+own,row)
                p0, p1, p2 = p[key],keep[key],common[tab.proj('a'+shared,row)]
                ef = p2/p0
                info = p2/p1
                delta = p1/p0
                assert ef == info*delta
                out[row,i,h] = (ef,info,delta,p0)
            assert sum(tab.rows[r]/out[r,i,h][0] for r in tab.rows) == tab.total
            assert sum(tab.rows[r]/out[r,i,h][1] for r in tab.rows) == tab.total
            # Positive tail of the thinning ratio, checked at all attainable levels.
            mass = F(0)
            for row in sorted(tab.rows,key=lambda k:-out[k,i,h][2]):
                mass += tab.rows[row]
                assert mass*out[row,i,h][2] <= 1
    return out


def capacity(tab,source,i,h):
    obs = ('rc','rbhc')[h]
    shared = obs+'xy'
    cond = source.cond(obs+i)
    need = {}
    names = 'a'+shared
    for row,mass in tab.marg(names).items():
        key = tuple(row[names.index(a)] for a in 'a'+obs+i)
        need[row[1:]] = max(need.get(row[1:],0),mass/cond[key])
    return sum(need.values())


def relay(rng):
    tab,sources = laws(rng)
    g = gains(tab,sources)
    ratios = {}
    moment1 = moment0 = F(0)
    for row,mass in tab.rows.items():
        def a(i,h):
            return g[row,i,h]
        high = a('y',1)[3]/a('x',1)[3]
        low = a('x',0)[3]/a('y',0)[3]
        moment1 += mass*high
        moment0 += mass*low
        ratios[row] = high*low
        assert high*low == a('x',1)[0]*a('y',0)[0]/(a('x',0)[0]*a('y',1)[0])
    tx = capacity(tab,sources['x'],'x',1)
    ty = capacity(tab,sources['y'],'y',0)
    assert moment1 <= tx and moment0 <= ty
    bad = F(0)
    for row in sorted(tab.rows,key=lambda k:-ratios[k]):
        bad += tab.rows[row]
        assert bad*bad*ratios[row] <= tx*ty
    for v in (F(1),F(9,8),F(3,2),F(2),F(4),F(8)):
        event = sum(t for row,t in tab.rows.items() if ratios[row] >
                    g[row,'x',1][1]*g[row,'y',0][1]*v**4)
        assert event <= 4/v
        deficits = 0
        keep = dict.fromkeys(tab.rows,F(1))
        for i,h in [('x',1),('y',0)]:
            loss = 0
            for row,w in tab.rows.items():
                cut = min(F(1),v/g[row,i,h][0])
                keep[row] = min(keep[row],cut)
                loss += w*(1-cut)
            for mult in (F(2),F(3),F(5),F(8)):
                tail = sum(w for row,w in tab.rows.items() if g[row,i,h][0] > v*mult)
                assert tail-tab.total/mult <= loss
            deficits += loss
        clipped = Mass(tab.names,{row:w*keep[row] for row,w in tab.rows.items()})
        assert clipped.total >= tab.total-deficits
        assert capacity(clipped,sources['x'],'x',1) <= v
        assert capacity(clipped,sources['y'],'y',0) <= v
    return len(tab.rows)


def linear_program():
    # Source 1 has uniform A,T and a trivial E1. Source 2 additionally
    # reports E2=A+T with replacement noise. Both visible margins coincide.
    count = 0
    for n in (2,3,4,5):
        words = list(product(range(n), repeat=3))
        nvar = len(words)+n*n+n
        for eps in (F(1,17),F(2,7),F(1,2)):
            truth = [F(1,n**3)*(eps+n*(1-eps)*int((a+t)%n == e))
                     for a,t,e in words]
            for s in (F(1),F(5,4),F(3,2),F(2),F(n)):
                # Symmetric exact primal and dual values by summing the matched cells.
                q = [min(w,s/n**3) for w in truth]
                val = min(F(1),(s+(n-1)*eps)/n)
                assert sum(q) == val
                assert max(sum(w for w,(a,t,e) in zip(q,words) if a==a0 and e==e0)
                           for a0,e0 in product(range(n),repeat=2)) <= F(1,n*n)
                assert val <= 1
                rows = []
                rhs = []
                for i,(a,t,e) in enumerate(words):
                    r = np.zeros(nvar)
                    r[i] = 1
                    r[len(words)+t*n+e] = -1/n
                    rows.append(r)
                    rhs.append(0.)
                for a0,e0 in product(range(n),repeat=2):
                    r = np.zeros(nvar)
                    for i,(a,t,e) in enumerate(words):
                        if a==a0 and e==e0:
                            r[i] = 1
                    r[len(words)+n*n+e0] = -1/n
                    rows.append(r)
                    rhs.append(0.)
                for start,end in [(len(words),len(words)+n*n),(len(words)+n*n,nvar)]:
                    r = np.zeros(nvar)
                    r[start:end] = 1
                    rows.append(r)
                    rhs.append(float(s))
                obj = np.zeros(nvar)
                obj[:len(words)] = -1
                opt = linprog(obj,A_ub=np.array(rows),b_ub=np.array(rhs),
                              bounds=[(0,float(w)) for w in truth]+[(0,None)]*(n*n+n),
                              method='highs')
                assert opt.success and abs(opt.fun+float(val)) < 3e-9
                count += 1
    return count


def countertable():
    # Full integer reconstruction for p=2, before applying the closed formulas.
    # A common denominator is suppressed separately at each stage.
    p = 2
    n = p*p
    D = p**8
    def noise(m,i,j):
        return 1+(D-1)*m*int(i==j)
    def plus(i,j):
        return p*((i//p+j//p)%p)+(i+j)%p
    def minus(i,j):
        return p*((i//p-j//p)%p)+(i-j)%p
    pads = list(product(range(n),repeat=4))
    labels = [[sum(noise(3,0,i)*noise(3,d,(i+r)%3) for i in range(3))
               for r in range(3)] for d in range(3)]
    # Each entry below integrates all K, all J and both report errors.
    hist = {}
    for r,a,h,l in product(range(3),range(p),range(n),range(n)):
        def slope_err(x,k):
            return noise(p,0,(x%p-k-a*(x//p))%p)
        if r==0:
            hist[r,a,h,l] = int(h==l)*p*(p*D)*sum(slope_err(h,k) for k in range(p))
        else:
            hist[r,a,h,l] = sum(slope_err(h,k)*slope_err(l,k) for k in range(p))
    for r,a in product(range(3),range(p)):
        assert sum(hist[r,a,h,l] for h,l in product(range(n),repeat=2)) == p**3*(p*D)**2
    chan = np.array([[noise(n,i,j) for i in range(n)] for j in range(n)],dtype=np.int64)
    matrices = {}
    for r,h,l in product(range(3),range(n),range(n)):
        raw = np.zeros((n,n,n,n),dtype=np.int64)
        for vec in product(range(n),repeat=3):
            # Each fixed r compares i=0 with j=r. Identical indices only have h=l.
            raw[vec[0],plus(vec[-1],h),vec[r],plus(vec[r-1],l)] += 1
        for _ in range(4):
            raw = np.tensordot(raw,chan,axes=(0,0))
        assert raw.sum() == n**3*(n*D)**4
        matrices[r,h,l] = raw.reshape(-1).astype(object)
    prob = np.zeros((3,p,n,n,len(pads)),dtype=object)
    for d,a,h,l in product(range(3),range(p),range(n),range(n)):
        for r in range(3):
            prob[d,a,h,l] += labels[d][r]*hist[r,a,h,l]*matrices[r,h,l]
    assert prob.min() > 0
    assert np.array_equal(prob[1].sum(axis=3),prob[2].sum(axis=3))
    assert np.array_equal(prob[:,0].sum(axis=(1,2)),prob[:,1].sum(axis=(1,2)))
    # Flip the two halves, test exact equality including all masks.
    swap = [pads.index((y,z,w,x)) for w,x,y,z in pads]
    for d in range(3):
        assert np.array_equal(prob[d],np.take(prob[-d].swapaxes(1,2),swap,axis=3))
    # Verify A independent of the walls given both caps, point by point.
    caps = prob.sum(axis=(0,4))
    for a,h,l in product(range(p),range(n),range(n)):
        assert np.array_equal(prob[:,a,h,l]*caps[:,h,l].sum(),
                              prob[:,:,h,l].sum(axis=1)*caps[a,h,l])
    # HLF24. Use only the upper cap, compare unnormalized conditional distributions.
    marg = prob.sum(axis=3)
    def chi(i,j):
        return D**2 - (D-1)**2 + n*(D-1)**2*int(i==j)
    def psi(a,h,r):
        yes = ((h%p-r%p)-a*(h//p-r//p))%p==0
        return D**4-(D-1)**4+p*(D-1)**4*int(yes)
    checks = 0
    for d,h,i in product(range(3),range(n),range(len(pads))):
        w,x,y,z = pads[i]
        rp,rm = minus(z,w),minus(x,y)
        u = labels[d][2]*chi(h,rm)*D**2+labels[d][0]*chi(w,y)*chi(x,z)
        v = [labels[d][1]*psi(a,h,rp)+u for a in range(p)]
        total = marg[d,:,h,i].sum()
        for a in range(p):
            assert marg[d,a,h,i]*sum(v) == v[a]*total
            checks += 1
    # No edge of either missing half may be inferred from its remaining additive shares.
    # With a group of order 3*4*4, each pair of observed shares has one completion.
    cover = 3*n*n
    def make_share(a,b):
        return ((a//16+b//16)%3)*16+plus((a//4)%4,(b//4)%4)*4+plus(a%4,b%4)
    assert all(len({make_share(a,b) for b in range(cover)})==cover for a in range(cover))
    return prob.size, checks


def slope_checks():
    # Exact envelope on the event when all labels and masks are correct.
    for p in (3,5,7,13,61,257,65537):
        eps = F(1,p**8)
        eta = 1-(1-eps)**2
        zeta = 1-(1-eps)**4
        right = 1-2*eta/3
        wrong = eta/3
        peak = eta + (1-eta)*p**2
        u_max = wrong*(peak+peak**2)
        pos = (right*(zeta+p*(1-zeta))+u_max)/(right+u_max)
        low = wrong*p/(right*peak)
        assert pos > p-1 and low < F(1,p**6)
    return 7



def swap_case(rng):
    # Same matched wall crop, two possible completions.
    # y is the pair of separating rows, e an exterior private coordinate.
    interior = list(product(range(2),repeat=4))  # A, remainder, auxiliary, cap.
    ys,ext = range(3),range(2)
    w = {k:int(rng.integers(1,23)) for k in product(ys,interior)}
    outside = {k:int(rng.integers(1,37)) for k in product(range(2),ys,ext)}
    inside = {y:sum(w[y,row] for row in interior) for y in ys}
    bridge = {(i,y):sum(outside[i,y,e] for e in ext) for i,y in product(range(2),ys)}
    Z = [sum(inside[y]*bridge[i,y] for y in ys) for i in range(2)]
    law = {(i,y,row,e):F(w[y,row]*outside[i,y,e],Z[i])
           for i,y,row,e in product(range(2),ys,interior,ext)}
    cond = {}
    k = {}
    for i in range(2):
        local = Mass('arbh',{row:sum(law[i,y,row,e] for y,e in product(ys,ext))
                             for row in interior})
        assert local.total == 1
        cond[i,0] = local.cond('r')
        cond[i,1] = local.cond('rbh')
        k[i] = {y:sum(law[i,y,row,e] for row,e in product(interior,ext)) for y in ys}
    # In the second copy integrate out only its interior after conditioning.
    terms = []
    for row in interior:
        den = [cond[i,0][row[:2]] for i in range(2)]
        num = [cond[i,1][row] for i in range(2)]
        lik = [num[i]/den[i] for i in range(2)]
        for y,z,e,f in product(ys,ys,ext,ext):
            mass = law[0,y,row,e]*F(inside[z]*outside[1,z,f],Z[1])
            # A bijection of the two unobserved sites, depending on the retained rows.
            g = (e+z)%2
            h = (f+y)%2
            raw = F(outside[1,y,g]*outside[0,z,h],outside[0,y,e]*outside[1,z,f])
            projected = F(bridge[1,y]*bridge[0,z],bridge[0,y]*bridge[1,z])
            assert projected == k[1][y]*k[0][z]/(k[0][y]*k[1][z])
            terms.append((mass,raw,projected,num[1]/num[0],den[0]/den[1],
                          lik[0],lik[1],y,z))
    assert sum(r[0] for r in terms) == 1
    for y,z in product(ys,ys):
        keep = [r for r in terms if r[7:]==(y,z)]
        assert sum(r[0]*(r[1]-r[2]) for r in keep) == 0
    assert sum(r[0]*r[3] for r in terms) == 1
    for route in (1,2):
        assert sum(r[0]*r[route] for r in terms)==1
        assert sum(r[0]*r[route]*r[4] for r in terms)==1
        for s in (F(1),F(2),F(3),F(5)):
            # HLF27 via pointwise square multiplication and both normalized factors.
            clip = [min(F(1),s*r[route]) for r in terms]
            for r,c in zip(terms,clip):
                assert (r[6]/r[5])*c*c <= s*r[3]*(r[route]*r[4])
            for b,v in ((F(3,4),F(2)),(F(1),F(4)),(F(3,2),F(5))):
                tail = sum(r[0] for r in terms if r[5]<=b and s*r[route]>=1)
                ref = sum(r[0]*r[route] for r in terms if r[6] <= b*s*v*v)
                accepted = sum(r[0]*c for r,c in zip(terms,clip) if r[5]<=b)
                assert tail <= accepted <= s*ref+1/v
    for s in (F(1),F(4,3),F(2),F(5)):
        hraw,hpair = [sum(r[0]*min(F(1),s*r[j]) for r in terms) for j in (1,2)]
        hp = sum(min(k[0][y]*k[1][z],s*k[1][y]*k[0][z]) for y,z in product(ys,ys))
        assert hraw <= hpair == hp <= 1
        assert hp <= min(sum(min(k[i][y],s*k[1-i][y]) for y in ys) for i in (0,1))
        # One-row truncation and conditional dominance, both without using the bottom.
        loss = sum(max(F(0),k[0][y]-s*k[1][y]) for y in ys)
        retained = [min(k[0][y],s*k[1][y]) for y in ys]
        assert sum(retained)==1-loss
        full = Mass('arbh',{row:sum(retained[y]*F(w[y,row],inside[y]) for y in ys)
                           for row in interior})
        for row,val in full.rows.items():
            assert val <= sum(law[0,y,row,e] for y,e in product(ys,ext))
            assert val <= s*sum(law[1,y,row,e] for y,e in product(ys,ext))
    # HLF48--51. Three distinct choices made before the row is read.
    menus = [k[0],k[1]]+[{y:F(1+30*int(j==y),33) for y in ys} for j in (0,1)]
    rates = []
    for weights in menus:
        m = Mass('arbh',{row:sum(weights[y]*F(w[y,row],inside[y]) for y in ys)
                         for row in interior})
        num,den = m.cond('rbh'),m.cond('r')
        rates.append({row:num[row]/den[row[:2]] for row in interior})
    def hit(i,b,clip):
        return sum(menus[i][y]*F(w[y,row],inside[y])*clip[y]
                   for y,row in product(ys,interior) if rates[i][row]<=b)
    unit = {y:F(1) for y in ys}
    for t,b,v in product((F(1),F(3,2),F(2)),(F(3,4),F(1),F(3,2)),(F(3),F(11))):
        s = t*t
        cap = {y:s*max(q[y] for q in menus[1:]) for y in ys}
        exc = {y:int(k[0][y]<=cap[y]) for y in ys}
        bound = F(0)
        for i in (1,2,3):
            clip = {y:min(1,s*menus[i][y]/k[0][y]) for y in ys}
            cost = s*hit(i,b*v*v,unit)+t/v
            assert hit(0,b,clip) <= cost
            assert sum(menus[i][y]*(1-exc[y]) for y in ys) <= 1/s
            bound += cost
        assert hit(0,b,exc) <= bound
        matched = sum(k[0][y]*(1-exc[y]) for y in ys)
        assert hit(0,b,unit)-bound <= matched
        mixture = {y:sum(i*menus[i][y] for i in (1,2,3))/6 for y in ys}
        kl = sum(k[0][y]*log(k[0][y]/mixture[y]) for y in ys)
        assert kl + 1e-12 >= matched*log(s)-log(2)
    return len(terms)


def transport_test(rng):
    # A complete reference wall R carries two disjoint sectors {0,1} and {2,3}.
    # Each physical wall type has a visible crop c and a private value j.
    walls = list(product(range(2),repeat=2))
    pairs = [(i,j) for i in range(4) for j in range(4) if walls[i][0]==walls[j][0]]
    def optimum(a,b,score):
        A = np.zeros((8,len(pairs)))
        v = np.zeros(len(pairs))
        for k,(i,j) in enumerate(pairs):
            A[i,k] = 1
            A[j+4,k] = 1
            v[k] = -score[i,j]
        res = linprog(v,A_ub=A,b_ub=np.r_[a,b],method="highs")
        assert res.success
        return -res.fun
    def trial(a,b,score):
        return sum(optimum(x,y,score) for x,y in zip(a,b))
    def prob(k):
        raw = rng.integers(1,100,size=k)
        return raw/raw.sum()
    for _ in range(24):
        laws = [prob(4),prob(4)]
        ref = np.zeros((2,4))
        ref[0,:2],ref[1,2:] = prob(2),prob(2)
        a = ref.T @ np.array(laws)/2
        b = ref.T @ np.array(laws[::-1])/2
        Y = [prob(5) for _ in range(4)]
        score = np.zeros((4,4))
        s = rng.uniform(1,5)
        for i,j in pairs:
            cross = np.outer(Y[i],Y[j])
            score[i,j] = np.minimum(cross,s*cross.T).sum()
        mixed = trial(a,b,score)
        assert abs(mixed-optimum(*laws,score)) < 3e-9
        va = a*.97+prob((4,4))*.03
        vb = b*.94+prob((4,4))*.06
        pert = trial(va,vb,score)
        assert abs(mixed-pert) <= (abs(va-a).sum()+abs(vb-b).sum())/2+3e-9
        # Forgetting the reference permits the identity coupling.
        assert abs(optimum(a.sum(axis=0),b.sum(axis=0),score)-1)<3e-9
    return 24


def fixed_circle(rng):
    # X and Y have a common denominator. l = deficit plus threshold error.
    scalar = marked = 0
    for u,v in ((1,1),(5,4),(4,3),(2,1),(3,1),(5,1),(7,2)):
        for X in range(32):
            for Y in range(X+1):
                assert v*u*(X+Y)**2-(u+v)**2*X*Y == (u*X-v*Y)*(v*X-u*Y)
                for l in range(32):
                    z = max(0,min(v*(X+Y-l),(u+v)*Y))
                    assert u*z*z <= v*(u+v)**2*X*Y
                    scalar += 1
    # Fold a genuine pair of independent Bernoulli half-fields over each
    # reference value. Reflection exchanges the two hit rates and the marks.
    def unit():
        return F(int(rng.integers(0,101)),100)
    for s,eta in product((F(1),F(4,3),F(2),F(5)),(F(0),F(1,110),F(1,6))):
        for _ in range(36):
            weighted = deficit = low = ref = joint = F(0)
            for _ in range(6):
                p,d,h,g,X,Y = (unit() for _ in range(6))
                x = min(X,d+eta+s*Y)
                y = min(Y,d+eta+s*X)
                # Put a continuous range of possible lower-threshold rates
                # inside both conditional rectangles.
                x *= (3+unit())/4
                y *= (3+unit())/4
                assert x <= X and y <= Y and x <= d+eta+s*Y and y <= d+eta+s*X
                weighted += p*(h+g)
                deficit += p*d*(h+g)
                low += p*(h*x+g*y)
                ref += 2*p*abs(h-g)
                joint += p*(h+g)*X*Y
            rem = max(0,2*low-deficit-weighted*eta-ref)
            assert s*rem**2 <= (s+1)**2*weighted*joint
            marked += 1
    return scalar,marked


if __name__ == '__main__':
    rng = np.random.default_rng(248257)
    print("HLF3-7 layouts / two nonempty halves",geometry())
    print("HLF7-8 analytic trace cases",transfer(rng))
    print("HLF5,19 orbit cases",orbits())
    print("HLF9-17 exact atoms",sum(relay(rng) for _ in range(32)))
    print("HLF21 exact optima vs linear programs",linear_program())
    print("HLF23-24 observed positive atoms / posterior identities",countertable())
    print("HLF25 prime sizes",slope_checks())
    print("HLF26-36 conditional exchange atoms",sum(swap_case(rng) for _ in range(10)))
    print("HLF48-51 three-alternative checks",10*3*3*2)
    print("HLF38-40 reference-wall programs",transport_test(rng))
    print("HLF43-47 scalar bounds / marked folds",fixed_circle(rng))
    if '--lean' in sys.argv:
        lean()

