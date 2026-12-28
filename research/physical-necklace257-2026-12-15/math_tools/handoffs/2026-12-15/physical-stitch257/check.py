"""Finite checks of SIH. No gauge ensemble or production paths are sampled."""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, prod
from pathlib import Path
from random import Random
import os
import re
import subprocess
import sys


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
    results = re.findall(r"'Stitch257\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Stitch257\.(\w+)' does not depend on any axioms", proc.stdout))
    assert results and sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('SIH lean', len(results))



def reflected():
    """Two copies in a finite two-half model with a hidden shared wall.
    T = sum_w K_w tensor K_w is also used on the complement.
    The hidden wall is summed separately for each full copy.
    """
    g = Random(25700)
    models = records = walltests = cycles = 0
    for dim in (2, 3, 4):
        A = list(product(range(dim), repeat=2))
        pair = list(product(A, repeat=2))
        def sw(i,j):
            return (i[0],j[1]), (j[0],i[1])
        for repeat in range(16):
            # Each K is a positive Gram matrix. The temporal kernel is
            # normalized by a common bound on its largest row sum.
            walls = range(2 + repeat%3)
            K = []
            for _ in walls:
                L = [[g.randrange(1,9) for j in range(dim)] for i in range(dim)]
                K.append({(a,b):sum(x*y for x,y in zip(L[a],L[b])) for a,b in A})
            T = {(i,j):sum(k[i]*k[j] for k in K) for i,j in pair}
            q2 = max(sum(T[(a,b),(c,d)] for b,d in A) for a,c in A)
            q2 = (1 + isqrt(q2))**2
            z0 = sum(t*t for t in T.values())
            Z = F(z0,q2*q2)
            H = F(max(T.values())*q2*dim**2,z0)
            C2 = Z*H*H
            assert sum(T.values()) <= q2*dim**2
            pw = S = mass = test = m4 = clip = overlap = 0
            tails = [0]*5
            for w,k in enumerate(K):
                h = {i:sum(k[j]*T[i,j] for j in A) for i in A}
                p = sum(k[i]*h[i] for i in A)
                wall = F(p,z0)
                pw += wall
                marginal = {i:F(k[i]*h[i],p) for i in A}
                assert sum(marginal.values()) == 1
                s = sum(F(k[i]*k[j],T[i,j]) for i,j in pair)*F(z0**2,p*q2**2*dim**4)
                S += wall*s
                # A general nonseparable test on two right halves.
                f = {(i,j):g.randrange(17) for i,j in pair}
                l0 = sum(k[i]*k[j]*f[i,j] for i,j in pair)
                atom = den = fourth = viaG = 0
                x = {a:sum(marginal[a,b] for b in range(dim)) for a in range(dim)}
                y = {b:sum(marginal[a,b] for a in range(dim)) for b in range(dim)}
                for i,j in pair:
                    u,v = sw(i,j)
                    P = marginal[i]*marginal[j]
                    Pstar = marginal[u]*marginal[v]
                    R = F(k[u]*k[v],k[i]*k[j])
                    G = F(h[u]*h[v],h[i]*h[j])
                    assert P*R*G == Pstar
                    assert P*R == Pstar/G
                    clip += wall*P*min(1,R)
                    overlap += wall*min(P,Pstar)
                    den += P*G
                    atom += P*R*f[u,v]
                    viaG += P*G*f[i,j]
                    fourth += P*f[i,j]**4
                    records += 1
                assert viaG == atom
                # Jensen conditioned on both full walls. Each u indexes
                # the complementary half of the temporal circle.
                jensen = 0
                for u,v in product(walls,repeat=2):
                    inner = sum(k[i]*K[u][i] for i in A)
                    outer = sum(k[i]*K[v][i] for i in A)
                    top = sum(k[i]*k[j]*K[u][ii]*K[v][jj]*f[i,j]
                              for i,j in pair for ii,jj in (sw(i,j),))
                    jensen += F(top**2,p**2)
                    assert inner*outer > 0
                    walltests += 1
                assert atom**2 <= jensen <= F(max(T.values())*l0,p)**2
                assert atom**4 <= H**4*s**2*fourth
                assert den <= F(max(T.values())*sum(k.values())**2,p)
                test += wall*atom
                m4 += wall*fourth
                mass += wall*den
                for t in range(1,6):
                    tails[t-1] += wall*sum(marginal[i] for i in A
                                          if marginal[i] <= t*x[i[0]]*y[i[1]])
                    cycles += 1
            assert S == Z and pw == 1
            assert mass <= H
            assert test**4 <= C2**2*m4
            assert overlap**2 <= clip*(1+H)
            assert max(0,clip-overlap)**4 <= C2**2*overlap
            for t,low in enumerate(tails,1):
                assert low**4 <= t**2 * overlap
                assert max(0,clip-low)**4*t <= C2**2
            models += 1
    return models, records, walltests, cycles


def subsegments():
    """Enumerate ordered paths and aggregate report fibers before swapping.
    The exterior factor h(a,b) is arbitrary, not generally separable.
    """
    g = Random(25701)
    count = variants = strict = 0
    for dim,steps in [(2,2),(2,3),(2,4),(2,5),(3,2)]:
        states = range(dim)
        seq = list(product(states,repeat=steps+1))
        for _ in range(3):
            K = [{e:g.randrange(1,15) for e in product(states,repeat=2)}
                 for i in range(steps)]
            weights = {p:prod(k[a,b] for k,a,b in zip(K,p,p[1:])) for p in seq}
            h = {e:g.randrange(1,20) for e in product(states,repeat=2)}
            Z = sum(h[p[0],p[-1]]*weights[p] for p in seq)**2
            mass = sum(weights[p]*weights[q]*h[p[0],q[-1]]*h[q[0],p[-1]]
                       for p,q in product(seq,repeat=2))
            for a,b in combinations(range(steps+1),2):
                earlier = None
                for report in range(3):
                    obs = {}
                    for p,q in product(seq,repeat=2):
                        middle = (p[a+1:b],q[a+1:b])
                        if report == 0:
                            key = ()
                        elif report == 1:
                            key = tuple(tuple(sorted(x)) for x in zip(*middle))
                        else:
                            key = middle
                        y = p[:a+1],q[:a+1],key,p[b:],q[b:]
                        obs[y] = obs.get(y,0)+weights[p]*weights[q]
                    original = total = switched = clipped = over = 0
                    for (p,q,o,l,r),z in obs.items():
                        t = obs[p,q,o,r,l]
                        u = h[p[0],l[-1]]*h[q[0],r[-1]]
                        v = h[p[0],r[-1]]*h[q[0],l[-1]]
                        R,G = F(t,z),F(v,u)
                        assert z*u*R == t*v/G
                        assert z*u*R*G == t*v
                        original += z*u
                        switched += z*v
                        total += t*u
                        clipped += min(z,t)*u
                        over += min(z*u,t*v)
                        count += 1
                    assert original == Z and switched == total == mass
                    assert over**2 <= clipped*(Z+mass)
                    if earlier is not None:
                        assert clipped <= earlier
                        strict += int(clipped < earlier)
                    earlier = clipped
                    variants += 1
    assert strict
    return variants, count, strict


def information():
    """Two cuts with a true prefix and suffix. Test SIH11b,c before
    replacing the exterior factor by the thermal norm bound."""
    rng = Random(25704)
    values = tuple(product(range(2),repeat=4))
    tests = nonempty = 0
    for _ in range(48):
        def table():
            return {e:rng.randrange(1,18) for e in product(range(2),repeat=2)}
        L,K,D,h = table(),table(),table(),table()
        W = {(a,x,y,b):L[a,x]*K[x,y]*D[y,b]*h[a,b] for a,x,y,b in values}
        Z = sum(W.values())
        left = lambda a,x: sum(v for (c,i,j,d),v in W.items() if (c,i)==(a,x))
        right = lambda y,b: sum(v for (c,i,j,d),v in W.items() if (j,d)==(y,b))
        px = {x:sum(v for (a,i,j,b),v in W.items() if i==x) for x in range(2)}
        py = {y:sum(v for (a,i,j,b),v in W.items() if j==y) for y in range(2)}
        Y = tuple(product(range(2),repeat=2))
        m = {u:sum(v for (a,i,j,b),v in W.items() if (i,j)==u) for u in Y}
        small = {u:F(m[u]*Z,px[u[0]]*py[u[1]]) for u in Y}
        big = {u:F(W[u]*Z,left(*u[:2])*right(*u[2:])) for u in values}
        assert sum(W[u]*small[u[1:3]]/big[u] for u in values)==Z
        H = moment2 = 0
        pairs = {}
        for u,v in product(values,repeat=2):
            a,x,y,b=u
            e,i,j,f=v
            r = F(K[x,j]*K[i,y],K[x,y]*K[i,j])
            G = F(h[a,f]*h[e,b],h[a,b]*h[e,f])
            p = F(W[u]*W[v],Z**2)
            swap1 = (a,x,j,f)
            swap2 = (e,i,y,b)
            assert p*r*G == F(W[swap1]*W[swap2],Z**2)
            H += p*r
            moment2 += p*G*G
            pairs[u,v] = (r,G,p,swap1)
        for low,hi in product((F(1,2),F(1),F(2),F(3)),(F(1),F(6,5),F(3,2),F(2))):
            A = {u for u in values if small[u[1:3]]<=low and big[u]>hi}
            mass = F(sum(W[u] for u in A),Z)
            M = {u:sum(W[v] for v in A if v[1:3]==u) for u in Y}
            meet = F(sum(min(M[x,y]*M[i,j],m[x,j]*m[i,y]) for (x,y),(i,j) in product(Y,repeat=2)),Z*Z)
            clip = sum((p*min(1,r) for (u,v),(r,G,p,t) in pairs.items() if u in A and v in A),F(0))
            first = sum((p*r for (u,v),(r,G,p,t) in pairs.items() if u in A),F(0))
            other = sum((p*G for r,G,p,t in pairs.values() if t in A),F(0))
            assert meet*low**2 >= mass**4
            assert meet**2 <= clip*(1+H)
            assert clip<=first==other and other**2*hi<=moment2
            tests+=1
            nonempty+=bool(A)
    return tests,nonempty


def quaternions():
    """Hurwitz units, represented as integer vectors twice their value."""
    def mul(x,y):
        w,a,b,c=x
        t,d,e,f=y
        raw=(w*t-a*d-b*e-c*f,w*d+a*t+b*f-c*e,
             w*e-a*f+b*t+c*d,w*f+a*e-b*d+c*t)
        assert all(i%2 == 0 for i in raw)
        return tuple(i//2 for i in raw)
    def qprod(L):
        z = (2,0,0,0)
        for u in L:
            z = mul(z,u)
        return z
    def inv(x):
        return (x[0],-x[1],-x[2],-x[3])
    units = list(product([-1,1],repeat=4))
    units += [tuple(a*(i==j) for j in range(4)) for a in (-2,2) for i in range(4)]
    group = set(units)
    assert len(group)==24
    assert all(mul(x,y) in group for x,y in product(units,repeat=2))
    fixed = [((1,-1,-1,1),(-1,-1,-1,1)), ((1,1,-1,-1),(-1,-1,1,-1)),
             ((1,-1,-1,1),(-1,-1,1,-1)), ((1,1,1,1),(-1,1,-1,-1))]
    g = Random(25702)
    masks = list(product(range(2),repeat=4))
    sets = [u for n in range(5) for u in combinations(range(4),n)]
    def chi(s,u):
        return (-1)**sum(s[j] for j in u)
    four = mix = 0
    for trial in range(41):
        P = fixed if trial==0 else [g.sample(units,2) for _ in range(4)]
        energy = {s:sum(qprod([P[i][s[i]^t] for i in range(4)])[0] for t in (0,1))
                  for s in masks}
        coeff = {u:sum(chi(s,u)*energy[s] for s in masks) for u in sets}
        assert not any(t for u,t in coeff.items() if len(u)%2)
        if not trial:
            assert [F(coeff[u],32) for u in sets if len(u) in (2,4)] == [
                F(t,8) for t in (1,1,-1,-3,3,3,3)]
        for s in masks:
            assert sum(coeff[u]*chi(s,u) for u in sets)==16*energy[s]
            four += 1
            if sum(s) in (0,4):
                continue
            # At a switch, drawing the second frame once covers every unit.
            v = next(i for i in range(4) if s[i]!=s[i-1])
            image = set()
            for h in units:
                links = [P[i][s[i]] for i in range(4)]
                if s[v]:
                    links[v] = mul(h,links[v])
                else:
                    links[v-1] = mul(links[v-1],inv(h))
                image.add(qprod(links))
            assert image==group
            mix += 1
    return four,mix


def parity():
    """Integer expansion and homogeneous switching on the frustrated face."""
    edges = list(combinations(range(4),2))+[(0,1,2,3)]
    J = [1,1,-1,-3,3,3,3]
    original = list(product((1,-1),repeat=4))
    patterns = list(product((0,1),repeat=len(edges)))
    total = feasible = 0
    weight = {s:0 for s in original}
    for enabled in patterns:
        active = [i for i,t in enumerate(enabled) if t]
        w = prod(2**(2*abs(J[i]))-1 for i in active)
        allowed = [s for s in original if all(J[i]*prod(s[j] for j in edges[i])>0
                                             for i in active)]
        for s in allowed:
            weight[s] += w
        for a,b in product((1,-1),repeat=2):
            matched = [s for s in allowed if s[0]==a and s[3]==b]
            other = [s for s in allowed if s[0]==a and s[3]==-b]
            flips = [s for s in original if s[0]==1 and s[3]==-1
                     and all(prod(s[j] for j in edges[i])==1 for i in active)]
            assert not matched or bool(other)==bool(flips)
            if flips:
                assert {tuple(x*y for x,y in zip(s,flips[0])) for s in matched} == set(other)
                feasible += bool(matched)
            total += 1
    for s in original:
        assert weight[s] == 2**sum(abs(j)+j*prod(s[i] for i in e) for e,j in zip(edges,J))
    return total,feasible


def planar():
    """All rectangular masks through 4 by 4. Four-neighbor versus star."""
    def reached(mask, start, end, neighbours):
        seen = mask & start
        todo = seen
        while todo:
            if todo & end:
                return True
            j = (todo & -todo).bit_length()-1
            new = neighbours[j] & mask & ~seen
            seen |= new
            todo = (todo & (todo-1)) | new
        return False
    configs = blocked = 0
    for w,h in product(range(1,5),repeat=2):
        cells = [(i,j) for i in range(h) for j in range(w)]
        def bits(predicate):
            return sum(1<<u for u,v in enumerate(cells) if predicate(*v))
        side = [bits(lambda a,b:abs(a-i)+abs(b-j)==1) for i,j in cells]
        star = [bits(lambda a,b:max(abs(a-i),abs(b-j))==1) for i,j in cells]
        low,high = (bits(lambda i,j:i==v) for v in (0,h-1))
        left,right = (bits(lambda i,j:j==v) for v in (0,w-1))
        full = (1<<(w*h))-1
        for bad in range(full+1):
            top = reached(full^bad,low,high,side)
            cross = reached(bad,left,right,star)
            assert top != cross
            if not top:
                assert bad.bit_count() >= w
                blocked += 1
            configs+=1
    # Orient each bottom edge as + and each top edge as -. All internal
    # edges are free, with a separate sign for every vertical edge.
    w,h = 3,3
    tested = 0
    for mask in range(1<<((h-1)*w + h*(w+1))):
        mixed = 0
        for a,b in product(range(h),range(w)):
            lo = 0 if a==0 else (mask >> ((a-1)*w+b))&1
            hi = 1 if a==h-1 else (mask >> (a*w+b))&1
            j = (h-1)*w + a*(w+1)+b
            mixed += not (lo==hi==(mask>>j)&1==(mask>>(j+1))&1)
        assert mixed >= w
        tested += 1
    return configs,blocked,tested


def votes():
    strings = list(product(range(2),repeat=3))
    labels = list(product(strings, repeat=2))
    def score(U,V):
        return sum((a-b)*(c-d) for a,b,c,d in zip(*U,*V))
    mat = {(s,t):score(s,t) for s in labels for t in labels}
    assert all(mat[s,t]==mat[s[::-1],t[::-1]]==-mat[s,t[::-1]] for s,t in mat)
    paths=ties=0
    # Direct minimization after hiding the middle pair, no sign formula used.
    for s,t,u in product(labels,repeat=3):
        yes = max(min(mat[s,v],mat[v,u]) for v in (t,t[::-1]))>0
        alt = max(min(mat[s,v],mat[v,u[::-1]]) for v in (t,t[::-1]))>0
        assert not (yes and alt)
        if mat[s,t]*mat[t,u] == 0:
            assert not (yes or alt)
            ties+=1
        else:
            assert yes == (mat[s,t]*mat[t,u]>0) and yes!=alt
        paths+=1
    return paths,ties


def orientation():
    """Sparse bit parity, clipped masses, and the exact hat gradients."""
    masks = masses = gradients = 0
    for n in range(1,7):
        for d in product((-1,0,1),repeat=n-1):
            for signs in product((-1,1),repeat=n):
                base = prod(d)
                other = signs[0]*signs[-1]*prod(signs[j]*signs[j+1]*x
                                                 for j,x in enumerate(d))
                assert base==other
                masks+=1
    for a,b,c,d in product(range(13),repeat=4):
        keep = min(a,c)+min(b,d)
        flip = min(a,d)+min(b,c)
        cap = min(a+b,c+d)
        assert 0<=cap-flip<=keep<=cap
        assert keep<=a+d and keep<=b+c
        masses+=1
    for m in range(1,201):
        denom = m*(m+1)*(m+2)
        x = [6*(j+1)*(m-j) for j in range(m)]
        assert sum(x)==denom
        val = F(sum(t*t for t in x),denom**2)
        grad = F(sum((j-i)**2 for j,i in zip(x+[0],[0]+x)),denom**2)
        assert val <= F(3,2*m)
        assert grad == F(12,denom)
        # Tensor-product norm before the fixed-order difference multiplier.
        assert 3*m**4*val**2*grad <= F(81,m)
        gradients+=1
    return masks,masses,gradients


def relative_signs():
    """Full sign reversal and the two-element fibers of the relative report."""
    g = Random(25706)
    signs = families = 0
    for r in range(1,11):
        words = list(product((-1,1),repeat=r))
        def rel(o):
            return tuple(o[0]*t for t in o[1:])
        def neg(o):
            return tuple(-t for t in o)
        leading = [o for o in words if o[0]==1]
        assert len({rel(o) for o in leading})==2**(r-1)
        for o in words:
            assert rel(o)==rel(neg(o)) and o!=neg(o)
            signs+=1
        for _ in range(4):
            tau = g.choice(words)
            P = {o:g.randrange(6) for o in words}
            M = {o:g.randrange(6) for o in words}
            P[tau] += g.randrange(100,200)*len(words)
            M[neg(tau)] += g.randrange(100,200)*len(words)
            clip = min(sum(P.values()),sum(M.values()))
            flip = sum(min(P[o],M[neg(o)]) for o in words)
            relative = sum(min(P[o]+P[neg(o)],M[o]+M[neg(o)]) for o in leading)
            odd = {o:g.choice((-1,1)) for o in leading}
            odd.update({neg(o):-odd[o] for o in leading})
            keep = sum(min(sum(P[o] for o in words if odd[o]==t),
                           sum(M[o] for o in words if odd[o]==t)) for t in (-1,1))
            bad = sum(P.values())-P[tau] + sum(M.values())-M[neg(tau)]
            assert clip-bad <= flip <= relative <= clip
            assert keep <= bad
            families+=1
    return signs,families


def locality():
    """Actual one-site conditional updates in a weighted chain. Both
    replicas change the right endpoint and keep the same left endpoint."""
    rng = Random(25705)
    checks = cuts = strict = 0
    for d in (3,4,5):
        paths = tuple(product(range(2),repeat=d-1))
        for _ in range(18):
            K = [{k:rng.randint(1,11) for k in product(range(2),repeat=2)} for j in range(d)]
            def weights(a,b):
                return {p:prod(k[x,y] for k,x,y in zip(K,(a,)+p,p+(b,))) for p in paths}
            def normalize(t):
                return {p:F(m,sum(t.values())) for p,m in t.items()}
            original = [weights(i,i) for i in range(2)]
            crossed = [weights(i,1-i) for i in range(2)]
            R = F(prod(sum(t.values()) for t in crossed),
                  prod(sum(t.values()) for t in original))
            P = [normalize(t) for t in original]
            Q = [normalize(t) for t in crossed]
            def update(law,target,j):
                out = {}
                for p in paths:
                    p2 = p[:j]+(1-p[j],)+p[j+1:]
                    out[p] = (law[p]+law[p2])*F(target[p],target[p]+target[p2])
                return out
            def marginal(law,j):
                return [sum(t for p,t in law.items() if p[j]==a) for a in range(2)]
            for order in ([],[d-2],list(range(d-1)),list(range(d-3,-1,-1)),
                          [rng.randrange(d-1) for _ in range(d-2)]):
                marked = {d-1}
                moved = P[:]
                for j in order:
                    if j+1 in marked or j-1 in marked:
                        marked.add(j)
                    moved = [update(law,t,j) for law,t in zip(moved,crossed)]
                full = sum(min(moved[0][a]*moved[1][b],R*Q[0][a]*Q[1][b])
                           for a,b in product(paths,repeat=2))
                assert full <= min(1,R)
                for j in range(d-1):
                    if j in marked:
                        continue
                    u,v = [marginal(t,j) for t in P]
                    assert [u,v]==[marginal(t,j) for t in moved]
                    u2,v2 = [marginal(t,j) for t in Q]
                    Ktail = {(a,b):sum(prod(k[x,y] for k,x,y in
                                  zip(K[j+1:],(a,)+p,p+(b,)))
                                  for p in product(range(2),repeat=d-2-j))
                             for a,b in product(range(2),repeat=2)}
                    mass = 0
                    for a,b in product(range(2),repeat=2):
                        rtail = F(Ktail[a,1]*Ktail[b,0],Ktail[a,0]*Ktail[b,1])
                        assert u[a]*v[b]*rtail == R*u2[a]*v2[b]
                        mass += u[a]*v[b]*min(1,rtail)
                        cuts+=1
                    assert full<=mass
                    strict+=int(full<mass)
                checks+=1
    return checks,cuts,strict


def thermal():
    """A genuine binary two-site conditional sweep, rational path weights.
    Checks the inhomogeneous endpoint law and the L2 bound by direct sums.
    """
    g = Random(25703)
    cases = steps = 0
    states = tuple(product(range(2),repeat=2))
    for n in (2,3,4,6,8,12):
        for _ in range(6):
            # Log-affine factors here make each second difference zero.
            # A separate pointwise comparison below uses varying curvature.
            a = {s:g.randrange(n+1,n+3) for s in states}
            b = {s:g.randrange(n+1,n+3) for s in states}
            factors = {s:g.randrange(1,6) for s in states}
            J = [{s:factors[s]*a[s]**(n+1-i)*b[s]**i for s in states}
                 for i in range(n+2)]
            Z = [sum(t.values()) for t in J]
            def sweep(mu, target, axis):
                mass = {}
                for x in states:
                    y = tuple((1-v if j==axis else v) for j,v in enumerate(x))
                    mass[x] = (mu[x]+mu[y])*F(target[x],target[x]+target[y])
                return mass
            def refresh(mu, target, order):
                for axis in order:
                    mu = sweep(mu,target,axis)
                return mu
            init = {x:F(J[0][x],Z[0]) for x in states}
            weighted = init.copy()
            second = init.copy()
            relative = F(1)
            for i in range(n):
                src, target = J[i],J[i+1]
                pi = {x:F(src[x],Z[i]) for x in states}
                Y = {x:F(target[x],src[x]) for x in states}
                marginal = F(Z[i+1],Z[i])
                factor = sum(pi[x]*(Y[x]/marginal)**2 for x in states)
                assert factor == F(Z[i]*Z[i+2],Z[i+1]**2) >= 1
                relative *= factor
                for order in [(0,1),(1,0),(),(0,)]:
                    assert refresh(pi,src,order)==pi
                    new = refresh({x:weighted[x]*Y[x] for x in states},target,order)
                    assert all(new[x]==F(target[x],Z[0]) for x in states)
                    steps+=1
                order = (0,1) if i%2 else (1,0)
                weighted = refresh({x:weighted[x]*Y[x] for x in states},target,order)
                second = refresh({x:second[x]*Y[x]**2 for x in states},target,order)
            assert relative==F(Z[0]*Z[n+1],Z[1]*Z[n])
            R = F(Z[n],Z[0])
            assert sum(weighted.values())==R
            assert sum(second.values())>=R**2
            # Second moment estimates with a nonzero local second difference.
            path = [{x:g.randrange(1,12) for x in states} for _ in range(n+2)]
            z = [sum(x.values()) for x in path]
            left = right = F(1)
            for i in range(n):
                left *= sum(F(path[i+1][x]**2*z[i],path[i][x]*z[i+1]**2) for x in states)
                right *= max(F(path[i+1][x]**2,path[i][x]*path[i+2][x]) for x in states)
            right *= F(z[0]*z[n+1],z[1]*z[n])
            assert 1<=left<=right
            cases += 1
    counter = 0
    for t in range(2,101):
        tau = F(1,t)
        a,b = [1,tau],[tau,1]
        W = {(i,j):a[i]*b[j] for i,j in product(range(2),repeat=2)}
        z = sum(W.values())
        assert sum(min(x,W[j,i]) for (i,j),x in W.items())/z == 2*tau/(1+tau)
        assert sum(W[j,i] for i,j in W)==z
        assert all(sum(x for (i,j),x in W.items() if i+j==s)==
                   sum(W[j,i] for i,j in W if i+j==s) for s in range(3))
        counter+=1
    return cases,steps,counter


if __name__ == "__main__":
    for test in (reflected,subsegments,information,quaternions,parity,planar,votes,orientation,relative_signs,thermal,locality):
        print("SIH", test.__name__, test(), flush=True)
    if '--lean' in sys.argv:
        lean()
