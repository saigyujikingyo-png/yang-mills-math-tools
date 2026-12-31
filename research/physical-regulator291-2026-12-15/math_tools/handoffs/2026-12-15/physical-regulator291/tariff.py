"""Finite checks for LoopPrice291. Use OPENBLAS_NUM_THREADS=1 python3 -IB check.py."""
import collections
import itertools
import math
import random
from fractions import Fraction
import numpy as np

rng = np.random.default_rng(291277282)
prng = random.Random(291277282)
unit = np.array([1., 0., 0., 0.])


def mul(x, y):
    return np.array([x[0]*y[0]-x[1:]@y[1:], *(x[0]*y[1:]+y[0]*x[1:]+np.cross(x[1:], y[1:]))])


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def prod(xs):
    out = unit.copy()
    for x in xs:
        out = mul(out, x)
    return out


def normalize(x):
    return x/np.linalg.norm(x)


def rand():
    return normalize(rng.normal(size=4))


def check_frames():
    err = 0.
    for _ in range(80):
        d = int(rng.integers(1, 15))
        bx, by = rand(), rand()
        t = [rand() for j in range(d+1)]
        c, z = [rand() for j in range(d)], [rand() for j in range(d)]
        m = [prod([inv(t[i]), c[i], t[i+1]]) for i in range(d)]
        raw = [prod([inv(t[i]), c[i], z[i], t[i+1]]) for i in range(d)]
        rr = [prod([by, inv(prod(m[i+1:])), inv(t[i+1])]) for i in range(d)]
        lhs = prod([bx, *raw, inv(by)])
        rhs = prod([bx, *m, inv(by), *[prod([r, a, inv(r)]) for r, a in zip(rr, z)]])
        err = max(err, np.linalg.norm(lhs-rhs))
        # Leading vertical transports cancel on every path of secondary means.
        v = [rand() for j in range(d+1)]
        mid = [sum((rand() for k in range(7)), start=np.zeros(4)) for j in range(d)]
        actual = [normalize(prod([v[i], mid[i], inv(v[i+1])])) for i in range(d)]
        reduced = prod([v[0], *map(normalize, mid), inv(v[-1])])
        err = max(err, np.linalg.norm(prod(actual)-reduced))
    assert err < 1e-12
    print("LP12 and both endpoints of the secondary path, 80 trials, max error", "%.3g" % err)


def check_windows():
    err = 0.
    count = 0
    for n, g in [(13, 6), (12, 4), (18, 12), (20, 9), (14, 7)]:
        u = [rand() for _ in range(n)]
        p = [unit]
        for r in u:
            p.append(mul(p[-1], r))
        def segment(table, start, length):
            return prod(table[(start+j) % n] for j in range(length))
        for j in range(n):
            rec = mul(segment(u,j,g+1), inv(segment(u,j+1,g)))
            err = max(err, np.linalg.norm(rec-u[j]))
        h = math.gcd(g,n)
        k = g//h
        axis = normalize(p[n][1:])
        angle = math.atan2(np.linalg.norm(p[n][1:]), p[n][0])
        def rotation(theta):
            return np.r_[math.cos(theta), axis*math.sin(theta)]
        for root in range(k):
            mp = rotation(angle+2*math.pi*root/k)
            ds = [None]*g
            for t in range(h):
                ds[t] = unit if not t else rotation(prng.random()*math.pi)
                s = t
                for _ in range(k):
                    v = prod([mp, ds[s], inv(p[n])])
                    s = (s+n) % g
                    if ds[s] is not None:
                        err = max(err, np.linalg.norm(v-ds[s]))
                    ds[s] = v
            up = [prod([inv(p[j]),inv(ds[j%g]),ds[(j+1)%g],p[j+1]]) for j in range(n)]
            for j in range(n):
                err = max(err, np.linalg.norm(segment(up,j,g)-segment(u,j,g)))
                count += 1
            err = max(err, np.linalg.norm(prod(up)-mp))
    assert err < 1e-12
    print("LP39 periodic line fibers and adjacent-width recovery, window checks", count, "max error", "%.3g"%err)


def check_mesh():
    n,b,d,B = 24,12,6,3
    triples = list(itertools.product(range(n), repeat=3))
    def shift(p, j, k=1):
        return tuple((v+(k if i==j else 0))%n for i,v in enumerate(p))
    for cut in (False,True):
        v0 = {p for p in triples if sum(p)%d==0}
        v1 = {p for p in triples if sum(p)%d==1 and p[0]%2==0 and (not cut or p[1]%B)}
        phase = {tuple(x%b for x in p) for p in v0|v1}
        assert len(phase) == (3*B-int(cut))*b**3//(2*B*d)
        degree = collections.defaultdict(set)
        support = collections.Counter()
        for p in v0:
            for j in range(3):
                for k in range(b):
                    support[j,shift(p,j,k)] += 1
                v = shift(p,j)
                if v in v1:
                    degree[p].add(v)
                    degree[v].add(p)
        assert len(support)==3*n**3 and set(support.values())=={b//d}
        for p in v0|v1:
            for j in range(3):
                length = next(k for k in range(1,d+1) if shift(p,j,k) in (v0|v1))
                assert length in (1,d-1,d)
        seen, maxsize, cycles = set(), 0, 0
        for start in list(degree):
            if start in seen:
                continue
            block, todo = set(), [start]
            while todo:
                node = todo.pop()
                if node in block:
                    continue
                block.add(node)
                todo.extend(degree[node]-block)
            seen.update(block)
            maxsize = max(maxsize,len(block))
            rank = sum(len(degree[z]) for z in block)//2-len(block)+1
            if cut:
                assert rank == 0 and len(block)<=4*B
            else:
                assert rank==1 and len(block)==3*n
                assert len(block & v1)==n
                cycles += 1
        print("Dense sections 1-2, cut",cut,"phases",len(phase),"coverage",min(support.values()),"largest component",maxsize,"cycles",cycles)
    # Matching layers use every y,z raw key once. Take four mesh cells per axis.
    b = 6
    for name,f in [('equal',lambda x,a:a),('alternate',lambda x,a:(a+x%2)%b),('Latin',lambda x,a:(-a-x)%b)]:
        sets=[{(a,f(x,a)) for a in range(b)} for x in range(b)]
        assert all(len({c for a,c in s})==b for s in sets)
        edges = set()
        covered = collections.Counter()
        for x,y,z in triples:
            if (y%b,z%b) not in sets[x%b]:
                continue
            for j in (1,2):
                edges.add((x,y,z,j))
                for k in range(b):
                    covered[j,shift((x,y,z),j,k)]+=1
        assert len(covered)==2*n**3 and set(covered.values())=={1}
        pairs=[]
        for ell in range(1, n//2):
            p = sum(len(sets[x]&sets[(x+ell)%b]) for x in range(b))
            brute = sum(((x+ell)%n,y,z,j) in edges for x,y,z,j in edges)
            assert brute ==2*(n//b)**3*p
            pairs.append(brute)
        print("LP22 periodic mask",name,"transverse segments",len(edges),"first three repeat counts",pairs[:3])


def check_stacks():
    worst = 0.
    for c in (6,7):
        for u in range(24):
            mat = c*np.eye(2*u+1)-np.eye(2*u+1,k=1)-np.eye(2*u+1,k=-1)
            x = np.linalg.solve(mat, np.eye(2*u+1)[:,u])
            h = math.sqrt(c*c-4)/math.tanh((u+1)*math.acosh(c/2))
            worst = max(worst,abs(1/x[u]-h))
            x/=x[u]
            energy = np.sum(np.diff(np.r_[0,x,0])**2)+(c-2)*np.dot(x,x)
            assert abs(energy-h)<1e-12
    assert worst < 1e-12
    print("LP29 slab energies, 48 finite inversions, max error", "%.3g"%worst)
    # Two neighboring parallel links with five identical external staples each.
    # Fundamental tensor decomposes into a singlet and a triplet.
    for beta in (1.,3.,9.,17.):
        values = []
        for m in (72,144):
            theta = math.pi*np.arange(1,m+1)/(m+1)
            t, r = np.cos(theta), np.sin(theta)
            ab, rr = t[:,None]*t[None,:], r[:,None]*r[None,:]
            x = beta*rr
            wt = np.exp(beta*(5*(t[:,None]+t[None,:])+ab-11))*rr**2*np.sinh(x)/x
            mean_z = 1/np.tanh(x)-1/x
            # Small-x series also prevents cancellation on nearly parallel axes.
            near = x<1e-4
            mean_z[near] = x[near]/3-x[near]**3/45
            singlet = np.sum(wt*(ab+rr*mean_z))/wt.sum()
            triplet = (4*np.sum(wt*ab)/wt.sum()-singlet)/3
            values.append((singlet,triplet))
        assert np.max(np.abs(np.array(values[0])-values[1]))<1e-12
        bound = (1+6/(7*beta))**(-.5)
        assert max(map(abs,values[-1]))<bound
        print("LP23 beta %.0f, singlet %.9f, triplet %.9f, bound %.9f" % (beta,*values[-1],bound))


def check_markov():
    # Complete spin enumeration on two cyclic endpoint lines with nonuniform signs.
    n, q = 7, .57
    states = np.array(list(itertools.product((-1.,1.), repeat=n)))
    mask = np.array(list(itertools.product((0,1),repeat=n)))
    characters = np.prod(states[:,None,:]**mask[None,:,:],axis=2)
    coeffs = []
    for i in range(2):
        links = rng.choice([-q,q],size=n)
        p = np.prod(1+links*states*np.roll(states,-1,axis=1),axis=1)
        assert abs(p.mean()-1-np.prod(links))<1e-12
        p /= p.sum()
        c = p@characters
        assert np.max(np.abs(c[mask.sum(axis=1)==1]))<1e-14
        for a,b in itertools.combinations(range(n),2):
            indicator = np.zeros(n)
            indicator[[a,b]] = 1
            value = c[np.all(mask==indicator,axis=1)][0]
            fwd = np.prod(links[a:b])
            exact = (fwd+np.prod(links)/fwd)/(1+np.prod(links))
            assert abs(value-exact)<1e-12
        coeffs.append(c)
    transverse = np.exp(.4*np.sum(states,axis=1)+.35*np.sum(states*np.roll(states,1,axis=1),axis=1))
    transverse /= transverse.mean()
    f = (transverse@characters)/len(states)
    averaged = characters@(coeffs[0]*coeffs[1]*f)
    lhs = ((averaged-1)**2).mean()
    rhs = np.sum((coeffs[0][1:]*coeffs[1][1:]*f[1:])**2)
    assert abs(lhs-rhs)<1e-12
    print("LP25-26 conditional Markov rings, all",len(states),"supports, direct and orthogonal chi-squared", "%.10f %.10f"%(lhs,rhs))
    check_realized_queries(states, mask, f*coeffs[0]*coeffs[1], averaged)


def check_realized_queries(states, mask, spectrum, density):
    # The local likelihood ratio in LP41 keeps the denominator at the same history.
    size = states.shape[1]
    truth, fair = density/len(states), np.ones(len(states))/len(states)
    rules, items = {}, collections.defaultdict(list)
    def likelihood(hist):
        vals = np.zeros(size)
        for name,value in hist:
            vals[name] = value
        return np.prod(vals[None,:]**mask,axis=1)@spectrum
    for index,state in enumerate(states):
        hist = ()
        while len(hist)<5:
            name = 0 if not hist else (hist[-1][0]+(1 if hist[-1][1]>0 else 3))%size
            while any(i==name for i,_ in hist):
                name=(name+1)%size
            rules[hist]=name
            items[hist].append(index)
            hist += ((name,state[name]),)
            if len(hist)>=3 and hist[-2][1]+hist[-1][1]==2:
                break
        items[hist].append(index)
        queried=set()
        first_charges=0
        for e,_ in hist:
            first_charges += int((e+1)%size in queried or (e-1)%size in queried)
            queried.add(e)
        adj_pairs=sum((e+1)%size in queried for e in queried)
        assert first_charges <= adj_pairs
    chain, direct = np.zeros(2), np.zeros(2)
    for hist, inds in items.items():
        p, q = truth[inds].sum(), fair[inds].sum()
        assert abs(likelihood(hist)-p/q)<1e-12
        if hist not in rules:
            direct += [p*math.log(p/q), q*math.log(q/p)]
            continue
        for sign in (-1,1):
            child = hist+((rules[hist],sign),)
            slots=items[child]
            pp, qq = truth[slots].sum(),fair[slots].sum()
            ratio = likelihood(child)/likelihood(hist)
            assert abs(ratio-(pp/p)/(qq/q))<1e-12
            chain += [pp*math.log(ratio),-qq*math.log(ratio)]
    assert max(abs(chain-direct))<1e-12
    for old, parent in itertools.product((-1,1),repeat=2):
        ok = (states[:,0]==old) & (states[:,1]*states[:,2]==parent)
        den = truth[ok].sum()/fair[ok].sum()
        for a in (-1,1):
            sub = ok&(states[:,1]==a)
            p_ratio = (truth[sub].sum()/truth[ok].sum())/(fair[sub].sum()/fair[ok].sum())
            assert abs(p_ratio-likelihood(((0,old),(1,a),(2,parent*a)))/den)<1e-12
    print("LP40-43",len(rules),"adaptive prefixes, both KL chains and conditioned split ratios", "%.10f %.10f"%tuple(chain))


def check_cut_trees():
    worst = 0
    for _ in range(40):
        dims = [prng.randint(2,6) for j in range(3)]
        vertices = list(itertools.product(*map(range,dims)))
        gaps = [[prng.randint(1,17) for i in range(k-1)] for k in dims]
        links = []
        for p in vertices:
            for a,n in enumerate(dims):
                if p[a]+1<n:
                    dest=tuple(t+(i==a) for i,t in enumerate(p))
                    links.append((gaps[a][p[a]],p,dest,a))
        components={v:v for v in vertices}
        tree=collections.defaultdict(list)
        def root(v):
            while components[v]!=v:
                v=components[v]
            return v
        for gap,p,q,a in sorted(links):
            if root(p)!=root(q):
                components[root(p)]=root(q)
                tree[p].append((q,a,gap))
                tree[q].append((p,a,gap))
        for gap,p,q,a in links:
            todo=[(p,None,[])]
            while todo:
                u,prev,road=todo.pop()
                if u==q:
                    break
                for v,b,l in tree[u]:
                    if v!=prev:
                        todo.append((v,u,road+[(b,v[b]-u[b],l)]))
            assert max(l for _,_,l in road)<=gap
            circuit=road+[(a,-1,gap)]
            reordered=sorted(circuit,key=lambda x:x[0])
            u=list(p)
            for axis,inc,length in reordered:
                assert 0<=u[axis]+inc<dims[axis]
                assert gaps[axis][min(u[axis],u[axis]+inc)]==length
                u[axis]+=inc
            assert tuple(u)==p
            worst=max(worst,len(road))
    print("LP10-14 unequal product grids, 40 trees, maximum tested path",worst)


def check_green():
    # Finite periodic symbol. Each face current has zero mean on edges.
    n = 16
    shape = (n,)*4
    def diff(x,j):
        return np.roll(x,-1,axis=j)-x
    def adj(x,j):
        return np.roll(x,1,axis=j)-x
    def d1(a):
        return {(j,k):diff(a[k],j)-diff(a[j],k) for j,k in itertools.combinations(range(4),2)}
    def ds(b):
        a = np.zeros((4,*shape))
        for (j,k),f in b.items():
            a[k] += adj(f,j)
            a[j] -= adj(f,k)
        return a
    def lap(x):
        return sum(adj(diff(x,j),j) for j in range(4))
    coords = np.ogrid[tuple(slice(0,n) for _ in range(4))]
    sym = sum(2-2*np.cos(2*math.pi*t/n) for t in coords)
    sym[(0,)*4] = np.inf
    def green(x):
        return np.fft.ifftn(np.fft.fftn(x)/sym).real
    cap = 1.*(np.maximum.reduce(np.broadcast_arrays(*[np.abs(t-n//2) for t in coords]))<6)
    sigma = {}
    for j,k in itertools.combinations(range(4),2):
        faces = np.zeros(shape)
        faces[7:9,7:9,7:9,7:9] = rng.integers(-1,2,size=(2,)*4)
        sigma[j,k] = faces
    v = {ij:cap*green(face) for ij,face in sigma.items()}
    rho = {ij:face-lap(v[ij]) for ij,face in sigma.items()}
    jcurrent = ds(sigma)
    u = ds(v)
    a = rng.normal(size=(4,*shape))
    lhs = np.sum(a*jcurrent)
    du = d1(u)
    rhs = sum(np.sum(face*(du[ij]+rho[ij])) for ij,face in d1(a).items())
    pairing = np.sum(jcurrent*u)
    true = sum(np.sum(g*green(g)) for g in jcurrent)
    lower = np.sum(jcurrent*jcurrent)/16
    assert abs(lhs-rhs)<1e-10 and abs(pairing-true)<1e-10 and true>=lower
    print("LP17-20 truncated 4D current identities, errors", "%.3g %.3g, energy %.7f >= %.7f"%(abs(lhs-rhs),abs(pairing-true),true,lower))


def check_adaptive():
    # Hidden binary state induces different per-query costs. The fair comparison
    # chooses its next query using only the observed value of the first query.
    p0 = np.array([[.12,.39,.93],[.89,.57,.22]])
    def bern_kl(a,b):
        return a*math.log(a/b)+(1-a)*math.log((1-a)/(1-b))
    costs = np.vectorize(bern_kl)(.5,p0)
    fwd = np.vectorize(bern_kl)(p0,.5)
    pi = np.stack((np.ones(2),p0[:,0],1-p0[:,0]),axis=1)
    pi0 = pi.mean(axis=0)
    acc = np.zeros(2)
    for h,x,y in itertools.product(range(2),repeat=3):
        a, b = p0[h,0],p0[h,2-x]
        t = .5*(a if x else 1-a)*(b if y else 1-b)
        s = .125
        acc += [s*math.log(s/t),t*math.log(t/s)]
    expected = costs.mean(axis=0)@np.array([1.,.5,.5])
    forward = (pi*fwd).sum(axis=1).mean()
    assert abs(acc[0]-expected)<1e-13 and abs(acc[1]-forward)<1e-13
    eta, m0 = np.max(fwd.mean(axis=0)),np.max(fwd)
    net = pi0.sum()
    replicas = ((pi**2).mean(axis=0)-pi0**2)/pi0
    bound = eta*net+math.sqrt(eta*m0*net*replicas.sum())
    assert forward<=bound
    print("AQ1,7,8 binary adaptive KL, reverse %.9f, forward %.9f, replica upper %.9f"%(expected,forward,bound))
    # AQ4, rectangle protocols with an explicit blank symbol.
    for _ in range(100):
        rawp = rng.random((5,5))
        rawp += 20*np.diag(rng.random(5))
        p = rawp/rawp.sum()
        B = prng.randint(1,4)
        q = sum(np.outer(rng.random(5),rng.random(5)) for i in range(B))
        q /= q.sum()
        mass = q[1:,1:].sum()
        max_diag = np.max(np.diag(p)[1:])
        mis = 1-np.trace(p)
        lower = mass*math.log(mass/(B*(math.sqrt(max_diag)+math.sqrt(mis))**2))-math.log(2)
        assert (q*np.log(q/p)).sum()+1e-12>=lower
    print("AQ4 affinity inequality, 100 finite rectangle ensembles")


def check_split():
    # Exact rational finite-group parent-product normalization.
    n = 5
    for _ in range(100):
        a = [Fraction(prng.randint(1,99)) for j in range(n)]
        b = [Fraction(prng.randint(1,99)) for j in range(n)]
        a = [x/sum(a) for x in a]
        b = [x/sum(b) for x in b]
        total = Fraction()
        for w in range(n):
            z = [a[x]*b[(w-x)%n] for x in range(n)]
            den = sum(z)
            p = [v/den for v in z]
            assert sum(p)==1
            total += den
            for x in range(n):
                v = p[(x-1)%n]*p[(x+1)%n]/p[x]**2
                y = (w-x)%n
                assert v == a[(x-1)%n]*a[(x+1)%n]/a[x]**2*b[(y-1)%n]*b[(y+1)%n]/b[y]**2
        assert total==1
    print("AQ5 500 exact finite cyclic parent laws, midpoint ratio cancels")


def check_powers():
    # All powers are w-exponents. Include worst nontrivial K and m growth.
    K = Fraction(1,72)
    m = 1+3*K
    eps = Fraction(1,12)
    r, R, sqrtbeta = 14,18,384
    smooth = 3*K-eps
    powers = [3*K+smooth,9*K-smooth-Fraction(1,6),15*K-3*smooth-Fraction(1,2),
              3*K-Fraction(1,3),3*m+Fraction(3,2)*(r-R),5*m-r//2,20*R-sqrtbeta]
    goal = 6*K-eps
    assert max(powers)<=goal and 6*Fraction(768,56000)<eps
    for c in (6.,7.):
        h=math.sqrt(c*c-4)
        assert abs(6*(h/2)/h-3)<1e-15
        assert abs(6*(h/3)/h-2)<1e-15
        assert abs(12*(h/4)/h-3)<1e-15
    # Witness resampling identity at nontrivial conditional probabilities.
    joint = rng.random((9,13))
    joint /= joint.sum()
    cond = joint/joint.sum(axis=1)[:,None]
    prior = joint.sum(axis=0)
    collision = (joint*cond).sum()
    tv = .5*np.abs(joint-joint.sum(axis=1)[:,None]*prior).sum()
    assert abs(collision-prior@prior)<=4*tv
    print("LP1 K threshold w-exponent slack",float(eps-6*Fraction(768,56000)),"LP31-36 exponent and collision checks")


if __name__ == "__main__":
    check_adaptive()
    check_split()
    check_frames()
    check_cut_trees()
    check_green()
    check_stacks()
    check_mesh()
    check_markov()
    check_windows()
    check_powers()
    print("all finite checks passed")

