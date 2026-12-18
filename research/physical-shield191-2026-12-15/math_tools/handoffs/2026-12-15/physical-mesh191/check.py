"""Finite DM checks, all tables deterministic. No production chain or file output."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
import importlib.util
from itertools import combinations, product
from math import asinh, ceil, comb, exp, log, pi, prod, sqrt
import os
from pathlib import Path
import re
import subprocess

for env_name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[env_name] = "1"
import numpy as np
from scipy.special import ive, xlogy
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("dsr", HERE.parent/"physical-string190/check.py")
dsr = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(dsr)
close, le = dsr.close, dsr.le


def text_check():
    s = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{DM(\d+\w*)\}", s)
    assert tags == [str(j) for j in range(1, 56)]+["55a", "55b", "55c", "56"], tags
    assert not re.search(r"[\x00-\x09\x0b-\x1f]|(?<!\\)\\$", s, re.M)
    for op, cl in [(r"\(", r"\)"), (r"\[", r"\]")]:
        assert s.count(op) == s.count(cl)
        for block in re.findall(re.escape(op)+"(.*?)"+re.escape(cl), s, re.S):
            assert block.count("{") == block.count("}"), block
    for env in set(re.findall(r"\\begin\{(\w+)\}", s)):
        assert s.count(r"\begin{"+env+"}") == s.count(r"\end{"+env+"}"), env
    links = re.findall(r"\]\(([^ #)]+)\)", s)
    for link in links:
        assert (HERE/link).is_file(), link
    assert s.count("~~~") % 2 == 0
    print(f"Text        {len(tags)} DM labels, {len(links)} relative links")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    version = (core/"lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    cache = sorted((core/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert cache
    f = HERE/"Audit.lean"
    source = f.read_text()
    assert not re.search(r"\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b", source)
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert len(names) == len(set(names)) == 50
    result = subprocess.run(["elan", "run", version, "lean", "-j1",
                             "-DwarningAsError=true", str(f)], cwd=HERE,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    rows = re.findall(r"'Mesh191\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    rows += [(n, "") for n in re.findall(
        r"'Mesh191\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(n for n, _ in rows) == sorted(names), result.stdout
    for n, used in rows:
        assert not used or set(used.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, n
    print(f"Lean        {len(names)} finite theorems, 4.32.0, one thread, standard axioms only")


def geometry():
    # Local incidence tests. Toy arcs are chosen long enough to turn around.
    L = 12
    T, X = range(1, 11), range(1, 10)
    sites = set(product(T, X, range(L), range(L)))
    all_edges = {(p, k) for p in sites for k in range(4) if dsr.shift(p, k, L) in sites}
    A = len(T)*len(X)*L
    cuts = {e for e in all_edges if e[1] == 2 and e[0][2] == 0}
    assert len(cuts) == A
    rows = list(product(range(2, 9, 3), range(1, 10, 3)))
    path = []
    for x in range(2, 9, 3):
        zs = list(range(1, 10, 3))
        if x % 2:
            zs.reverse()
        for z in zs:
            ts = list(range(2, 10))
            if path and path[-1][0] == ts[-1]:
                ts.reverse()
            if path:
                t0, x0, _, z0 = path[-1]
                assert abs(x-x0)+abs(z-z0) == 3
                path.extend([(t0, x0+k*(x-x0)//3, 1, z0+k*(z-z0)//3) for k in (1, 2)])
            path.extend((t, x, 1, z) for t in ts)
    assert len(set(path)) == len(path)
    def edge(a, b):
        for k in range(4):
            if dsr.shift(a, k, L) == b:
                return a, k
            if dsr.shift(b, k, L) == a:
                return b, k
        raise AssertionError((a,b))
    edges = {edge(a,b) for a,b in zip(path, path[1:])}
    assert edges <= all_edges and len(edges) == len(path)-1
    D0 = {e for e in edges if e[1] == 0 and 3 <= e[0][0] <= 7}
    assert len(D0) == len(rows)*5
    starts = list(product((2, 6), (2, 5, 8), range(0, L, 2), (1, 4, 7)))
    D1 = {((t+j,x,y,z),0) for t,x,y,z in starts for j in range(3)}
    assert len(D1) == len(starts)*3
    degrees = defaultdict(int)
    a = path[0]
    inlet = ((a[0], a[1], 0, a[3]), 2)
    inner = set(path[:-1])
    gamma = set()
    for e in all_edges:
        p, k = e
        q = dsr.shift(p, k, L)
        if e not in edges and e != inlet and (e in cuts or p in inner or q in inner):
            continue
        gamma.add(e)
        degrees[p] += 1
        degrees[q] += 1
    assert all(degrees[p] == 2 for p in inner)
    assert A <= len(all_edges-gamma) <= A-1+7*len(edges)
    assert gamma & cuts == {inlet} and (a,2) not in gamma
    assert edges <= gamma and (path[-1],2) in gamma
    faces = 0
    counts = defaultdict(int)
    for p in product(range(L), repeat=4):
        for j,k in combinations(range(4), 2):
            f = set(dsr.plaquette(p,j,k,L))
            for D in (D0,D1):
                chosen = f & D
                assert len(chosen) <= 1
                if chosen:
                    assert f <= all_edges
            for e in f & (D0 | D1):
                counts[e] += 1
            faces += 1
    assert all(counts[e] == 6 for e in D0 | D1)
    for t,x,y,z in starts:
        loop = [((t+j,x,y,z),0) for j in range(3)]
        loop += [((t+3,x,y,z),2)]
        loop += [((t+j,x,y+1,z),0) for j in range(3)]
        loop += [((t,x,(y+j)%L,z),2) for j in range(1,L)]
        assert set(loop) <= all_edges
        assert set(loop) & D1 == set(loop[:3])
        assert len(set(loop) & cuts) == 1
    print(f"DM3–8,36    {faces} faces, {len(D0)} serpentine and {len(D1)} packed edges,"
          f" {len(starts)} windings, A={A}, omitted={len(all_edges-gamma)}")


def branch_layout():
    tested = 0
    for b,n,h in ((2,5,4),(3,3,3),(4,3,7),(5,2,4)):
        tree, selected, leaves = set(), set(), set()
        for level in range(n):
            top = level*(h+2)
            span = 4*b**(n-level-1)
            for parent in range(b**level):
                start = parent*b*span
                for x in range(start,start+(b-1)*span):
                    tree.add(((top,x),(top,x+1)))
                for j in range(b):
                    x = start+j*span
                    for t in range(top,top+h+2):
                        tree.add(((t,x),(t+1,x)))
                        if top < t < top+h+1:
                            selected.add((t,x))
                    if level == n-1:
                        leaves.add((top+h+2,x))
        points = {p for e in tree for p in e}
        assert len(tree) == len(points)-1 and len(leaves) == b**n
        assert len(selected) == h*sum(b**k for k in range(1,n+1))
        assert all((t,x+1) not in selected for t,x in selected)
        adj = defaultdict(set)
        for u,v in tree:
            adj[u].add(v)
            adj[v].add(u)
        seen = {(0,0)}
        stack = [(0,0)]
        while stack:
            for child in adj[stack.pop()]:
                if child not in seen:
                    seen.add(child)
                    stack.append(child)
        assert seen == points
        assert {v for v in points if len(adj[v]) == 1} == leaves
        tested += len(points)
    print(f"DM17–18     {tested} embedded tree vertices and their incident edges")


def entropy(p):
    p = np.array(p, dtype=float)
    return -float(np.sum(xlogy(p,p)))


def phi(t):
    assert -1e-13 <= t <= 1+1e-13
    t = min(1.,max(0.,t))
    return log(2)-entropy([(1+t)/2,(1-t)/2])


def tv(p,q):
    return .5*np.sum(np.abs(p-q))


def iw():
    checks = 0
    for nums in product((1,2,5), repeat=4):
        a,b,c,d = nums
        rows = np.array([nums,(d,a,c,b),(b,d,a,c)],dtype=float)/sum(nums)
        prior = np.array([3,2,4],dtype=float)/9
        def orbit(p):
            return p.reshape(2,2).sum(axis=1)
        def js(p):
            q = p[[1,0,3,2]]
            ans = entropy((p+q)/2)-entropy(p)
            le(phi(tv(p,q)),ans)
            le(ans,log(2)*tv(p,q))
            return ans
        hat = prior@rows
        lhs = entropy(hat)-entropy(orbit(hat))-sum(
            v*(entropy(row)-entropy(orbit(row))) for v,row in zip(prior,rows))
        close("IW17 conditional difference",lhs,sum(v*js(row) for v,row in zip(prior,rows))-js(hat))
        delta = rows-rows[:,[1,0,3,2]]
        event = (prior@delta > 0).astype(float)
        d0 = tv(hat,hat[[1,0,3,2]])
        le(d0*d0,prior@((delta@event)**2))
        for row in rows:
            le(phi(tv(row,row[[1,0,3,2]]))-log(1+d0),row@np.log(row/hat))
        checks += 1
    print(f"DM4         {checks} conditional IW15–17 experiments")


def q8():
    # Input group Q8. Formulae for centers and gauge alignment are exact.
    G = list(range(8))
    mul, inv, word = dsr.times, dsr.inv, dsr.word
    def law(a):
        return [F(1-a,8)+int(x==0)*a for x in G]
    n = 0
    for a,b in product((F(0),F(1,5),F(1,2),F(3,4)),repeat=2):
        p,q = law(a),law(b)
        for h in G:
            actual = [F(0)]*8
            for x,y in product(G, repeat=2):
                actual[word([x,h,y,inv(h)])] += p[x]*q[y]
                for z in (1,2):
                    assert word((x,inv(z),z,h,y)) == word((x,h,y))
            assert actual == law(a*b)
            assert sum(abs(actual[x]-actual[x^4]) for x in G)/2 == a*b
            n += 1
    # Arbitrary hidden neutral state, a direction and a posterior sign channel.
    for posterior in product((F(0),F(-1,3),F(1,2),F(1)),repeat=2):
        for bias in product((F(0),F(2,5),F(2,3),F(1)),repeat=2):
            prior = [F(1,3),F(2,3)]
            report = defaultdict(lambda:[F(0),F(0)])
            for j,s,x in product(range(2),(-1,1),G):
                # Recover the oriented hidden state after multiplying by s.
                for i in (0,1):
                    report[j,x][i] += prior[j]*(1+(-1)**i*s*posterior[j])/2*law(
                        bias[j])[x^(4 if s<0 else 0)]
            assert all(sum(a[i] for a in report.values()) == 1 for i in (0,1))
            assert sum(abs(u-v) for u,v in report.values())/2 == sum(
                prior[j]*abs(posterior[j])*bias[j] for j in (0,1))
            n += 1
    print(f"DM5–10,17   {n} exact quaternion and weighted posterior tables")


def m(l,k):
    return float(ive(l+1,k)/ive(1,k)) if k>0 else float(l==0)


def spectrum():
    n = 768
    theta = pi*np.arange(1,n+1)/(n+1)
    z = np.cos(theta)
    w = 2*np.sin(theta)**2/(n+1)
    ell = np.arange(49)
    degree = ell*(ell+2)
    basis = (ell+1)*np.sin(theta[:,None]*(ell+1))/np.sin(theta[:,None])
    # This is deterministic quadrature on the sphere.
    count = 0
    for k in (.1,1.,4.,10.,50.,200.,500.):
        f = w*np.exp(k*(z-1))
        f /= f.sum()
        le(m(1,k),exp(-asinh(1.5/k)))
        for l in range(28):
            close("conditional moment",f@basis[:,l]/(l+1)**2,m(l,k))
            le(m(l,k),m(1,k)**l)
            count += 1
    # Two half-steps of the Gaussian bridge. Given the intermediate radius
    # r, the two spherical kernels both have concentration 2*k*r.
    for k in (.2,1.,3.,10.,30.):
        def integral(l):
            def integrand(r):
                return r*np.exp(-2*k*(r-1)**2)*ive(l+1,2*k*r)**2
            return quad(integrand,0,5+5/sqrt(k),epsabs=2e-14,limit=250)[0]
        den = integral(0)
        for l in range(7):
            close("radial decomposition",integral(l)/den,m(l,k),2.e-9)
            count += 1
    for lam in (.4,.9,2.,5.):
        limit = basis@np.exp(-degree/(2*lam))
        prev = 10.
        for h in (30,100,500,2000):
            values = np.array([m(l,h*lam)**h for l in ell])
            p = basis@values
            close("long product",w@p,1.)
            le(values[1],.5*w@np.abs(p-p[::-1]))
            le(.5*w@np.abs(p-p[::-1]),22*values[1])
            err = np.max(abs(p-limit))
            assert err < prev
            prev = err
            count += 1
    print(f"DM10–13,20  {count} spherical multipliers, bridge and profile checks")


def heat_entropy():
    n = 768
    theta = pi*np.arange(1,n+1)/(n+1)
    w = 2*np.sin(theta)**2/(n+1)
    z = np.cos(theta)
    ell = np.arange(55)
    degree = ell*(ell+2)
    basis = (ell+1)*np.sin(theta[:,None]*(ell+1))/np.sin(theta[:,None])
    c = .09
    count = 0
    for k in (.03,.2,.9,1.7,2.,3.,4.,7.,15.,30.):
        f = np.exp(k*(z-1))
        f /= w@f
        E = w@xlogy(f,f)
        I = w@(f*k**2*(1-z*z))
        # The Hessian of log f for a linear ambient tilt is -k*z*metric.
        J = w@(3*f*(k*z)**2)/4
        le(I/4+9/25*(I/4)**2,J)
        le(6*E+27/50*E**2,I)
        modes = np.array([m(l,k) for l in ell])
        for t in (.005,.025,.05,.1,.2,.5,1.,2.):
            q = basis@(modes*np.exp(-degree*t))
            assert q.min() > -1e-11
            q = np.maximum(q,0.)
            close("heat mass",w@q,1.)
            p = exp(-6*t)
            le(c*(w@xlogy(q,q)),p*c*E/(1+(1-p)*c*E))
            count += 1
    # Mixtures of exact heat times, cut the positive series at 512.
    for a,b,w0 in product((.05,.17,.4,.8),(.09,.3,.9),(0.,.23,.61,.99,1.)):
        rho = w0*exp(-3*a)+(1-w0)*exp(-3*b)
        g = w0/np.expm1(6*a)+(1-w0)/np.expm1(6*b)
        le(rho*rho/(1-rho*rho),g)
        series = 0.
        for j in range(1,513):
            l = int(sqrt(1+6*j)-1)
            term = w0*exp(-6*j*a)+(1-w0)*exp(-6*j*b)
            # DM25's last comparison is for vMF products, not general clocks.
            le(term,w0*exp(-l*(l+2)*a)+(1-w0)*exp(-l*(l+2)*b))
            series += term
        close("clock series",series,g)
        count += 1
    print(f"DM19–25     {count} Fisher, entropy contraction and mixture checks")


def trees():
    # Binary channels check the flow lower bound only, never the S^3 upper bound.
    def edge(g,x):
        return g if x is None else g*x/(1+g+x)
    def conduct(r,c=None):
        return edge(r*r/(1-r*r),c)
    def subtree(rates):
        # Root -> two hidden nodes -> four leaves.
        left = sum(conduct(r) for r in rates[2:4])
        right = sum(conduct(r) for r in rates[4:])
        return conduct(rates[0],left)+conduct(rates[1],right)
    signs = np.array(list(product((-1,1),repeat=6)))
    leaves = signs[:,[0,0,1,1]]*signs[:,2:]
    ids = ((leaves+1)//2)@np.array([8,4,2,1])
    count = 0
    for rates in product((.23,.56,.94),repeat=6):
        c = subtree(rates)
        law = np.bincount(ids,weights=np.prod((1+signs*np.array(rates))/2,axis=1),minlength=16)
        le(c/(1+c),tv(law,law[::-1]))
        # Recover the inverse variance directly by solving the least-squares problem.
        rmean = np.array(rates)[[0,0,1,1]]*rates[2:]
        L = np.array(list(product((-1,1),repeat=4)))/rmean
        close("flow expectations",law@L,np.ones(4))
        covariance = L.T@(law[:,None]*L)-1
        close("effective conductance",np.linalg.solve(covariance,np.ones(4)).sum(),c,3.e-9)
        count += 1
    for b in (2,3,5,9):
        for p in (.07,1/b,.62,.9):
            c = None
            for n in range(1,40):
                c = b*edge(p/(1-p),c)
                R = (1-p)*sum((b*p)**(-j) for j in range(1,n+1))
                close("regular recurrence",R*c,1.)
                if p == 1/b:
                    close("critical resistance",1/c,n*(1-p))
                count += 1
    for g,x in product((.03,1.,3.,20.),repeat=2):
        for y in (.02,.4,1.,3.,20.):
            tangent = edge(g,x)+x*(1+x)*(y-g)/(1+g+x)**2
            close("concavity",tangent-edge(y,x),x*(1+x)*(y-g)**2/((1+g+x)**2*(1+y+x)))
            le(edge(y,x),tangent)
            count += 1
    print(f"DM26–32     {count} flow, binary tree, regular tree and concavity checks")


def independent_paths():
    theta = np.arange(1,257)*pi/257
    z = np.cos(theta)
    w = 2*np.sin(theta)**2/257
    ell = np.arange(32)
    basis = (ell+1)*np.sin(theta[:,None]*(ell+1))/np.sin(theta[:,None])
    count = 0
    for V in (.05,.33,1.,2.):
        errors = []
        for n in (20,80,320,1280):
            u = sqrt(V/n)
            p = basis@(u**(ell*(ell+2)/3.))
            pminus = p[::-1]
            assert p.min() > 0
            ratio = np.log(p/pminus)
            moment = (w*p)@ratio
            variance = (w*p)@((ratio-moment)**2)
            err = abs(n*moment-8*V)+abs(n*variance-16*V)
            errors.append(err)
            close("first moment",(w*p)@z,u)
            le((w*p)@np.log(p),w@((p-1)**2))
            count += 1
        assert errors[-1] < errors[0]/20
    for h in (1000,10000,100000):
        for n in (2,10,1000):
            M = 3*h/log(n)
            k = M+6
            exponent = log(n)+2*h*log(m(1,k))
            le(abs(exponent),50*h/(M*M))
            count += 1
    print(f"DM33–35     {count} many-path likelihood and critical-window checks")


def direct_sum():
    # Tables indexed by Theta, A1,A2,A3, Z. Z depends only on Theta*Aj.
    def H(law,axes):
        out = law.sum(axis=tuple(i for i in range(law.ndim) if i not in axes))
        return entropy(out)
    def MI(law,a,b,c=()):
        a,b,c = map(set,(a,b,c))
        return H(law,a|c)+H(law,b|c)-H(law,a|b|c)-H(law,c)
    def dist(law,S):
        rem = tuple(i for i in range(1,5) if i not in S)
        return float(np.sum(np.abs(law[0].sum(axis=tuple(i-1 for i in rem))-
                                   law[1].sum(axis=tuple(i-1 for i in rem)))))
    checks = 0
    for bias in product((0.,.2,-.6,.9),repeat=3):
        for label in (lambda l: l[0], lambda l: np.prod(l),
                      lambda l: np.sign(sum(l)),lambda l: (l[1]+l[2])/2):
            law = np.empty((2,)*5)
            for ids in product((0,1),repeat=5):
                t,*a,z = 2*np.array(ids)-1
                l = t*np.array(a)
                law[ids] = .5*np.prod((1+l*bias)/2)*(1+z*label(l))/2
            close("joint mass",law.sum(),1.)
            close("label is neutral",MI(law,(0,),(4,)),0.)
            budget = MI(law,(4,),(1,2,3),(0,))
            for k in (1,2,3):
                fee, cost = 0.,0.
                for S in combinations((1,2,3),k):
                    ax = S+(4,)
                    d0,d1 = dist(law,S),dist(law,ax)
                    pre = MI(law,(0,),S)
                    post = MI(law,(0,),ax)
                    term = MI(law,(4,),S,(0,))
                    close("information difference",post,pre+term-MI(law,(4,),S))
                    le(phi(d1),post)
                    le(pre,log(2)*d0)
                    fee += max(0.,phi(d1)-log(2)*d0)
                    cost += term
                    checks += 1
                le(fee,cost)
                le(cost,comb(2,k-1)*budget)
    print(f"DM37–41     {checks} neutral-label information experiments")


def codes():
    parity = 0
    for n in range(1,10):
        for bitlist in product((-1,1),repeat=n+1):
            t,*a = bitlist
            L = [t*x for x in a]
            check = prod(L)
            assert check == prod((-t)*(-x) for x in a)
            for j,x in enumerate(a):
                assert x*check*prod(L[:j]+L[j+1:]) == t
                parity += 1
    covered = 0
    for n in range(1,25):
        for k in range(n//2+1):
            q = k/n
            ball = sum(comb(n,j) for j in range(k+1))
            le(exp(n*entropy([q,1-q]))/(n+1),comb(n,k))
            K = ceil(2**n*(n*log(2)+1)/ball)
            le(2**n*exp(-K*ball/2**n),exp(-1.))
            covered += 1
    # The length-7 Hamming code, one adjacent error for each nonzero syndrome.
    code = []
    def syndrome(x):
        s = 0
        for j in range(7):
            if (x >> j)&1:
                s ^= j+1
        return s
    for x in range(128):
        if syndrome(x) == 0:
            code.append(x)
    assert len(code) == 16
    losses = [0]*7
    for word in range(128):
        near = [v for v in code if (v^word).bit_count() <= 1]
        assert len(near) == 1
        for j in range(7):
            losses[j] += ((word^near[0]) >> j)&1
    assert losses == [16]*7
    print(f"DM42–45     {parity} same-field parity decodings, {covered} volume bounds,"
          " exact Hamming(7,4) covering")


def circle_labels():
    G = range(8)
    T = (0,1,4,5)
    reps = (0,2)
    lookup = {dsr.times(t,q):(i,q) for i,t in enumerate(T) for q in reps}
    assert len(lookup) == 8
    cases = 0
    for path in product(G,repeat=4):
        total = q = 0
        for x in path:
            a,q = lookup[dsr.times(q,x)]
            total = (total+a)%4
        assert dsr.word(path) == dsr.times(T[total],q)
        cases += 1
    # Triangular labels: condition on all public variables and check that
    # the residual angles are still a product. We use integer masses.
    table = defaultdict(lambda:defaultdict(int))
    for path in product(G,repeat=3):
        q = z = 0
        public = []
        private = []
        mass = 1
        for j,x in enumerate(path):
            a,q = lookup[dsr.times(q,x)]
            mass *= (j+1)*(x+1)+2
            z = int((a+z+q//2)%4 >= 2)
            public.append((q,z))
            private.append(a)
        table[tuple(public)][tuple(private)] += mass
    for cells in table.values():
        marg = [defaultdict(int) for _ in range(3)]
        den = sum(cells.values())
        for a,wt in cells.items():
            for j,t in enumerate(a):
                marg[j][t] += wt
        for a in product(range(4),repeat=3):
            assert cells.get(a,0)*den**2 == prod(marg[j][t] for j,t in enumerate(a))
    n = 8192
    theta = np.arange(-n//2,n//2)*2*pi/n
    z = np.cos(theta)
    tests = 0
    for a in (0.,.01,.5,1.,4.,20.,50.,150.,300.):
        f = np.exp(a*(z-1))
        f /= np.sum(f)
        B = n*max(f)
        le(B,4*sqrt(1+a))
        le(np.mean(abs(z)),f@abs(z))
        le(2/pi-1.e-7,f@abs(z))
        modes = np.array([m0 for m0 in abs(np.fft.fft(f))[:1024]])
        for power in (1.,1.1,2.,3.,8.,10.,33.,128.):
            le(2*np.sum(modes[1:]**(2*power)),15*B/sqrt(power))
            tests += 1
        for eps in (.5,.125,.05,.02,.01,.005,.001):
            k = int((2*eps)**(-.5))
            size = 2*int(np.sum(modes[1:]>=1-eps))+1
            le(k*(size-1)+1,4*B)
            tests += 1
        x = theta*sqrt(1+a)
        y = abs(x)/(1+abs(x))
        for K in (2,3,4,10,25,64,128):
            j = K//2
            v = np.floor(j*y)/j
            xr = np.sign(x)*v/(1-v)
            le(np.abs(x-xr),3*(1+abs(x))**2/K)
            err = np.sum(f*((x-xr)**2))/(1+a)
            le(err,150/((1+a)*K*K))
            tests += 1
    print(f"DM47–55a    {cases} adapted angle products, {len(table)} conditional partitions,"
          f" {tests} angle density, sumset and quantization bounds")


def staple_singular():
    count = 0
    for j in range(1,41):
        x = np.arange(1,25).reshape(6,4)+j/17
        S = np.sin(x**2+j)+np.cos(x*j/9)
        S[:,3] /= 1+15*j
        S /= np.linalg.norm(S,axis=1)[:,None]
        triples = list(combinations(range(6),3))
        vols = [max(0.,np.linalg.det(S[list(t)]@S[list(t)].T)) for t in triples]
        s = np.linalg.svd(S,compute_uv=False)
        close("three-row Cauchy-Binet",sum(vols),sum(prod(s[list(t)]**2)
              for t in combinations(range(4),3)))
        best = S[list(triples[np.argmax(vols)])]
        normal = np.linalg.svd(best,full_matrices=True)[2][-1]
        le(abs(S@normal),sqrt(20)*s[-1])
        q = np.sin(x[0])
        q /= np.linalg.norm(q)
        close("exact local recovery",np.linalg.lstsq(S,S@q,rcond=None)[0],q,2.e-8)
        count += 1
    print(f"DM55b–c     {count} six-staple singular-value and exact recovery tables")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean",action="store_true")
    args = parser.parse_args()
    text_check()
    geometry()
    branch_layout()
    iw()
    q8()
    spectrum()
    heat_entropy()
    trees()
    independent_paths()
    direct_sum()
    codes()
    circle_labels()
    staple_singular()
    dsr.dpl.controls()
    if args.lean:
        lean()
    print("DM          all finite checks passed")


if __name__ == "__main__":
    main()
