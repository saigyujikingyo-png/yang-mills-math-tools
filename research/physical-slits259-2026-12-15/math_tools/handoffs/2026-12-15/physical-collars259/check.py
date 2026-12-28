"""Offline checks for COL259. No project imports or production lattices."""
from collections import Counter
from fractions import Fraction
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 4e-10


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=TOL, atol=TOL)


def normalized(v):
    return v/v.sum()


def geometry():
    rng = np.random.default_rng(110259)
    layouts = arcs = guards = 0
    for n in (400, 997, 1024, 2411, 5121):
        for d in (40, 63, 85, n//4):
            q = (10*n+d-1)//d
            pt = [n*j//q for j in range(q+1)]
            sizes = np.diff(pt)
            assert min(sizes)*20 >= d and max(sizes)*8 <= d
            slot = np.repeat(np.arange(q), sizes)
            for _ in range(24):
                labels = np.zeros(n, dtype=int)
                pos = int(rng.integers(n))
                m = int(rng.integers(1, n//(2*d)+1))
                for j in range(2*m):
                    s, t = n*j//(2*m), n*(j+1)//(2*m)
                    for v in (s, *rng.integers(s, t-d+1, size=6)):
                        labels[(pos+int(v)) % n] = (j % 2)+1
                red, blue = (np.flatnonzero(labels == i) for i in (1, 2))
                blocksets = [set(slot[red]), set(slot[blue])]
                assert len(blocksets[0] | blocksets[1]) < q
                for a in blocksets[0]:
                    assert all((a+k) % q not in blocksets[1] for k in (-1, 0, 1))
                gaps = int(d//4)
                filled = np.zeros(n, dtype=int)
                for j in range(0, 2*m, 2):
                    s, t = n*j//(2*m), n*(j+1)//(2*m)
                    affected = [i for i in range(s,t) if labels[(pos+i) % n] == 1]
                    start, end = min(affected)-gaps, max(affected)+gaps
                    assert end-start >= d//3
                    assert end-start <= n-d//3
                    indices = (pos+np.arange(start, end)) % n
                    assert np.all(filled[indices] == 0)
                    filled[indices] = j+1
                    assert all(i in range(start+1, end) for i in affected)
                    arcs += 1
                assert np.all(filled[red] > 0) and np.all(filled[blue] == 0)
                for a in range(1, 2*m+1, 2):
                    idx = np.flatnonzero(filled == a)
                    for side in (-d//3, d//3):
                        margin = (idx+side) % n
                        assert np.all(np.isin(filled[margin], (0, a)))
                        assert not np.any(labels[margin] == 2)
                layouts += 1
                guards += len(sizes)
    print("COL  cyclic layouts, red intervals, block sizes", layouts, arcs, guards)


def table(p):
    domain = set(range(p.ndim))
    cache = {}

    def H(indices):
        key = frozenset(indices)
        if key not in cache:
            w = p.sum(axis=tuple(domain-key)).ravel()
            cache[key] = -float(w @ np.log(w))
        return cache[key]

    def I(a, b, s=frozenset()):
        return H(a|s)+H(b|s)-H(s)-H(a|b|s)
    return H, I


def rings():
    rng = np.random.default_rng(220259)
    balances = near = strict = 0
    for n in (6, 7, 8, 9):
        whole = set(range(2*n))

        def arc(l, r, private=False):
            return ({2*(t % n) for t in range(l,r)}
                    | {2*(t % n)+1 for t in range(l+private, r+1-private)})

        for _ in range(3):
            seed = rng.lognormal(0., 2., size=(2,)*(2*n))
            p = normalized(sum(seed.transpose(np.roll(np.arange(2*n), 2*j)) for j in range(n)))
            H, I = table(p)
            entropy = [H(arc(0,j)) for j in range(n)]
            assert max(np.diff(entropy, 2)) <= TOL
            for h in range(1, (n-2)//2+1):
                mid = n//2+h
                U, V = arc(h, mid-h), arc(mid, n)
                cap = I(U, V)
                for a in range(2*h+1,n):
                    A, W = arc(0,a,True), arc(a,n)
                    F = arc(h,a-h)
                    X, Y = arc(0,h,True), arc(a-h,a,True)
                    assert F|X|Y == A and A|W == whole and not A&W
                    assert W|X|Y|F == whole
                    G = H(F)+H(W)-H(whole)+2*(H(whole)-H(whole-X))
                    penalty = I(X,Y,F|W)
                    close(I(F,W), G+penalty)
                    assert G <= cap+TOL
                    strict += int(penalty > 1e-7)
                    balances += 1
                    for _ in range(4):
                        B = {i for i in W if rng.random() < .55}
                        S = W-B
                        K = S|F
                        cost = I(X,Y|B,K)+I(Y,X|B,K)
                        close(cost, I(X|Y,B,K)+I(X,Y,K)+penalty)
                        close(I(A,B,S), I(F,B,S)+I(X|Y,B,K))
                        assert I(A,B,S) <= cap+cost+TOL
                        near += 1
    # Stationary positive law on independent antipodal pairs.
    n = 8
    bits = np.indices((2,)*n)
    p = normalized(np.prod(np.where(bits[:4] == bits[4:], 7., 1.), axis=0))
    H,I = table(p)
    J = set(range(n))
    U, V = {1,2,3}, {5,6,7}
    G = H(U)+H(V)-H(J)+2*(H(J)-H(J-{0}))
    excess = I(U,V)-G
    close(excess, math.log(2)+(math.log(1/8)+7*math.log(7/8))/8)
    assert excess > .3 and strict > 0
    print("COL  entropy balances, two-collar splits, strict gap terms, excess",
          balances, near, strict, f"{excess:.12g}")


def axial():
    rng = np.random.default_rng(330259)
    entries = totals = 0
    for shape in ((4,5,6,7), (5,6,5,8), (4,7,5,9)):
        def shift(u, i=3, s=1):
            return np.roll(u,-s,axis=i)

        for _ in range(15):
            noise = rng.integers(-6,7,size=(4,)+shape)
            chi = rng.integers(0,7,size=shape)
            def curl(v,i,j):
                return shift(v[j],i)-v[j]-shift(v[i],j)+v[i]
            A = [curl(noise,3,j) for j in range(4)]
            a = [x-shift(x,3,-1) for x in A]
            assert not np.any(a[3])
            for i in range(4):
                for j in range(i+1,4):
                    g = curl(noise,i,j)
                    D = shift(g)-g
                    lap = D-shift(D,3,-1)
                    assert np.array_equal(lap, curl(a,i,j))
                    g1, c1 = shift(g), shift(chi)
                    flux = chi**2*g*lap
                    rhs = -chi**2*D**2-(c1**2-chi**2)*g1*D
                    assert int(flux.sum()) == int(rhs.sum())
                    prod = curl([chi**2*y for y in a],i,j)
                    err = ((shift(chi,i)**2-chi**2)*shift(a[j],i)
                           -(shift(chi,j)**2-chi**2)*shift(a[i],j))
                    assert np.array_equal(prod, chi**2*lap+err)
                    entries += g.size
                    totals += 1
    print("COL  second-difference components, weighted sums", entries, totals)


def paths():
    rows = faces = anchors = 0
    for h in range(2,18):
        ny, nz = 2*h+1,h+3
        cells = [(y,z) for y in range(ny) for z in range(nz)]
        tree = {(y,z) for y,z in cells if y % h == z % h == 0}
        load = Counter()

        def known(key):
            line, t, y, z = key
            if line == 0:
                return t < h-1 or (y,z) in tree
            return t in (0,h)

        def rectangle(w, edge):
            nonlocal rows, faces
            bd = Counter()
            for l,t,y,z in w:
                yy, zz = ((y+(l==1)) % ny, (z+(l==2)) % nz)
                bd[0,t,y,z] += 1
                bd[l,t+1,y,z] += 1
                bd[0,t,yy,zz] -= 1
                bd[l,t,y,z] -= 1
                load[l,t,y,z] += 1
            unknown = {k: v for k,v in bd.items() if v and not known(k)}
            assert list(unknown) == [edge] and abs(unknown[edge]) == 1
            assert len(set(w)) == len(w) <= 2*h*h
            rows += 1
            faces += len(w)

        read = set()
        for y,z in sorted(tree):
            if read:
                assert min(abs(y-u)+abs(z-v) for u,v in read) <= h
            read.add((y,z))
            anchors += 1
        for y,z in cells:
            for l in (1,2):
                for j in range(1,h):
                    rectangle([(l,t,y,z) for t in range(j)], (l,j,y,z))
            if (y,z) in tree:
                continue
            y0, z0 = y-y%h, z-z%h
            line = [(1,u,z0) for u in range(y0,y)]+[(2,y,v) for v in range(z0,z)]
            rectangle([(l,t,u,v) for t in range(h) for l,u,v in line], (0,h-1,y,z))
        assert max(load.values()) <= h*h+h
    print("COL  filled loops, signed plaquette incidences, mesh sites", rows, faces, anchors)


def noise_and_exponents():
    # S^3 Haar marginal of the real component, Chebyshev quadrature of kind two.
    points = 8191
    theta = math.pi*np.arange(1,points+1)/(points+1)
    weights = 2*np.sin(theta)**2/(points+1)
    close(weights.sum(),1.)
    samples = 0
    for h in (1,2,4,8,16,32):
        for l in range(19):
            beta = (2**l)*h**4
            a = beta/h**4
            mass = float(weights @ np.exp(-2*a*(1-np.cos(theta))))
            assert 0 < mass*a**1.5 < .3
            close(1.5*(math.log(beta)-math.log(a)), 6*math.log(h))
            samples += 1
    # Exponents with respect to M; use exact rationals.
    e = Fraction(1,11)
    assert -2*e == 9*e-1
    assert 5*e+5-Fraction(240,40) == Fraction(-6,11)
    assert 5*e+28-240 < -2*e
    assert 2*e/240 == Fraction(1,1320)
    assert 2*e/240-Fraction(1,2000) > Fraction(1,5000)
    print("COL  Haar comparison integrals, exponent checks", samples, 5)



def log_law(p):
    n = p.ndim
    domain = set(range(n))
    cache = {}

    def lp(subset):
        key = frozenset(subset)
        if key not in cache:
            cache[key] = np.log(p.sum(axis=tuple(domain-key), keepdims=True))
        return cache[key]

    def density(a, b, s=frozenset()):
        return lp(a|b|s)+lp(s)-lp(a|s)-lp(b|s)
    return lp, density


def anchors():
    rng = np.random.default_rng(440259)
    closures = markov = candidates = projections = 0
    unnormalized = 0
    for q in (6,7,8,9):
        domain = set(range(q))
        patterns = [x for x in product(range(3),repeat=q)
                    if 1 in x and 2 in x and all(x[i-1]*x[i] != 2 for i in range(q))]
        for _ in range(3):
            p = normalized(rng.lognormal(0.,1.8,size=(2,)*q))
            alpha = normalized(rng.lognormal(0.,1.5,size=p.shape))
            lp, ip = log_law(p)
            la, ia = log_law(alpha)
            cycle = sum(lp({j,(j-1)%q})-lp({(j-1)%q}) for j in domain)
            unnormalized += int(abs(np.exp(cycle).sum()-1) > 1e-15)
            ell, opposite, sums = [], [], []
            peak = np.zeros_like(p)
            altpeak = peak.copy()
            mxloss = peak.copy()
            def E(a):
                return float((p*a).sum())
            for j in range(q):
                z = [{(j+i)%q} for i in range(q)]
                logQ = lp(z[0]|z[1]).copy()
                for i in range(2,q):
                    logQ = logQ+lp(z[i]|z[i-1]|z[0])-lp(z[0]|z[i-1])
                Q = np.exp(logQ)
                close(Q.sum(),1.)
                lq, iq = log_law(Q)
                L = lp(domain)-logQ
                ell.append(L)
                seam = ip(z[0],z[-2])
                triangle = ip(z[0],z[-2],z[-1])
                cs = [ip(z[0],z[i],z[i-1]) for i in range(2,q-1)]
                opposite.append(seam)
                sums.append(triangle+sum(cs))
                for cost in (seam,triangle,*cs):
                    mxloss = np.maximum(mxloss,-cost)
                    close(E(np.exp(-cost)),1.)
                close(ip(z[0],z[-1])-ip(z[0],z[-1],z[-2]), seam-triangle)
                close(L, lp(domain)-cycle+seam-sums[-1])
                markov_err = 0.
                for i in range(3,q):
                    B = set().union(*z[1:i-1])
                    S = z[i-1]|z[0]
                    err = E(ip(z[i], B, S))
                    expanded = E(ip(domain-(B|S), B, S))
                    assert err <= expanded+TOL
                    markov_err += err
                    markov += 1
                close(markov_err,E(L))
                for sgn in (-1,1):
                    opposite_cost = E(ip(z[0],z[2*sgn],z[sgn]))
                    guard = E(ip(z[2*sgn]|z[sgn],z[-sgn]))
                    small = E(ip(z[0],domain-(z[-1]|z[0]|z[1]),z[-1]|z[1]))
                    assert opposite_cost <= small+guard+TOL
                closures += 1
                for x in patterns:
                    if x.index(0) != j:
                        continue
                    A,B,S = ({k for k in domain if x[k] == label} for label in (1,2,0))
                    close(iq(A,B,S),0.)
                    c = ip(A,B,S)
                    peak = np.maximum(peak,c)
                    altpeak = np.maximum(altpeak,ia(A,B,S))
                    x1,x2,y = [lp(v)-lq(v) for v in (A|S,B|S,S)]
                    close(c,L+y-x1-x2)
                    close([E(np.exp(t)) for t in (-x1,-x2,y-L)], np.ones(3))
                    z1,z2,r = [la(v)-lp(v) for v in (A|S,B|S,S)]
                    w = la(domain)-lp(domain)
                    close(ia(A,B,S),c+w+r-z1-z2)
                    close([float((alpha*np.exp(t)).sum()) for t in (-z1,-z2,r-w)], np.ones(3))
                    candidates += 1
                    projections += 6
            high = np.maximum(0.,np.maximum.reduce(ell))
            upper = (np.maximum(0.,ell[0])+np.maximum(0.,sums[0])+
                     sum(np.maximum(0.,s) for s in opposite)+(q-1)*mxloss)
            assert np.max(high-upper) <= TOL
            assert E(mxloss) <= 1+math.log(q*(q-1))+TOL
            assert E(peak) <= 2*E(high)+3*(1+math.log(3*len(patterns)))+TOL
            for t in (.15,1.,2.,5.,10.,20.):
                assert p[peak > 2*high+3*t].sum() <= 3*len(patterns)*math.exp(-t)+TOL
                bad = altpeak > peak+2*np.maximum(w,0.)+4*t
                assert alpha[bad].sum() <= 3*len(patterns)*math.exp(-t)+TOL
    # Check the unnormalized cycle explicitly on a positive exchangeable binary law.
    # Transition eigenvalues are 1 and (1-2p)^2.
    q = 6
    bits = np.indices((2,)*q)
    q0 = np.where(bits == 0, 7/8, 1/8)
    p = (np.prod(q0, axis=0)+np.prod(1-q0,axis=0))/2
    lp, _ = log_law(p)
    cycle = sum(lp({j,(j-1)%q})-lp({(j-1)%q}) for j in range(q))
    close(np.exp(cycle).sum(),1+(9/16)**q)
    print("COL  anchor products, Markov costs, choices, likelihood projections, nonunit products",
          closures,markov,candidates,projections,unnormalized)


def manuscript():
    data = (HERE/"README.md").read_text(encoding="utf-8")
    labels = re.findall(r"\\tag\{COL(\d+)\}",data)
    assert list(map(int, labels)) == list(range(1, 25))
    refs = re.findall(r"\]\(([^)]+)\)", data)
    for ref in refs:
        assert (HERE / ref.split("#")[0]).is_file(), ref
    print("COL  numbered displays, local references",len(labels),len(refs))


NAMES = """
expandSide chainBound chainSplit twoCollars gapPair cancelGaps slideOne slideMany
balancedFloor balancedCut secondShift squareShift cutoffCost absorbGradient
lineCauchy lineAverage rowProjection anchorCharge compareKernel incidenceBound
dualTest fourErrors blockSum factorCost scalePowers guardInsert triangleClose
terminalTerm anchorCompare negativeSum conditionalProduct projectionCost
projectIntegral tailUnion tiltTransfer permutationFlux pivotSign guardedDensity
""".split()


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required")
    path = HERE/"Audit.lean"
    source = path.read_text(encoding="utf-8")
    assert len(set(NAMES)) == len(NAMES) == 38
    assert re.findall(r"^theorem (\w+)",source,re.M) == NAMES
    assert re.findall(r"^#print axioms Collars259\.(\w+)$",source,re.M) == NAMES
    env = dict(os.environ,LEAN_PATH=os.pathsep.join(map(str,libs)))
    run = subprocess.run(["elan","run",release,"lean","-j2","-DwarningAsError=true",str(path)],
                         stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env=env)
    print(run.stdout,end="")
    run.check_returncode()
    declared = re.findall(r"'Collars259\.(\w+)' depends on axioms: \[([^\]]+)\]",run.stdout)
    declared.extend((key,"") for key in re.findall(
        r"'Collars259\.(\w+)' does not depend on any axioms",run.stdout))
    assert sorted(key for key,_ in declared) == sorted(NAMES)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _,ax in declared)
    print("COL  verified declarations and axiom lists",len(declared))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]) or not __debug__:
        sys.exit("Use python3 -IB check.py [--lean] with assertions enabled")
    manuscript()
    geometry()
    rings()
    axial()
    paths()
    noise_and_exponents()
    anchors()
    if "--lean" in sys.argv:
        lean()
    print("COL259 checks passed")

