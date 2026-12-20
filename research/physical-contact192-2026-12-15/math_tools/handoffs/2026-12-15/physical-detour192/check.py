"""Deterministic tests of DD on fixed finite inputs. No production chain or file output."""
import argparse
from fractions import Fraction as F
import importlib.util
from itertools import combinations, product
from math import asin, comb, exp, log, pi, prod, sqrt
import os
from pathlib import Path
import re
import subprocess

for env_name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[env_name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("dsr", HERE.parent/"physical-string190/check.py")
dsr = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(dsr)
close, le = dsr.close, dsr.le


def text_check():
    s = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{DD(\d+\w*)\}", s)
    assert tags == [str(j) for j in range(1, 22)]+["21a"]+[str(j) for j in range(22,36)], tags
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
    print(f"Text        {len(tags)} DD labels, {len(links)} relative links")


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
    assert len(names) == len(set(names)) == 56
    assert names == re.findall(r"^#print axioms (\w+)", source, re.M)
    result = subprocess.run(["elan", "run", version, "lean", "-j1",
                             "-DwarningAsError=true", str(f)], cwd=HERE,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    rows = re.findall(r"'Detour192\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    rows += [(n, "") for n in re.findall(
        r"'Detour192\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(n for n, _ in rows) == sorted(names), result.stdout
    for n, used in rows:
        assert not used or set(used.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, n
    print(f"Lean        {len(names)} finite theorems, 4.32.0, one thread, standard axioms only")


def gp(a, b):
    """Unit quaternions as scalar and vector. All products preserve order."""
    s, x, y, z = a
    t, u, v, w = b
    return np.array([s*t-x*u-y*v-z*w, s*u+t*x+y*w-z*v,
                     s*v+t*y+z*u-x*w, s*w+t*z+x*v-y*u])


def qi(a):
    return a*np.array([1., -1., -1., -1.])


def unit(n):
    a = np.arange(1., 5.)
    q = np.sin((n+.791)*a**1.41) + np.cos((n+.4)**1.21/(a+.23))
    return q/np.linalg.norm(q)


def frame_lift(v, w):
    # SO(3) matrix with the first two anchor directions as prescribed.
    z = np.cross(v[1:], w[1:])
    if not np.any(z):
        return None
    x = v[1:]/np.linalg.norm(v[1:])
    z /= np.linalg.norm(z)
    R = np.stack([x, np.cross(z, x), z], axis=1)
    # Recover the lift by a rank-one projector. Its sign is deliberately free.
    G = np.empty((4,4))
    G[0,0] = 1+np.trace(R)
    G[0,1:] = G[1:,0] = [R[2,1]-R[1,2], R[0,2]-R[2,0], R[1,0]-R[0,1]]
    G[1:,1:] = R+R.T+(1-np.trace(R))*np.eye(3)
    q = G[np.argmax(np.diag(G))]
    return q/np.linalg.norm(q)


def torus_steps(x, a, dims, shift=1):
    y = list(x)
    y[a] = (y[a]+shift) % dims[a]
    return tuple(y)


def annular_geometry():
    # Project only y,z translations. Keep all four edge types, including the
    # two distinct loops at each corner in this projection.
    def step(x,a):
        return (x[0]+int(a==0),x[1]+int(a==1))
    def kind(x,a,box):
        y = step(x,a)
        if any(min(x[k],y[k])<lo or max(x[k],y[k])>hi
               for k,(lo,hi) in enumerate(box)):
            return "outside"
        if any(x[k]==y[k] and x[k] in bounds for k,bounds in enumerate(box)):
            return "wall"
        assert any(all(lo<z[k]<hi for k,(lo,hi) in enumerate(box)) for z in (x,y))
        return "inside"
    inner = ((0,4),(0,5))
    dist = lambda x:max(0,-x[0],x[0]-4,-x[1],x[1]-5)
    cases = corners = cross = 0
    for h in (1,2,3):
        outer = ((-h,4+h+1),(-h-1,5+h+2))
        points = list(product(*(range(lo-1,hi+2) for lo,hi in outer)))
        for box in (inner,outer):
            wall = {(x,a) for x,a in product(points,range(4)) if kind(x,a,box)=="wall"}
            perimeter = 2*sum(hi-lo for lo,hi in box)
            assert len(wall)==3*perimeter
            for x in product(*box):
                assert {(x,2),(x,3)} <= wall
                corners += 2
            if box==outer:
                assert min(dist(x) for x,a in wall)==h
        for x,(a,b) in product(points,combinations(range(4),2)):
            f = ((x,a),(step(x,a),b),(step(x,b),a),(x,b))
            roles = [{kind(y,j,box) for y,j in f} for box in (inner,outer)]
            assert all(not {"inside","outside"} <= r for r in roles)
            if "inside" in roles[0]:
                assert roles[1]=={"inside"}
            for axis in (2,3):
                d = [dist(y) for y,j in f if j==axis]
                if d:
                    assert len(d)==2 and abs(d[0]-d[1])<=1
                    hits = [r for r in range(h) if sum(v<=r for v in d)%2]
                    assert len(hits)<=1
                    if hits:
                        assert sorted(d)==[hits[0],hits[0]+1]
                        cross += 1
            cases += 1
    assert cross>0
    print(f"DD3,7       {cases} rectangular face layouts, {corners} corner edges,"
          f" {cross} radial crossings")


def anchor_angles():
    # Keep the common rotation independent of both polar angles. The third
    # angle is between the imaginary unit directions, including obtuse pairs.
    count = 0
    for a,g,p in product((.31,1.,2.7),(.2,1.8,3.05),
                         (1.e-6,.4,1.1,2.4,pi-1.e-6)):
        sa,sg,sp = np.sin([a,g,p])
        ca,cg,cp = np.cos([a,g,p])
        u = np.array([ca,sa,0.,0.])
        v = np.array([cg,sg*cp,sg*sp,0.])
        h = unit(count+37)
        x,y = (gp(gp(h,z),qi(h)) for z in (u,v))
        relative = np.arctan2(np.linalg.norm(np.cross(x[1:],y[1:])),x[1:]@y[1:])
        close("relative angle",relative,p)
        lift = frame_lift(x,y)
        for measured,expected in ((x,u),(y,v)):
            close("oriented anchor",gp(gp(qi(lift),measured),lift),expected,1.e-8)
        J = np.array([[-sa,ca,0,0,0,0,0,0], [0,0,0,0,-sg,cg*cp,cg*sp,0],
                      [0,0,0,0,0,-sg*sp,sg*cp,0]])
        close("forward angular metric",J@J.T,np.diag([1.,1.,sg*sg]))
        count += 1
    x = np.array([0.,1.,0.,0.])
    for y in (x,-x,np.array([1.,0.,0.,0.])):
        assert frame_lift(x,y) is None and frame_lift(y,x) is None
    print(f"DD23,28     {count} relative angles and metrics, degenerate anchors excluded")


def frames():
    # The intrinsic 3-torus has axes perimeter, y, z.
    cells = 0
    for dims in ((4,4,4),(6,8,4),(8,4,6)):
        nodes = list(product(*(range(d) for d in dims)))
        step = lambda x,a,d=1: torus_steps(x,a,dims,d)
        root = lambda x: tuple(t-t%2 for t in x)
        edges = list(product(nodes,range(3)))
        block = [x for x in nodes if root(x) == x]
        U = {e:unit(3+j*2) for j,e in enumerate(edges)}
        H = {x:unit(3771+j*3) for j,x in enumerate(nodes)}
        V = {(x,a):gp(gp(H[x],U[x,a]),qi(H[step(x,a)])) for x,a in edges}
        def encode(Y):
            tree = set()
            G = {}
            for x in nodes:
                if root(x) == x:
                    G[x] = np.array([1.,0.,0.,0.])
                else:
                    a = max(j for j in range(3) if x[j]%2)
                    t = step(x,a,-1)
                    tree.add((t,a))
                    G[x] = gp(G[t],Y[t,a])
            Z = {(x,a):gp(gp(G[x], Y[x,a]),qi(G[step(x,a)])) for x,a in edges}
            fixed = set(tree)
            lifts = {}
            anchors = []
            for x in block:
                ab = [(step(x,a),0) for a in (1,2)]
                assert not tree.intersection(ab)
                anchors += ab
                fixed.update(ab)
                lifts[x] = frame_lift(*[Z[e] for e in ab])
            Q = {(x,a):gp(gp(qi(lifts[root(x)]),Z[x,a]),lifts[root(step(x,a))])
                 for x,a in edges}
            vals, signs, ids = [], {}, []
            for e in tree:
                close("fixed tree", Q[e], [1.,0.,0.,0.])
            for j in range(0,len(anchors),2):
                u,v = Q[anchors[j]],Q[anchors[j+1]]
                close("anchor frame",[u[2],u[3],v[3]],0.)
                assert u[1] > 0 and v[2] > 0
                vals.extend([np.arccos(u[0]), np.arccos(v[0]), np.arctan2(v[2],v[1])])
            for e in edges:
                if e in fixed:
                    signs[e] = 1
                    continue
                q = Q[e]
                i = np.argmax(np.abs(q))
                ids.append(i)
                ratios = np.delete(q,i)/q[i]
                vals.extend(ratios)
                signs[e] = 1 if q[i]>0 else -1
                close("chart inverse",signs[e]*np.insert(ratios,i,1.)/
                      sqrt(1+ratios@ratios),q)
            assert len(vals) == 6*len(nodes)
            faces = []
            for x in nodes:
                for a,b in combinations(range(3),2):
                    key = [(x,a),(step(x,a),b),(step(x,b),a),(x,b)]
                    faces.append(prod(signs[e] for e in key))
            periods = []
            for a in range(3):
                periods.append(prod(signs[(tuple(t if j==a else 0 for j in range(3)),a)]
                                    for t in range(dims[a])))
            return np.array(vals),ids,faces,np.array(periods),signs
        vals,ids,faces,periods,base = encode(U)
        def bins(values, K):
            angle_count = 3*len(block)
            bounded = np.r_[values[:angle_count]/pi,(1+values[angle_count:])/2]
            assert np.all((0 <= bounded) & (bounded <= 1))
            return np.minimum(K-1,np.floor(bounded*K)).astype(int)
        for axes in ((),(1,),(2,),(1,2)):
            for positions in product(*(range(dims[j]) for j in axes)):
                cuts = dict(zip(axes,positions))
                Y = {(x,j):q*(-1 if x[j]==cuts.get(j) else 1) for (x,j),q in V.items()}
                v,b,p,t,z = encode(Y)
                close("local gauge charts",v,vals)
                for K in (1,8,317):
                    assert np.array_equal(bins(v,K),bins(vals,K))
                assert ids == b and p == faces
                assert tuple(t*periods) == tuple(-1 if j in axes else 1 for j in range(3))
                if axes:
                    a = axes[0]
                    assert t[a] == -periods[a]
                    for j in set(range(3))-{a}:
                        assert (t[j]*t[a] == periods[j]*periods[a] if j in axes
                                else t[j] == periods[j])
                # Adjust the three periods, then solve the center coboundary.
                r = {(x,j):z[x,j]*base[x,j]*(-1 if j in axes and x[j]==dims[j]-1 else 1)
                     for x,j in edges}
                vertex = {nodes[0]:1}
                for x in nodes[1:]:
                    j = next(j for j in range(3) if x[j])
                    y = step(x,j,-1)
                    vertex[x] = r[y,j]*vertex[y]
                assert all(vertex[x]*vertex[step(x,j)] == r[x,j] for x,j in edges)
                assert all(vertex[x]==vertex[root(x)] for x in nodes)
                cells += len(nodes)
    print(f"DD23–25     {cells} oriented sites, noncommuting frames, bins and periods")


def character_powers():
    # Laurent coefficients on diag(z,1/z) independently identify every
    # coefficient of each SU(2) tensor power, including the parity restriction.
    counts = {0:1}
    for n in range(33):
        assert all((k-n)%2 == 0 for k in counts)
        assert sum((k+1)*v for k,v in counts.items()) == 2**n
        for j in range(-n,n+1):
            obtained = sum(v for k,v in counts.items() if k>=abs(j) and (k-j)%2 == 0)
            assert obtained == (comb(n,(n+j)//2) if (n+j)%2 == 0 else 0)
        counts = {k:counts.get(k-1,0)+counts.get(k+1,0)
                  for k in range((n+1)%2,n+2,2)}
    print("DD6         33 SU(2) tensor powers checked as exact Laurent polynomials")


def parity_sheets():
    # Two transverse tracks. Toggle boundaries of all elementary 3-cubes.
    cases = 0
    for L in (3,4):
        for h in (1,2):
            # Coordinates (radial, y modulo L, transverse).
            def face(x,a,b):
                return (x,min(a,b),max(a,b))
            def inc(x,a):
                return torus_steps(x,a,(h+1,L,2))
            cubes = []
            for j,c in product(range(h),range(L)):
                x = (j,c,0)
                cubes.append({face(v,(a+1)%3,(a+2)%3)
                              for a in range(3) for v in [x,inc(x,a)]})
            for ribbons in product([0,1],repeat=2):
                base = {face((j,c,z),0,1) for j,c,z in product(range(h),range(L),range(2))
                        if ribbons[z]}
                for mask in range(1 << len(cubes)):
                    s = set(base)
                    for i,C in enumerate(cubes):
                        if (mask >> i) & 1:
                            s ^= C
                    bd = set()
                    for x,a,b in s:
                        bd ^= {(x,a),(inc(x,a),b),(inc(x,b),a),(x,b)}
                    assert all(x[0] in (0,h) and a != 0 for x,a in bd)
                    for c in range(L):
                        eta = sum(x[0]==0 and x[1]==c and a==1 for x,a in bd)%2
                        assert eta == sum(ribbons)%2
                        for j in range(h):
                            assert sum(face((j,c,z),0,1) in s for z in range(2))%2 == eta
                        assert len(s) >= h*L*eta
                    cases += 1
    print(f"DD6–7       {cases} mod-two surfaces, including transverse deformations")


def q8_integral():
    # A periodic strip of L ordered plaquettes. Every radial Q8-valued edge
    # is summed exactly. beta=log 2; multiplying each weight by 2 gives integers.
    checked = odd = 0
    for L in range(3,7):
        for r in range(16):
            outer = [(j*j+3*j+r) % 8 for j in range(L)]
            inner = [(2*j*j+r*j+5) % 8 for j in range(L)]
            if r%2 == 0:
                for y in (outer,inner):
                    y[-1] = dsr.inv(dsr.word(y[:-1])) ^ (4 if r%4==0 and y is inner else 0)
            def weight(j,a,b):
                loop = dsr.word([outer[j],b,dsr.inv(inner[j]),dsr.inv(a)])
                return 2 << dsr.real(loop) if dsr.real(loop)>=0 else 1
            tables = [np.array([[weight(j,a,b) for b in range(8)] for a in range(8)],
                               dtype=np.int64) for j in range(L)]
            flip = [t[:,np.arange(8)^4] for t in tables]
            def trace(T):
                z = T[0]
                for f in T[1:]:
                    z = z@f
                return int(np.trace(z))
            pos = trace(tables)
            neg = trace([flip[0]]+tables[1:])
            if pos != neg:
                odd += 1
            for j in range(L):
                assert trace(tables[:j]+[flip[j]]+tables[j+1:]) == neg
            for idx in product((-1,1),repeat=L):
                v = trace([t+s*f for t,f,s in zip(tables,flip,idx)])
                if len(set(idx)) == 1:
                    assert v == 2**(L-1)*(pos+idx[0]*neg)
                else:
                    assert v == 0
                checked += 1
            bias = F(pos-neg,pos+neg)
            close("real strip odds",np.tanh(log(pos/neg)/2),float(bias))
            if pos != neg:
                le(2*min(pos,neg)/max(pos,neg),-log(abs(float(bias))))
    assert odd
    print(f"DD4–7       {checked} ordered Q8 character sectors, {odd} nonzero odd integrals")


def path_table():
    cases = bins = 0
    for m,n in product(range(1,6),(2,3,4)):
        for j in range(1,5):
            rows = np.arange(1,n+1)
            marginal = rows**(j/5)
            marginal /= marginal.sum()
            kernels = []
            for l in range(m):
                t = 2*rows[:,None]+(1+j)*rows[None,:]+l+j/3
                plus = np.exp(np.cos(t)*j)
                minus = np.exp(np.sin(t*1.33)*j)
                A = (plus+minus)/(plus+minus).sum(axis=1,keepdims=True)
                b = (plus-minus)/(plus+minus)
                close("face odds",b,np.tanh(np.log(plus/minus)/2))
                kernels.append((A,b))
            # Paths indexed here from outermost to innermost, all increments.
            states = np.array(list(product(range(n),repeat=m+1)))
            signs = np.array(list(product((-1.,1.),repeat=m)))
            p = marginal[states[:,0]]
            B = np.empty((len(p),m))
            for l,(A,b) in enumerate(kernels):
                wind = states[:,l],states[:,l+1]
                p *= A[wind]
                B[:,l] = b[wind]
            close("neutral weights",p.sum(),1.)
            true = np.prod((1+B[:,None,:]*signs[None,:,:])/2,axis=2)
            close("increment law",true.sum(axis=1),1.)
            bprod = np.prod(B,axis=1)
            close("increment parity",true@np.prod(signs,axis=1),bprod)
            R = np.abs(bprod)
            le(R,true.max(axis=1))
            f = np.log((1+B)/(1-B))
            hit = R>=.001
            le(2*np.sum(np.exp(-np.abs(f[hit])),axis=1),-np.log(R[hit]))
            outer_bias = np.sin(1.2*rows)
            pk = marginal
            d = pk*outer_bias
            odd = np.eye(n)
            for A,b in kernels:
                pk = pk@A
                d = d@(A*b)
                odd = odd@(A*b)
            di = np.linalg.norm(d,1)
            le(di,p@R)
            close("true final defect",
                  np.bincount(states[:,-1], p*bprod*outer_bias[states[:,0]],minlength=n),d)
            for t in (.01,.1,.3,.5,.9):
                z = np.abs(odd/pk[None,:])>t
                H = z[states[:,0],states[:,-1]]
                mass = (np.abs(odd)*z*marginal[:,None]).sum()
                le(mass,(p*H)@R)
                le(mass-.01,(p*H*(R>=.01))@true.max(axis=1))
            # Integrate the law over a uniform reference inside each bin,
            # then measure the loss under the original inhomogeneous path law.
            for size in (1,2,n):
                block_id = (states % size)@(size**np.arange(m+1))
                def collect(a):
                    block = np.zeros((size**(m+1),a.shape[1]))
                    np.add.at(block,block_id,a)
                    return block[block_id]
                pred = collect(true)/collect(np.ones((len(p),1)))
                fitted = collect(true*p[:,None])/collect(p[:,None])
                exact = p[:,None]*true
                smoothed = collect(exact)/collect(np.ones((len(p),1)))
                close("reference smoothing",smoothed.sum(),1.)
                e = np.abs(exact-smoothed).sum()/2
                tv = lambda aa,bb: np.abs(aa-bb).sum(axis=1)/2
                le(p@tv(true,fitted),2*e)
                le(smoothed.sum(axis=1)@tv(true,fitted),2*e)
                le(p@tv(true,pred),4*e)
                best = np.argmax(pred,axis=1)
                decoded = true[np.arange(len(p)),best]
                le(di-8*e,p@decoded)
                le(di-.01-8*e,(p*(R>=.01))@decoded)
                bins += size**(m+1)
            cases += len(p)
    print(f"DD4–5,21    {cases} neutral chains and {bins} simultaneous prediction cells")


def weighted(C,p,q):
    return np.sqrt(p)[:,None]*C/np.sqrt(q)[None,:]


def svd(A):
    return np.linalg.svd(A,compute_uv=False)


def transfer():
    volume = powers = traces = projections = 0
    for n in (3,5,8,11):
        x = np.arange(n)
        for m in (1,2,3,5,7):
            for seed in range(1,6):
                p = 1+(x*seed+1)%5
                p = p/p.sum()
                prob = [p]
                R,S = np.eye(n),np.eye(n)
                mats = []
                for j in range(m):
                    t = (x[:,None]+1)*(x[None,:]+3)+j*seed
                    A = np.exp(np.cos(t)**2)+np.roll(np.eye(n),j,axis=1)*n
                    A /= A.sum(axis=1,keepdims=True)
                    b = np.sin(.73*t+seed)*.91
                    B = A*b
                    prob.append(prob[-1]@A)
                    mats.append(weighted(B,prob[-2],prob[-1]))
                    R,S = R@A,S@B
                full = weighted(S,p,prob[-1])
                expected = np.eye(n)
                for mat in mats:
                    le(svd(mat)[0],1.)
                    expected = expected@mat
                close("weighted composition",expected,full)
                X = np.block([[R+S,R-S],[R-S,R+S]])/2
                Y = weighted(X,np.tile(p,2)/2,np.tile(prob[-1],2)/2)
                C = np.roll(np.eye(2*n),n,axis=0)
                close("odd trace",np.trace((np.eye(2*n)-C)@Y.T@Y)/2,
                      np.linalg.norm(full)**2)
                traces += 1
                u,s,_ = np.linalg.svd(full)
                spec = np.array([svd(mat) for mat in mats])
                for r in range(1,n+1):
                    E = u[:,:r]
                    product_value = 1.
                    for mat in mats:
                        Z = mat.T@E
                        le(svd(Z),svd(mat)[:r])
                        product_value *= prod(svd(Z))
                        E = np.linalg.qr(Z,mode="reduced")[0]
                    close("same subspace",product_value,prod(s[:r]))
                    le(product_value, np.prod(spec[:,:r]))
                    volume += 1
                for k in range(1,m+1):
                    t = (spec**(2*k)).sum(axis=1)
                    for J in combinations(range(m),k):
                        le(s@s,prod(t[j] for j in J)**(1/k))
                        powers += 1
                # Compression on each wall uses the original marginal weights.
                for size in (1,2,n-1,n):
                    cols = np.eye(size)[x%size]
                    Q = [weighted(cols,p,p@cols) for p in prob]
                    Q = [v@v.T for v in Q]
                    left = np.eye(n)
                    loc = 0.
                    app = np.eye(n)
                    for k,q in enumerate(Q):
                        if k:
                            app = app@mats[k-1]
                            left = left@mats[k-1]
                        close("orthogonal bins",q@q,q)
                        loc += np.linalg.norm(left@(np.eye(n)-q))
                        app = app@q
                    le(np.linalg.norm(full-app),loc)
                    projections += 1
    print(f"DD8–22      {volume} common subspace products, {powers} selected powers,"
          f" {traces} twisted traces, {projections} projected chains")


def row_bounds():
    # Centered rows over characters on a binary cube. Each row has n identical
    # copies and both signs, so a_i=1/(2n) obeys the required square budget.
    runs = 0
    for n in (8,16,32,64,128):
        x = np.arange(n)
        H = np.array([[(-1)**int(j&k).bit_count() for j in x] for k in x])
        close("orthogonal rows",H@H.T,n*np.eye(n))
        count = 2*n*n
        for seed in range(1,6):
            # Nonuniform neutral input, arbitrary recurrent orientation signs.
            p = 1+(x*seed)%4/10
            p = p/p.sum()
            alpha = .73+.03*seed
            b = .91-.04*np.sin(x[:,None]+x[None,:]+seed)
            b *= (1-2*((x[:,None]+x[None,:])%3==0))
            A = .94*np.roll(np.eye(n),seed,axis=1)+.06/n
            nu = p@A
            K = np.block([[A*(1+b),A*(1-b)],[A*(1-b),A*(1+b)]])/2
            rho = np.tile(p,2)/2
            sigma = np.tile(nu,2)/2
            C = np.roll(np.eye(2*n),n,axis=0)
            common = (np.eye(2*n)-C)/2
            signs = np.concatenate([H,-H],axis=1)
            rows = (1+alpha*signs)*rho
            eta_m = rows@common
            eta_0 = eta_m@K
            d = np.abs(eta_0).sum(axis=1)
            delta = .98*min(d)
            G0,Gm = eta_0.T@eta_0,eta_m.T@eta_m
            fp_side = np.max(d[:,None]**2*(rho+np.abs(eta_m)),axis=0).sum()/(2*n)
            C0 = max(1.,abs(G0).sum(),abs(Gm).sum(),fp_side)
            lam = sigma+np.abs(G0).sum(axis=1)/C0
            lam /= lam.sum()
            J = np.diag(np.sqrt(sigma/lam))
            odd = weighted(K@common,rho,sigma)
            for keep in (n,n//2,n-1):
                w = keep
                B = eta_0[:keep]/np.sqrt(w*lam)
                AA = rows[:keep]/np.sqrt(w*rho)
                close("A K J",AA@odd@J,B)
                le(delta**2,np.sum(B**2))
                le(svd(B)[0]**2,2*C0/w)
                le(np.sum(AA**2),count*C0/(delta**2*w))
                cut = int(delta**2*w/(4*C0))
                if cut:
                    le(delta**2/2,np.sum(svd(B)[cut-1:]**2))
                    le(delta**2/2,2*np.sum(AA**2)*svd(odd)[cut-1]**2)
                for alpha_tail in (1/64, .5, 1., 4.):
                    T = alpha_tail*delta**2*w/C0
                    k = (K@common)/sigma
                    small = k*(np.abs(k)<=T)
                    core = rows[:keep]@small
                    le((core**2*sigma).sum(),C0*T)
                    tail = abs(k)*(np.abs(k)>T)
                    weighted_tail = (rho[:,None]*tail*sigma).sum()
                    le(delta*w,sqrt(C0*T*w)+w*weighted_tail)
                    le(T*weighted_tail,np.sum(odd**2))
                    runs += 1
    print(f"DD9–20      {runs} covariance, posterior, rank and signed odd-tail tests")


def selected_marginals():
    # Positive part before projection, with an exactly cancelling signed
    # marginal. All weights here are synthetic rationals, not Wilson estimates.
    diff = ((1,-1),(-3,3))
    mass = [sum(max(0,x) for x in row) for row in diff]
    assert mass==[1,3] and sum(max(0,sum(row)) for row in diff)==0
    # Two neutral states, each with two orientations. A change in the prior
    # alters the reference density in the Hilbert-Schmidt integral.
    kernel = [[F(1+int(i==j)*4+int(i%2==j%2),10) for j in range(4)]
              for i in range(4)]
    for row in kernel:
        assert sum(row)==1
    center = lambda i:(i+2)%4
    mu = [F(m,2*sum(mass)) for m in mass]*2
    nu = [sum(p*row[j] for p,row in zip(mu,kernel)) for j in range(4)]
    assert sum(mu)==sum(nu)==1 and nu != [F(1,4)]*4
    k = [[x/nu[j] for j,x in enumerate(row)] for row in kernel]
    odd = [[(row[j]-row[center(j)])/2 for j in range(4)] for row in k]
    hs = twisted = wrong = F(0)
    for i in range(4):
        assert sum(abs(x)*p for x,p in zip(odd[i],nu))<=1
        assert sum(mu[j]*abs(odd[j][i]) for j in range(4))<=1
        for j in range(4):
            assert k[center(i)][j]==k[i][center(j)]
            assert odd[i][j]==-odd[center(i)][j]
            hs += mu[i]*nu[j]*odd[i][j]**2
            # Bayes reversal uses the selected joint law, not the ordinary one.
            rev = mu[i]*kernel[i][j]/nu[j]
            twisted += rev*(kernel[i][j]-kernel[i][center(j)])/2
            wrong += 4*mu[i]*((kernel[i][j]-kernel[i][center(j)])/2)**2
    assert hs==twisted and hs!=wrong
    print(f"DD15–21     selected odd trace {hs}, ordinary denominator would give {wrong}")



def signed_rank():
    count = 0
    for n,m in product((4,8,16,32),(4,6,10,32)):
        x = np.arange(n//2)[:,None]
        y = np.arange(m//2)[None,:]
        for j in (1,3,5):
            R = .1+np.exp(np.sin((x+y*.93+j)**1.8)*j)
            S = R*np.cos(y-1.23*x+j/2)
            A = np.block([[R+S,R-S],[R-S,R+S]])/(4*R.sum())
            p,q = A.sum(axis=1),A.sum(axis=0)
            ref = p[:,None]*q[None,:]
            odd = .5*(A-np.roll(A,m//2,axis=1))/ref
            assert np.all(abs(odd)@q <= 1+1.e-10)
            assert np.all(p@abs(odd) <= 1+1.e-10)
            U,s,Vh = np.linalg.svd(odd,full_matrices=False)
            for r in (0,1,2,3):
                for factor in (-.5,.9,1.2):
                    approx = factor*(U[:,:r]*s[:r])@Vh[:r]
                    err = (ref*abs(odd-approx)).sum()
                    for L in (.3,.7,1.,2.,4.,7.):
                        H = abs(odd)>L
                        le(H@q,1/L)
                        le(p@H,1/L)
                        le((ref*abs(odd)*H).sum(),err+r/L)
                        count += 1
    print(f"DD21a       {count} signed approximations, including zero and negative rows")


def curvature():
    # Tilted S^3 probability and the original-edge score identity.
    levels = np.linspace(-1.,1.,257)
    tests = 0
    z = np.cos(pi*np.arange(1,1025)/1025)
    for k in (0.,.1,.5,1.,2.,4.,8.,16.,32.,64.,128.,256.):
        p = (1-z*z)*np.exp(k*(z-1))
        p /= p.sum()
        fisher = (p@(1-z*z))*k*k
        close("Fisher by parts",fisher,3*k*(p@z))
        le(fisher/4,9*(k/6)/2)
        for a,b in product((0,1,2),(.01,.1,1.,2.,3.)):
            t = (levels+.999999)/2
            theta = min(.1,k/500)+b*t
            u = np.sin(theta)**a
            close("square affinity identity",
                  2*(np.mean(u*u)-np.mean(u)*np.sqrt(np.mean(u*u))),
                  np.mean((u-np.sqrt(np.mean(u*u)))**2))
            le(np.mean((u-np.sqrt(np.mean(u*u)))**2),2*np.var(u))
            for power in (1,2):
                w = np.sin(np.clip(theta,0,pi))**power
                w /= w.sum()
                g = np.sin(k*theta)
                val = w@((g-w@g)**2)
                le(val,b*b*(w@(k*np.cos(k*theta))**2)+1.e-8)
                tests += 1
    for n in (1,2,10,100,1000):
        x = np.sin(np.array([1.,2.,3.])*n)
        chart = np.r_[1.,x]
        L = np.linalg.norm(chart)
        v = (np.eye(4)-np.outer(chart,chart)/L**2)[:,1:]/L
        close("projective jacobian",sqrt(np.linalg.det(v.T@v)),L**-4)
        le(svd(v)[0],1.)
    print(f"DD26–28     {tests} Fisher, angular cell, affinity and chart checks")


def controls():
    dsr.dpl.controls()
    for k in (1,3):
        c1,c2,c3 = 1/np.tanh(pi*np.arange(1,4)/32)
        assert c1*c3>0 and 0<(4*c1*c3/(c1+c3)**2)**k<1 and c2>0
    # Gaussian transfer: uniform angles integrate sign disagreement exactly
    # up to endpoint rounding, and the positive gap is kept fixed.
    ang = 2*pi*(np.arange(65536)+.5)/65536
    for t in (.005,.015,.1,.5,1.,1.5,2.,4.):
        r = exp(-.72*t)
        s = sqrt(1-r*r)
        u = np.cos(ang)
        v = r*u+s*np.sin(ang)
        close("Gaussian optimal sign",np.mean(np.sign(u*v)),2*asin(r)/pi,1.e-4)
        for x,y in product((.05,.5,1.,3.),repeat=2):
            close("Gaussian sign odds",((y+r*x)**2-(y-r*x)**2)/(2*s*s),
                  2*r*x*y/(1-r*r))
    print("DD34        gapped Gaussian with the sign and the neutral channel separated")



def gapped_table():
    checks = 0
    for n in (2,4,8,16,32):
        H = np.array([[(-1)**int(u&v).bit_count() for u in range(n)] for v in range(n)])
        C = np.roll(np.eye(2*n),n,axis=0)
        U = np.ones_like(C)/(2*n)
        eye = np.eye(2*n)
        def T(t):
            return exp(-.7*t)*(eye-U)+U
        assert 2*n*n*F(1,2*n)**2 == F(1,2)
        for a in (.1,.7,.95):
            eta = np.concatenate([H,-H],axis=1)*a/(2*n)
            close("paired covariance",abs(eta.T@eta).sum(),a*a)
            P = U[:n]+eta
            P2 = U[:n]-eta
            close("paired center",P@C,P2)
            # A full extra path depends on its first state through the same
            # conditional transition; check the stronger leading-state test.
            small = n<=8
            if small:
                test = (np.einsum("ia,ib,ic->abc",P,eta,eta)+
                        np.einsum("ia,ib,ic->abc",P2,eta,eta))/2
                close("side information",abs(test).sum(),a*a)
            for t in (.1,.5,1.,2.5,4.):
                r = exp(-.7*t)
                close("table transfer",T(t/3)@T(2*t/3),T(t))
                close("per-row variation",abs(eta@T(t)).sum(axis=1),a*r)
                odd = T(t)@(eye-C)/2
                close("table odd rank",svd(odd),np.r_[np.full(n,r),np.zeros(n)])
                close("table odd return",np.trace(odd@odd.T),n*r*r)
                checks += n
    print(f"DD35        {checks} gapped character rows, side information and trace scale")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean",action="store_true")
    args = parser.parse_args()
    text_check()
    annular_geometry()
    anchor_angles()
    frames()
    character_powers()
    parity_sheets()
    q8_integral()
    path_table()
    transfer()
    row_bounds()
    selected_marginals()
    signed_rank()
    curvature()
    controls()
    gapped_table()
    if args.lean:
        lean()
    print("DD          all finite checks passed")


if __name__ == "__main__":
    main()

