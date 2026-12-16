"""Local finite checks for ME. Python 3 + NumPy, no external inputs or output files."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
from itertools import combinations, product
from math import ceil, exp, log, log2, sqrt
from fractions import Fraction
import numpy as np


def same(a, b, tol=3e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            lead = row.bit_length()
            if lead not in pivots:
                pivots[lead] = row
                break
            row ^= pivots[lead]
    return len(pivots)


def boundary(cell, sizes):
    """Even coordinates are vertices, odd coordinates are open intervals."""
    for i, u in enumerate(cell):
        if u & 1:
            for step in (-1, 1):
                yield cell[:i] + ((u + step) % sizes[i],) + cell[i+1:]


def chain_ranks(cells, common, sizes):
    v, e, f = cells
    fixed = common[1]
    assert fixed <= e
    parent = {x: x for x in v}

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for edge in fixed:
        a, b = boundary(edge, sizes)
        parent[root(b)] = root(a)
    vertices = {p: j for j, p in enumerate(sorted({root(x) for x in v}))}
    idx = {p: j for j, p in enumerate(sorted(e-fixed))}
    grad = []
    for edge in idx:
        a, b = boundary(edge, sizes)
        grad.append((1 << vertices[root(a)]) ^ (1 << vertices[root(b)]))
    def face_rows():
        for square in sorted(f):
            bits = check = 0
            for edge in boundary(square, sizes):
                assert edge in e
                if edge not in fixed:
                    k = idx[edge]
                    bits ^= 1 << k
                    check ^= grad[k]
            assert check == 0
            if bits:
                yield bits
    r0 = binary_rank(grad)
    r1 = binary_rank(face_rows())
    return len(idx)-r0-r1, idx, r1, face_rows


def extension_ranks(i, extra=False):
    """Compute the *image* of flat fields on the left in the whole shell."""
    centers = [8*j for j in range(i)]
    tcoords = [0, 1, 2, 3, 29, 30, 31]
    xcoords = sorted({(a+h) % 32 for a in centers[:-1]
                      for h in [-3, -2, -1, 1, 2, 3]} |
                     {(centers[-1]+h) % 32 for h in [-3, 3]} |
                     (set(centers[:-1]) | ({12, 23} if extra else set()) | {16}))
    if extra:
        tcoords = [0,1,2,3,16,29,30,31]
    if i == 4:
        # No new cut can be hit besides the three old cuts.
        xcoords = sorted({(a+h) % 32 for a in centers[:-1] for h in [-2,-1,1,2]} |
                         (set(centers[:-1]) | ({12, 23} if extra else set()) | {16}))

    def marks(grid):
        # In doubled coordinates, for a circle of circumference 64.
        return sum(([2*a, (a+b) % 64] for a, b in zip(grid, grid[1:]+[grid[0]+32])), [])
    times, xs = marks(tcoords), marks(xcoords)
    sizes = [len(times)] + [len(xs)]*3

    def mask(x, radius):
        return sum(1 << j for j, a in enumerate(centers)
                   if abs((x-2*a+32) % 64-32) <= radius)
    # Radix-16 blocks for strict inner, outer, and fixed membership.
    masks = [mask(x, 1) + (mask(x, 4) << 4) + (mask(x, 6) << 8) for x in xs]
    old = (1 << (i-1))-1
    allbits = (1 << i)-1
    fixed, shell, left, cap = [[set(), set(), set()] for _ in range(4)]
    for x, y, z in product(range(len(xs)), repeat=3):
        s = (x & 1)+(y & 1)+(z & 1)
        if s > 2:
            continue
        mm = masks[x] | masks[y] | masks[z]
        spatial = (mm >> 4) & old == old
        inner = mm & old == old
        known = i != 4 and (mm >> 8) & allbits == allbits
        if not (spatial or known):
            continue
        for k, t in enumerate(times):
            n = s+(k & 1)
            if n > 2:
                continue
            d = min(t, 64-t)
            c = known and d <= 6
            core = spatial and d <= 4
            p = k, x, y, z
            if c:
                fixed[n].add(p)
            if core or c:
                left[n].add(p)
                if c or not (inner and d < 2):
                    shell[n].add(p)
            if t == 4 and spatial:
                cap[n].add(p)
    empty = [set() for _ in range(3)]
    d_cap = chain_ranks(cap, empty, sizes)[0]
    d_k, ids_k, rk = chain_ranks(shell, fixed, sizes)[:3]
    d_t, ids_t, rt, rows_t = chain_ranks(left, fixed, sizes)
    outside = sum(1 << n for e, n in ids_t.items() if e not in ids_k)
    r_new = binary_rank(row & outside for row in rows_t())
    obstruction = rt-r_new-rk
    if i == 1:
        # Without the given connecting slab, the two end tori can disagree.
        a = [{p for p in layer if 2 <= min(times[p[0]], 64-times[p[0]]) <= 4} for layer in left]
        b = [{p for p in layer if min(times[p[0]], 64-times[p[0]]) <= 4} for layer in left]
        da, ia, ra = chain_ranks(a, empty, sizes)[:3]
        db, ib, rb, rows = chain_ranks(b, empty, sizes)
        missing = sum(1 << n for e, n in ib.items() if e not in ia)
        assert (da, db, rb-ra-binary_rank(x & missing for x in rows())) == (6, 3, 3)
    return d_cap, d_k, d_t, obstruction, len(ids_k), len(ids_t), rk, rt, r_new


def geometry():
    want = [(3, 0, 0, 0), (3, 0, 0, 0), (7, 7, 7, 0), (0, 0, 0, 0)]
    dimensions = [(26,34,22,29,7), (8868,9905,6612,7480,868),
                  (23904,24450,17220,17688,468), (11952,12000,8214,8256,42)]
    for i, w in enumerate(want, 1):
        ans = extension_ranks(i)
        assert ans == w+dimensions[i-1], (i,ans,w)
        print("F2 cap/shell/left/cokernel, eK/eT/rK/rT/rnew", i, ans)
    assert extension_ranks(3, True)[:4] == want[2]
    print("F2 refinement, no fixed first-room slab gives obstruction 3")


# Unit quaternions, active multiplication. Only positive oriented links stored.
ONE = (1., 0., 0., 0.)
rng = np.random.default_rng(151081)


def mul(a, b):
    w,x,y,z = a
    s,u,v,t = b
    return (w*s-x*u-y*v-z*t, w*u+x*s+y*t-z*v,
            w*v-x*t+y*s+z*u, w*t+x*v-y*u+z*s)


def inv(a):
    return (a[0], -a[1], -a[2], -a[3])


def length(v):
    return sqrt(sum(x*x for x in v))


def norm2(a, b=ONE):
    return sum((x-y)**2 for x, y in zip(a, b))


def power(q, t):
    v = length(q[1:])
    if v < 1.e-15:
        return ONE
    a = t*np.arctan2(v, q[0])
    return (float(np.cos(a)),) + tuple(float(x*np.sin(a)/v) for x in q[1:])


def random_q(small=0.):
    q = rng.normal(size=4)
    if small:
        q *= small
        q[0] = 1.
    return tuple((q/np.linalg.norm(q)).tolist())


def gauge(g, a, h):
    return mul(mul(g, a), inv(h))


def step(a, k):
    return a[:k] + (a[k]+1,) + a[k+1:]


class Tube:
    def __init__(self, R):
        self.R = R
        self.n = n = (R+1, R, R+1)
        self.beta = 1.e9*R**4
        self.trials = (1, R+2)
        self.m = 2*R+3
        self.pts = list(product(*(range(u+1) for u in n)))
        self.rim = {a for a in self.pts if any(x in (0, N) for x, N in zip(a, n))}
        self.edges = [(a, step(a, k)) for a in self.pts for k in range(3) if a[k] < n[k]]
        self.sides = {e for e in self.edges if all(x in self.rim for x in e)}
        self.plaq = [(a,k,l) for a in self.pts for k,l in combinations(range(3), 2)
                      if a[k] < n[k] and a[l] < n[l]]
        self.one = {a: ONE for a in self.pts}
        self.cached_frames = {}

    def sample(self, rough=False):
        y, v = [[],[]], [[],[]]
        for r in range(2):
            g = [{a: ONE if a in self.rim else random_q() for a in self.pts}
                 for _ in range(self.m+1)]
            for z in range(self.m+1):
                def original():
                    return random_q(0. if rough else self.beta**(-.5))
                y[r].append({(a,b): y[0][z][a,b] if r and (a,b) in self.sides
                             else gauge(g[z][a], original(), g[z][b]) for a,b in self.edges})
                if z < self.m:
                    v[r].append({a: v[0][z][a] if r and a in self.rim
                                 else gauge(g[z][a],original(),g[z+1][a]) for a in self.pts})
        # Re-express vertical links, without changing the horizontal coordinates.
        f = self.frames(y)
        u = [[{a: gauge(f[r][z][a], v[r][z][a], f[r][z+1][a]) for a in self.pts}
              for z in range(self.m)] for r in range(2)]
        return y, u

    def align(self, pair, size):
        # Sort the two low slices, never their adjusted versions.
        h = [self.one, self.one]
        r = int(tuple(pair[0][e] for e in self.edges) > tuple(pair[1][e] for e in self.edges))
        if pair[0] == pair[1]:
            return h, [0]*4
        A, B = pair[r], pair[1-r]
        g = {p: ONE for p in self.rim}
        boxes = []
        for n in self.n:
            count = 1 if size == self.R else n//size
            cuts = [j*n//count for j in range(count+1)]
            boxes.append([(x,x) for x in cuts] + list(zip(cuts,cuts[1:])))
        counts = [0]*4
        for dim in range(4):
            for box in product(*boxes):
                active = [k for k,(a,b) in enumerate(box) if a!=b]
                if len(active) != dim:
                    continue
                if any(a==b and a in (0,n) for (a,b),n in zip(box,self.n)):
                    continue
                vertices = list(product(*(range(a,b+1) for a,b in box)))
                rim = [v for v in vertices if any(v[k] in box[k] for k in active)]
                inside = [v for v in vertices if v not in g]
                assert set(vertices) == set(rim) | set(inside) and len(vertices)==len(rim)+len(inside)
                if not inside:
                    continue
                counts[dim] += 1
                if dim==0:
                    g[inside[0]]=ONE
                    continue
                def local_frame(links):
                    out = {}
                    for v in vertices:
                        a = tuple(x for x,_ in box)
                        p = ONE
                        for k in active:
                            while a[k] < v[k]:
                                b = step(a,k)
                                p = mul(p,links[a,b])
                                a = b
                        out[v] = p
                    return out
                P, Q = local_frame(A),local_frame(B)
                boundary = np.array([gauge(P[v],g[v],Q[v]) for v in rim])
                # A finite subset of the dense pole sequence suffices in these tests.
                poles = np.array([row/np.linalg.norm(row) for row in map(np.array,product((-1,0,1),repeat=4))
                                  if np.any(row)])
                pole = poles[np.argmin(np.max(boundary @ poles.T,axis=0))]
                vec = pole-np.eye(4)[0]
                H = np.eye(4)
                if length(vec)>1.e-10:
                    H -= 2*np.outer(vec,vec)/np.dot(vec,vec)
                y = boundary @ H
                assert np.max(y[:,0]) < 1.-1.e-5
                chart = y[:,1:] / (1.-y[:,:1])
                rim_xy = np.array(rim)
                distance = lambda x: np.max(abs(rim_xy-x),axis=-1)
                dd = np.maximum(1,distance(rim_xy[:,None,:]))
                lips = np.max(abs(chart-chart[:,None,:])/dd[:,:,None],axis=(0,1))
                for v in inside:
                    z = np.min(chart+distance(v)[:,None]*lips,axis=0)
                    val = np.dot(z,z)
                    lift = H @ np.array([val-1,*(2*z)])/(1+val)
                    g[v] = gauge(inv(P[v]),lift,inv(Q[v]))
                # Check the extension in the chart and in the two original frames.
                for a in vertices:
                    for k in active:
                        if a[k] == box[k][1]:
                            continue
                        b = step(a,k)
                        lu = gauge(P[a],g[a],Q[a])
                        lv = gauge(P[b],g[b],Q[b])
                        assert sqrt(norm2(lu,lv)) <= 2*length(lips)+2.e-12
                        err = sqrt(norm2(A[a,b],gauge(g[a],B[a,b],g[b])))
                        path_error = sqrt(norm2(gauge(P[a],A[a,b],P[b])))
                        path_error += sqrt(norm2(gauge(Q[a],B[a,b],Q[b])))
                        assert abs(err-sqrt(norm2(lu,lv))) <= path_error+2.e-12
        assert set(g)==set(self.pts)
        h[1-r] = g
        return h,counts

    def frames(self, x):
        g = [[self.one]*(self.m+1) for _ in range(2)]
        for t in self.trials:
            pair = [u[t] for u in x]
            key = tuple(tuple(u[e] for e in self.edges) for u in pair)
            if key not in self.cached_frames:
                self.cached_frames[key] = self.align(pair,self.R)[0]
            h = self.cached_frames[key]
            for r in range(2):
                g[r][t] = h[r]
        return g

    def effective(self, x):
        g = self.frames(x)
        return [[x[r][z] if z not in self.trials else
                 {(a,b): gauge(g[r][z][a], x[r][z][a,b], g[r][z][b]) for a,b in self.edges}
                 for z in range(self.m+1)] for r in range(2)]

    def temporal(self, x, u, t):
        h = self.effective(x)
        T = [[self.one] for _ in range(2)]
        for r in range(2):
            for i in range(self.R):
                T[r].append({a: mul(T[r][i][a], u[r][t+i][a]) for a in self.pts})
        Y = [[{(a,b): gauge(M[a],h[r][t+i][a,b],M[b]) for a,b in self.edges}
              for i,M in enumerate(T[r])] for r in range(2)]
        return T,Y

    def change(self, state, t):
        x, u = state
        T, Y = self.temporal(x,u,t)
        D = {e: mul(Y[1][0][e],inv(Y[0][0][e])) for e in self.edges}
        xx, uu = [list(v) for v in x], [list(v) for v in u]
        for r in range(2):
            xx[r][:t+1], uu[r][:t] = x[1-r][:t+1], u[1-r][:t]
            for i in range(1, self.R):
                M = T[r][i]
                xx[r][t+i] = {}
                for a,b in self.edges:
                    d = power(D[a,b], (1-2*r)*(1-i/self.R))
                    out = gauge(inv(M[a]), mul(d, Y[r][i][a,b]), inv(M[b]))
                    if (a,b) in self.sides:
                        assert norm2(out, x[r][t+i][a,b]) < 1.e-23
                    xx[r][t+i][a,b] = out
        return xx, uu

    @staticmethod
    def square(x, p):
        a,k,l = p
        b,c = step(a,k),step(a,l)
        d = step(b,l)
        return mul(mul(x[a,b],x[b,d]),inv(mul(x[a,c],x[c,d])))

    def actions(self, state):
        x, u = state
        y = self.effective(x)
        h, v = np.zeros(self.m+1), np.zeros(self.m)
        for r in range(2):
            for z in range(self.m+1):
                h[z] += .5*self.beta*sum(norm2(self.square(y[r][z], p)) for p in self.plaq)
                if z < self.m:
                    v[z] += .5*self.beta*sum(
                        norm2(mul(y[r][z][a,b],u[r][z][b]),
                              mul(u[r][z][a],y[r][z+1][a,b])) for a,b in self.edges)
        out = {}
        for t in self.trials:
            out[t] = sum(h[t+1:t+self.R])+sum(v[t:t+self.R])
        return sum(h)+sum(v)-sum(out.values()), out, h, v

    def regular(self, state, new_state, t, before, after):
        R, beta = self.R, self.beta
        _, Y = self.temporal(*state, t)
        _, Z = self.temporal(*new_state, t)
        d2 = max(norm2(Y[0][0][e],Y[1][0][e]) for e in self.edges)
        A = 2*np.arcsin(min(1.,sqrt(d2)/2))
        strips = {}
        for r in range(2):
            for p in self.plaq:
                a,k,l = p
                if k == 0:
                    key = a[1:],l
                    strips[key] = strips.get(key,0.)+.5*beta*norm2(self.square(Y[r][0],p))
        K = max(1.,max(strips.values())/R,before[2][t]/R**3,before[1][t]/R**4)
        assert A <= 128*sqrt(K)*R/sqrt(beta)
        assert A < .1
        assert after[1][t] <= 1.e7*K*R**4
        old_v, new_v = [sum(w[3][t:t+R]) for w in (before,after)]
        assert new_v <= 2*old_v + beta*(2*len(self.edges))*A*A/R + 1.e-5
        for r in range(2):
            for i in range(1,R):
                d = (1-i/R)
                for p in self.plaq:
                    a,k,l = p
                    b,c = step(a,k),step(a,l)
                    e4 = [(a,b),(a,c),(b,step(b,l)),(c,step(c,k))]
                    arg = [self.square(s,p) for s in
                           (Z[r][i],Y[r][i],Y[1-r][0],Y[r][0])]
                    error = length([v-w-d*(u-s) for v,w,u,s in zip(*arg)])
                    variation = sum(sqrt(norm2(Y[r][i][e],Y[r][0][e])) for e in e4)
                    assert error <= 4*A*A + 4*A*variation + 2.e-12
        return K,A


def same_state(first, second):
    for a,b in zip(first, second):
        for x,y in zip(a,b):
            for u,v in zip(x,y):
                assert max(norm2(u[k],v[k]) for k in u) < 1.e-21


def glued_slices():
    t = Tube(9)
    proto = [{a: ONE if a in t.rim else random_q() for a in t.pts} for _ in range(2)]
    tests = []
    for sigma in (.1, .01):
        x = []
        for r in range(2):
            g = proto[r]
            x.append({(a,b): x[0][a,b] if r and (a,b) in t.sides
                      else gauge(g[a],random_q(sigma),g[b]) for a,b in t.edges})
        u, count = t.align(x,3)
        v, other = t.align(x[::-1],3)
        assert all(c>0 for c in count) and count==other
        assert all(norm2(u[r][a],v[1-r][a]) < 1.e-24 for r in range(2) for a in t.pts)
        assert all(u[r][a]==ONE for r in range(2) for a in t.rim)
        delta = max(sqrt(norm2(*[gauge(u[r][a],x[r][a,b],u[r][b]) for r in range(2)]))
                    for a,b in t.edges)
        assert delta <= 2+1.e-12
        tests.append(round(delta,6))
    print('S3 coarse-cell extensions of dimensions 0..3',count,'maximum chord errors',tests)


def tube_checks():
    n, rejected, taylor = 0, 0, 0
    for R in (2,3,4):
        tube = Tube(R)
        for rough in (False, True):
            state = tube.sample(rough)
            before = tube.actions(state)
            for t in tube.trials:
                next_state = tube.change(state,t)
                same_state(tube.change(next_state,t), state)
                same_state(tube.change(tuple(a[::-1] for a in state), t),
                           tuple(a[::-1] for a in next_state))
                after = tube.actions(next_state)
                same(before[0], after[0], 2.e-9)
                # Compare all stopped and continued factors. Work on the log scale.
                for k in tube.trials:
                    a = before[1][k]
                    b = after[1][k]
                    c = tube.actions(tube.change(state,k))[1][k]
                    d = tube.actions(tube.change(next_state,k))[1][k]
                    if k == t:
                        same((a,c), (d,b), 2.e-9)
                        assert abs(a-c) > 1.e-5
                        rejected += int(c > a)
                    else:
                        same((a,c), (b,d), 2.e-9)
                    same(max(a,c), max(b,d), 2.e-9)
                if not rough:
                    tube.regular(state,next_state,t,before,after)
                    taylor += 2*(R-1)*len(tube.plaq)
                n += 1
    assert 0 < rejected <= n
    print("noncommuting SU(2) block exchanges",n,"positive costs",rejected,
          "interior square remainders",taylor)


def wall_grids():
    """Build the actual induced mesh in several non-dyadic grids."""
    tested = 0
    for n,d,h in ((9,3,0),(10,5,1),(12,6,1),(14,7,2)):
        wall = lambda j: min(j % d, d-j % d) <= h
        pts = [x for x in product(range(n),repeat=4) if any(map(wall,x))]
        pset = set(pts)
        edges = []
        for x in pts:
            for k in range(4):
                y = x[:k]+((x[k]+1) % n,)+x[k+1:]
                if y in pset:
                    edges.append((x,y))
        off = list(map(int,rng.integers(0,n,size=4)))
        for l in range(ceil(log2(n))+1):
            marks = [j*n//(1 << l) for j in range((1 << l)+1)]
            owner = [i for i in range(1 << l) for _ in range(marks[i+1]-marks[i])]
            idx = {p: tuple(owner[(x-j) % n] for x,j in zip(p,off)) for p in pts}
            parent = {p:p for p in pts}
            def rt(p):
                while parent[p] != p:
                    parent[p] = parent[parent[p]]
                    p = parent[p]
                return p
            for p,q in edges:
                if idx[p] == idx[q]:
                    parent[rt(p)] = rt(q)
            assert len({rt(p) for p in pts}) == len(set(idx.values()))
            assert sum(owner[x]!=owner[(x+1)%n] for x in range(n)) <= 1 << l
            tested += len(set(idx.values()))
    print("connected induced dyadic mesh rectangles",tested)
    seams = 0
    for d, h in ((9,1),(12,1),(17,2),(27,3)):
        positions = range(-(d//2),d-d//2)
        count = 0
        for cross in product(positions, repeat=3):
            for k in range(4):
                a = cross[:k]+(positions.stop-1,)+cross[k:]
                b = step(a,k)
                if any(min(x % d,(-x) % d)<=h for x in a+b):
                    assert any(abs(x)<=h for x in cross)
                    count += 1
        assert count == 4*(d**3-(d-2*h-1)**3) <= 12*(2*h+1)*d**2
        seams += count
    print('half-cell shifted seams',seams)


def square_scalar(u):
    return mul(mul(u[0],u[1]), inv(mul(u[3],u[2])))[0]


def face_grades():
    # Larger base bins than the theorem make fine positive masses visible in doubles.
    delta, beta = .0125, 7.
    base = delta/4
    n_ok, trials = 0, 0
    for _ in range(32):
        u = np.array([random_q() for _ in range(4)])
        c = np.array([q/np.linalg.norm(q) for q in (np.floor(u/base)+.5)*base])
        # Representatives are inside chord distance delta from each bin.
        s = 1 if square_scalar(c)>=0 else -1
        def parts(a):
            w = square_scalar(a)
            v = square_scalar(c)
            J = -3*v
            for j in range(4):
                y = c.copy()
                y[j] = a[j]
                J += square_scalar(y)
            assert abs(J-w) <= 11*delta**2
            return beta*(s*J-11*delta**2), beta*s*w
        def grade(a,n):
            m,b = parts(a)
            r = exp(b-m)
            prev, last = 0., 1.
            for j in range(1,n+1):
                unit = base/(1 << j)
                y = (np.floor(a/unit)+.5)*unit
                j1,j2 = parts(y)
                prev, last = last, max(last,exp(j2-j1-28*beta*delta**2/(1 << j)))
            assert 0. <= prev <= last <= r+1.e-13
            assert 1-last/r <= 56*beta*delta**2/(1 << n)+1.e-13
            return (last-prev)/r, (last-prev)*exp(m)
        for n in range(15):
            unit = base/(1 << n)
            u2 = u.copy()
            for j in range(4):
                for _ in range(50):
                    w = u[j]+rng.normal(size=4)*unit/24
                    w /= np.linalg.norm(w)
                    if np.all(np.floor(w/unit)==np.floor(u[j]/unit)):
                        u2[j]=w
                        break
            a,b = grade(u,n)
            if a > 0:
                n_ok += 1
                same(log(a)+parts(u)[1], log(b),1.e-9)
            for I in range(16):
                mask = np.array([(I>>j)&1 for j in range(4)],dtype=bool)[:,None]
                v1,v2 = np.where(mask,u,u2), np.where(mask,u2,u)
                assert np.array_equal(np.floor(v1/unit),np.floor(v2/unit))
                same(parts(v1)[0]+parts(v2)[0],parts(u)[0]+parts(u2)[0],1.e-9)
                # Equal bin prefixes give the same increment for each mixed tuple.
                # Re-evaluate the recursion once more on one mixed pair per tier.
                trials += 1
                if I != ((5*n+3) % 16):
                    continue
                aa,ab = grade(v1,n)
                if a > 0:
                    assert aa > 0
                    same(log(aa)+parts(v1)[1],log(ab),1.e-9)
                    same(log(ab)-parts(v1)[0], log(b)-parts(u)[0],1.e-9)
    assert n_ok>100
    print("common graded face bins, signed splits",trials,"positive grades",n_ok)


def posterior():
    # Keep the two whole reports, draw two independent roots given the surviving bit.
    # Matching the far coordinate changes the cost but not the conditional mean.
    states = list(product(range(2),repeat=3))
    w = {s:(3 if s[0]==s[1] else 1)*(2 if s[1]==s[2] else 1) for s in states}
    total = sum(w.values())
    f = lambda s:s[0]+13*s[2]
    diff, raw, matched, mass = {}, Fraction(0), Fraction(0), Fraction(0)
    for s,t in product(states,repeat=2):
        if s[1]!=t[1]:
            continue
        p = Fraction(w[s]*w[t],total*sum(w[a] for a in states if a[1]==s[1]))
        u,v = s[:2]+(t[2],),t[:2]+(s[2],)
        assert w[s]*w[t] == w[u]*w[v]
        d = diff.setdefault((s[:2],t[:2]),[Fraction(0),Fraction(0)])
        d[0] += p*(f(s)-f(t))
        d[1] += p*(f(u)-f(t))
        raw += p*(f(s)-f(t))**2/2
        matched += p*(f(u)-f(t))**2/2
        mass += p
    assert mass == 1 and matched == Fraction(3,16) and raw > 100*matched
    assert all(a==b for a,b in diff.values())

    # The common label can be read from any of 128 simultaneous translations.
    # Independent translations would multiply the list on each repeated interval.
    for z in range(128):
        for i in range(128,256):
            x = i ^ z
            enlarged = {x ^ h for h in range(128)}
            assert len(enlarged) == 128
            assert {v for v in enlarged if v%128 == i%128} == {i}
    # Invariant x alone does not make its posterior independent of the wall sign.
    # Strictly positive two-end table. Verify the stopped swap and orbit TV bound.
    S = list(product(range(2), repeat=3))
    W = {(x,y,c):(1+2*x)*(1+4*(y==c))*(1+8*(x==y)) for x,y,c in S}
    Z = sum(W.values())
    mass = lambda fn: Fraction(sum(v for u,v in W.items() if fn(*u)), Z)
    ph = [mass(lambda x,y,c: x and c==t)/mass(lambda x,y,c: c==t) for t in (0,1)]
    assert ph[0] != ph[1]
    loss = Fraction(0)
    for a,b in product(S, repeat=2):
        x,y,c = a
        z,k,d = b
        p,q = W[a]*W[b], W[z,y,c]*W[x,k,d]
        loss += Fraction(p-min(p,q),Z**2)
    tv = sum(abs(mass(lambda x,y,c:x==a and y==b) -
                 mass(lambda x,y,c:x==a)*mass(lambda x,y,c:y==b))
             for a,b in product(range(2),repeat=2))/2
    assert 0 < tv <= loss < 1
    print("paired costs raw/aligned",raw,matched,"orbit posterior",*ph,
          "TV/failure",tv,loss)


def thresholds():
    """Exact product integration over the random thresholds in ME27b-d."""
    Q = Fraction
    cases = 0
    ratios = []
    for e in [Q(1,16), Q(1,64), Q(1,256), Q(1,1024)]:
        raw = [Q(3,4), Q(1,4), Q(0)]
        est = [Q(3,4)-e, Q(1,4), e]
        vals = []
        for a,b in zip(raw,est):
            cuts = sorted({Q(0),Q(1),a*a/4,a*a/16,b*b/9,b*b/4})
            vals.append([((l+r)/2,r-l) for l,r in zip(cuts,cuts[1:])])
        one, guard, direct = Q(0),Q(0),Q(0)
        strong, weak = [Q(0)]*3,[Q(0)]*3
        for box in product(*vals):
            u = [x for x,_ in box]
            p = box[0][1]*box[1][1]*box[2][1]
            one += p
            def pick(x,a,b):
                active = [j for j in range(3) if x[j]**2 >= b*b*u[j]]
                if len(active) != 1:
                    return None
                j = active[0]
                return j if x[j]**2>=a*a*u[j] else None
            g,h = pick(raw,4,2),pick(est,3,3)
            v,w = pick(raw,2,2),pick(est,2,2)
            if g is not None:
                strong[g] += p
                if g != h:
                    assert any(t <= (a-b)**2 for t,a,b in zip(u,raw,est))
                    guard += p
            if v is not None:
                weak[v] += p
            if v != w:
                assert any(min(a*a,b*b)/4<t<=max(a*a,b*b)/4 for t,a,b in zip(u,raw,est))
                direct += p
            cases += 1
        assert one == 1
        for j,a in enumerate(raw):
            assert 3*a*a/64 <= strong[j] <= a*a/16
            assert 3*a*a/16 <= weak[j] <= a*a/4
        assert 0 < guard <= sum((a-b)**2 for a,b in zip(raw,est))
        assert 0 < direct <= sum(abs(a*a-b*b) for a,b in zip(raw,est))/4
        assert direct > e/4 and guard > e*e/512
        ratios.append((guard/(e*e), direct/e))
    assert len({a for a,b in ratios})==1
    print("threshold boxes",cases,"guarded/eps^2",ratios[-1][0],"plain/eps",ratios[-1][1])


def change_circle():
    """Different wall weights, common full interior. Synthetic exterior has old law."""
    Q = Fraction
    atoms = tuple(product(range(3), range(2), range(2), range(4), range(2)))
    # Interior m, visible walls e,w, extra exterior c, true bit v.
    def measure(j):
        weight = {}
        for m,e,w,c,v in atoms:
            inside = 2 + 3*(m == e+w)
            outside = 1 + (4+j)*(v==e) + (2+3*j)*(c==w+v)
            weight[m,e,w,c,v] = inside*outside*(1+j*(w==e))
        return {x:Q(y,sum(weight.values())) for x,y in weight.items()}

    def marginal(p,key):
        out = {}
        for x,prob in p.items():
            k = key(*x)
            out[k] = out.get(k,Q(0))+prob
        return out

    def tv(p,q):
        return sum(abs(p.get(k,0)-q.get(k,0)) for k in set(p)|set(q))/2

    old, new = measure(0),measure(1)
    wall = lambda m,e,w,c,v:(e,w)
    box = lambda m,e,w,c,v:(m,e,w)
    prior,current = marginal(old,wall),marginal(new,wall)
    moved = {x:mass*current[wall(*x)]/prior[wall(*x)] for x,mass in old.items()}
    assert marginal(moved,box)==marginal(new,box)
    assert tv(moved,old)==tv(current,prior)>0
    assert tv(moved,new)>0
    ext = marginal(old,lambda m,e,w,c,v:(e,w,c,v))
    nb = marginal(new,box)
    for x in atoms:
        m,e,w,c,v=x
        assert moved[x]==nb[m,e,w]*ext[e,w,c,v]/prior[e,w]
    for bins in (1,2,4):
        def key(m,e,w,c,v):
            return w,c%bins,v,int(m+v!=0)
        a,b=marginal(old,key),marginal(moved,key)
        dist = sum(abs(moved[x]-old[x]*b[key(*x)]/a[key(*x)]) for x in atoms)/2
        assert dist<=2*tv(old,moved)
        # A mixture over a coarser exterior bin must preserve the conditional
        # bounds on events with a shared name, up to the same conditional TV.
        for k in b:
            p = [moved[x]/b[k] for x in atoms if key(*x)==k]
            q = [old[x]/a[k] for x in atoms if key(*x)==k]
            assert sum(p)==sum(q)==1
            assert max(abs(v-w) for v,w in zip(p,q)) <= sum(abs(v-w) for v,w in zip(p,q))/2
    print("changed-circle atoms",len(atoms),"transport TV",tv(old,moved),
          "synthetic vs real exterior TV",tv(moved,new))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Please enable assertions')
    geometry()
    posterior()
    thresholds()
    change_circle()
    tube_checks()
    glued_slices()
    wall_grids()
    face_grades()
    print('ME finite checks passed')
