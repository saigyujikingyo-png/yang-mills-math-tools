"""Finite identities for physical-plaquette87. Standard library, read-only."""
from fractions import Fraction as Fr
from itertools import permutations, product
from math import exp, factorial, log, pi, sqrt
from random import Random


def periodic_checks():
    comparisons = 0
    for n in range(4, 80, 2):
        for h in range(1, n // 4 + 1):
            t = n + h
            assert t - h == n and t + h == n + 2*h
            assert (t - h) + (t + h) == 2*t
            # (u,v) periods for the oblique-space twist in READOUT §2
            b = (13, -9)
            l = n - h
            a1, d1 = (l+h, h-l, 0, 0), (n, n, *b)
            a2 = (l-h, -h-l, -b[0], -b[1])
            d2 = (n-2*h, n-2*h, 0, 0)
            for a, d in [(a1, d1), (a2, d2)]:
                assert tuple(x-y for x,y in zip(d,a)) == (0, 2*l, *b)
            assert tuple(x+y for x,y in zip(d1[1:],d2[1:])) == (2*l, *b)
            comparisons += 1
    for a in range(4, 24):
        q = 2*a*a*(a+1)*40
        for h in range(1, 8):
            n = q*h
            lo, hi = n-2*a*h, n+n//a
            k = n//(2*a)+a*h
            assert hi == lo+2*k and 4*k <= lo
            assert k == lo//(2*a)+(a+1)*h == hi//(2*a+2)+a*h
            assert hi-q//(2*a*a)*2*a*h == n
            assert lo+2*(a+1)*h == n+2*h
            comparisons += 1
    assert Fr(4,5)**3 > Fr(1,2)
    print("Shift audit: exact integral period comparisons", comparisons)

def band_checks():
    # The symmetry U:x -> x+1 on three states has order three.
    # T has diagonal 4 and off-diagonal 1. C=R-b-m-n.
    def K(d,x,y):
        return (6**d - 3**d)//3 + 3**d*(x == y)
    def H(b,c,m,n):
        R = b+c+m+n
        Z = 3*K(R,0,0)
        F = Fr(3*K(R,0,1),Z)
        v_id,u_id = {},{}
        mass = margr = margs = shifted = 0
        B = Lb = Lc = leftover = kl = 0.
        for x,y,z,w in product(range(3),repeat=4):
            xy, zw = K(b,x,y), K(c,z,w)
            r = Fr(K(b,x,(y+1)%3),xy)
            s = Fr(K(c,(z+1)%3,w),zw)
            p = Fr(xy*K(m,y,z)*zw*K(n,w,x),Z)
            mass += p
            margr += p*r
            margs += p*s
            shifted += p*r*s
            v_id[s] = v_id.get(s,0) + p*r
            v_id[1/s] = v_id.get(1/s,0) - p*s
            u_id[r] = u_id.get(r,0) + p*s
            u_id[1/r] = u_id.get(1/r,0) - p*r
            u,v = sqrt(r),sqrt(s)
            B += p*(1-u*v)**2
            Lb += p*(1-u)**2
            Lc += p*(1-v)**2
            leftover += p*((1-u)*(1-v))**2
            kl -= p*log(r*s)
        assert mass == shifted == 1 and margr == margs == F
        assert not any(v_id.values()) and not any(u_id.values())
        assert abs(B-(1-F+Lb+Lc-leftover/2)) < 5e-15
        assert Lc <= Lb+5e-15
        return B,kl,1-F
    count = 0
    for R in range(5,14):
        for b in range(1,R//2+1):
            first,k0,delta = H(b,R-b,0,0)
            for c in range(b,R-b+1):
                for m in range(R-b-c+1):
                    h,kl,_ = H(b,c,m,R-b-c-m)
                    assert first-5e-15 <= h <= 2*first-delta+5e-15
                    assert kl <= 2*k0+5e-15
                    count += 1
    print("Order-three shifts: two-band convolutions and constant 2", count)

def information_checks():
    # T has constant part 1 plus 4I and the adjacency of a five-cycle.
    # It is positive definite. All powers are kept in integer arithmetic.
    L = 5
    t = [[1+4*(x==y)+((x-y)%L in (1,4)) for y in range(L)] for x in range(L)]
    T = [[[int(i==j) for j in range(L)] for i in range(L)]]
    for _ in range(20):
        T.append(multiply(T[-1],t))
    def data_criteria(rows,pi,Z):
        success = sum(max(row) for row in rows)/Z/len(pi)
        mutual = 0.
        for row in rows:
            den = sum(w*f for w,f in zip(pi,row))
            if den:
                mutual += sum(f*w*log(f/den) for f,w in zip(row,pi) if f)/Z
        def sibson(a):
            if a == 0:
                return log(success*len(pi))
            return a/(a-1)*log(sum(sum(w*(f/Z)**a for w,f in zip(pi,row))**(1/a)
                                    for row in rows))
        return success,mutual,sibson
    checks = 0
    for b,c,m,n in ((1,1,4,5),(1,2,2,2),(1,6,3,1),(2,2,1,1),
                    (2,5,0,2),(3,4,3,0),(4,4,0,0),(2,8,2,3)):
        R = b+c+m+n
        Z = trace(T[R])
        for shifts in ((0,2,3),tuple(range(5))):
            u = len(shifts)
            for weights in ((1,)*u,tuple(range(1,u+1))):
                pi = [w/sum(weights) for w in weights]
                def part(d,x,y):
                    return [T[d][x][(y+j)%L] for j in shifts]
                def paired(d):
                    vals,sc = [],0.
                    for x,y in product(range(L),repeat=2):
                        a,b = part(d,x,y),part(R-d,x,y)
                        row = [aa*bb for aa,bb in zip(a,b)]
                        den = sum(w*f for w,f in zip(pi,a))
                        sc += sum(w*p*log(f/den) for w,p,f in zip(pi,row,a))/Z
                        vals.append(row)
                    return data_criteria(vals,pi,Z),sc
                (Sb,Ib,B),Jb = paired(b)
                _,Jc = paired(c)
                rows,mix = [],0
                for x,y,z,w in product(range(L),repeat=4):
                    ab,ac = part(b,x,y),part(c,w,z)
                    rest = T[m][y][z]*T[n][w][x]
                    mix += rest*sum(a*d for a,d in zip(ab,weights))*sum(
                        a*d for a,d in zip(ac,weights))
                    rows.append([a*d*rest for a,d in zip(ab,ac)])
                F = Fr(mix,Z*sum(weights)**2)
                assert 0 < F <= 1
                assert all(sum(col)==Z for col in zip(*rows))
                S,I,A = data_criteria(rows,pi,Z)
                assert Jc <= Jb+1e-12 and Jb <= Ib+1e-12
                assert Ib <= I+1e-12 and I <= Jb+Jc+log(F)+1e-12
                if len(set(weights)) == 1:
                    assert S**3 <= F*u*Sb**2+1e-12
                for v in (.2,.5,.75,1.):
                    q = 1/(1-v) if v<1 else 0
                    assert A(1+v/2) <= 2*B(q)+log(F)+1e-12
                    checks += 1
    def entropy(x):
        return ((1+x)*log(1+x)+(1-x)*log(1-x))/2
    x = .001
    assert (2*entropy(x)-entropy(x*x))/entropy(x)>1.99999
    assert 1+sqrt(1-x*x)>1.99999
    print("Two bands: information, success and Renyi tests",checks)


def position_checks():
    # k=1/h. Keep the unaveraged integers kW and V.
    rng = Random(72352)
    count = 0
    for k in range(1,17):
        f = [rng.randrange(-10,11) for _ in range(127*k)]
        N = len(f)
        D2 = sum((f[(i+60*k)%N]-f[i])**2 for i in range(N))
        for m in range(1,6):
            w = [sum(f[(i+m*j)%N] for j in range(k)) for i in range(N)]
            v = [f[(i+m*k)%N]-f[i] for i in range(N)]
            assert all(w[(i+m)%N]-w[i]==v[i] for i in range(N))
            q = sum(x*x for x in v)
            assert D2 <= (60//m)**2*q
            assert 2*sum(x*y for x,y in zip(v,w)) == -q
            assert 2*sum(v[i]*w[(i+m)%N] for i in range(N)) == q
            count += 1
    print("Multi-position tournament shifts", count)


def bridge_checks():
    # A cyclic symmetric chain with a nonconstant bridge, and three
    # spatial features which use the very same two bits on each arm.
    T = ((3,1),(1,2))
    n = 6
    count = 0
    def v(a,b):
        return (a+b-1,a-b,(1-2*a)*(1-2*b))
    def pairing(x,y):
        return sum(a*b for a,b in zip(x,y))
    for x,z in product(range(2),repeat=2):
        weights = {}
        for interior in product(range(2),repeat=n-1):
            path = (x,)+interior+(z,)
            w = 1
            for a,b in zip(path,path[1:]):
                w *= T[a][b]
            weights[path] = w
        Z = sum(weights.values())
        f = {j:tuple(sum(w*v(t[j],t[j+1])[i]
                         for t,w in weights.items()) for i in range(3))
             for j in (1,2,3)}
        q = pairing(f[2],f[2])
        cross = pairing(f[1],f[3])
        readings = [0]*3
        noise = single = 0
        for past,a in weights.items():
            for future,b in weights.items():
                path = future+past[-2:0:-1]
                for t in range(-1,2):
                    y = pairing(v(path[t-2],path[t-3]),v(path[t+2],path[t+3]))
                    readings[t+1] += a*b*y
                    if t == 0:
                        noise += a*b*(Z**2*y-q)**2
                        single += a*b*(Z*y-pairing(v(past[2],past[3]),f[2]))**2
                count += 1
        assert readings == [cross,q,cross]
        assert 0 < noise <= 2*Z**2*single
        r = Fr(2,3)
        a,b,c = (pairing(f[j],f[j]) for j in (1,2,3))
        assert c-2*r*b+r*r*a == (
            sum((p-r*t)**2 for p,t in zip(f[3],f[1]))+2*r*(cross-q))
    print("Reflected bridges: same-frame conditional products and variances", count)

def quaternion_checks():
    # SU(2): use integer numerators of rational unit quaternions, with
    # constant denominator 5 on every edge. Equal words have equal scale.
    rng = Random(11742973)
    def mul(u,v):
        a,b,c,d = u
        e,f,g,h = v
        return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
    one = (1,0,0,0)
    def chain(*items):
        out = one
        for q in items:
            out = mul(out,q)
        return out
    def invq(u):
        a,b,c,d = u
        return (a,-b,-c,-d)
    def sign(u,s):
        return tuple(s*x for x in u)
    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))
    def det4(rows):
        out = 0
        for perm in permutations(range(4)):
            z = 1
            for i,k in enumerate(perm):
                z *= rows[i][k]
                for j in range(i):
                    if perm[j] > k:
                        z *= -1
            out += z
        return out
    l = 5
    sites = list(product(range(l),repeat=3))
    def step(x,j):
        y = list(x)
        y[j] = (y[j]+1)%l
        return tuple(y)
    def random5():
        coords = [1,2,2,4]
        rng.shuffle(coords)
        return tuple(x*rng.choice((-1,1)) for x in coords)
    def face(E,x,i,j):
        return chain(E[x,i],E[step(x,i),j],
                     invq(E[step(x,j),i]),invq(E[x,j]))
    def anchors(E,x):
        path,ans = one,[]
        for _ in range(4):
            ans.append(chain(path,face(E,x,1,2),invq(path)))
            path = mul(path,E[x,0])
            x = step(x,0)
        return ans
    q8 = [tuple(s*int(i==j) for j in range(4))
          for i in range(4) for s in (-1,1)]
    for _ in range(10):
        X = {(x,j):random5() for x in sites for j in range(3)}
        if all(det4(anchors(X,x)) for x in sites):
            break
    else:
        raise AssertionError("No full-rank anchor set")
    def read(E):
        A = {x:anchors(E,x) for x in sites}
        out = []
        for x in sites:
            for a in A[x]:
                for b in A[x]:
                    out.append(dot(a,b))
                    out.extend(dot(a,mul(b,c)) for c in A[x])
                for j in range(3):
                    g = E[x,j]
                    out.extend(dot(a,chain(g,b,invq(g)))
                               for b in A[step(x,j)])
                    out.append(dot(a,face(E,x,j,(j+1)%3)))
        return out
    base = read(X)
    assert len(base) == 140*len(sites)
    def read_pairs(E):
        A = {x:anchors(E,step(x,0)) for x in sites}
        # Move all four faces in the neighbouring frame back to x.
        A = {x:[chain(E[x,0],a,invq(E[x,0])) for a in row]
             for x,row in A.items()}
        out = [face(E,x,i,j)[0] for x in sites
               for i,j in ((0,1),(0,2),(1,2))]
        for x in sites:
            for a in A[x]:
                out.extend(dot(a,b) for b in A[x])
                for j in range(3):
                    g = E[x,j]
                    out.extend(dot(a,chain(g,b,invq(g)))
                               for b in A[step(x,j)])
        return out
    short = read_pairs(X)
    assert len(short) == 67*len(sites)
    for twist in product((-1,1),repeat=3):
        gauge = {x:rng.choice(q8) for x in sites}
        Y = {(x,j):sign(chain(gauge[x],g,invq(gauge[step(x,j)])),
                        twist[j] if x[j]==l-1 else 1)
             for (x,j),g in X.items()}
        assert read(Y) == base and read_pairs(Y) == short
    # An isolated central flip in direction 1 cancels in all transported
    # anchors and adjoint tests, but the four incident faces detect it.
    bad = dict(X)
    key = (sites[0],0)
    bad[key] = sign(bad[key],-1)
    defects = sum(a!=b for a,b in zip(base,read(bad)))
    assert 4 <= defects <= 16
    short_bad = read_pairs(bad)
    assert short[3*len(sites):] == short_bad[3*len(sites):]
    assert short[:3*len(sites)] != short_bad[:3*len(sites)]
    print("SU2 single and paired faces: entries",len(short),
          "flat twists",8,"detected central edge flip")
    print("SU2 real loop scalars: roots", len(sites), "entries",len(base),
          "flat twists",8,"single flip changed", defects)
    # G=SU2 x S3 with tensor product of defining SU2 and permutation.
    # The four quaternion-coordinate tests against a *relative* word
    # recover an H word even if the second component was not given.
    pairs = 0
    for p,q in product(q8,repeat=2):
        for a,b in product(range(6),repeat=2):
            rel = tuple(dot(v,mul(p,invq(q)))*tr[word(a,inv[b])]
                        for v in q8[::2])
            assert (sum(t*t for t in rel)==9) == (a==b)
            if a == b:
                assert tuple(-t//3 for t in rel) == mul(p,invq(q))
            pairs += 1
    print("SU2 x S3 finite-branch relative-word tests", pairs)

def sparse_center_checks():
    # Z/2 edge cochains. Holding the 23 curl constant detaches one
    # possible global sign exactly when the side is even.
    for l in (3,4,5,6):
        sites = list(product(range(l),repeat=3))
        index = {x:t for t,x in enumerate(sites)}
        def edge(x,i):
            return 1 << (3*index[x]+i)
        def step(x,i):
            y = list(x)
            y[i] = (y[i]+1)%l
            return tuple(y)
        def face(x,i,j):
            return edge(x,i)^edge(x,j)^edge(step(x,i),j)^edge(step(x,j),i)
        def rank(rows):
            basis = {}
            for n in rows:
                while n:
                    top = n.bit_length()
                    if top not in basis:
                        basis[top] = n
                        break
                    n ^= basis[top]
            return len(basis)
        full = rank(face(x,i,j) for x in sites for i,j in ((0,1),(0,2),(1,2)))
        sparse = [face(x,0,1) for x in sites if x[1]<l-1 or
                  (x[2]==0 and x[0]<l-1)]
        sparse += [face(x,0,2) for x in sites if x[1]==0 and x!=(l-1,0,l-1)]
        assert len(sparse) == l**3+l-2
        anchor = face(sites[0],1,2)
        sparse.extend(face(x,1,2)^anchor for x in sites)
        assert rank(sparse) == full - int(l%2==0)
        assert rank(sparse+[anchor]) == full == 2*l**3-2
    print("Z2 sparse single-face reconstruction: sides 3,4,5,6")

def low_rank_checks():
    rng = Random(8716)
    count = 0
    for K in range(1,8):
        for _ in range(32):
            dim = K+6
            rows = []
            for j in range(6):
                selected = rng.sample(range(dim),K)
                row = [Fr(rng.randrange(1,100)) if x in selected else Fr(0)
                       for x in range(dim)]
                weight = sum(row)
                rows.append([x/weight for x in row])
            p = [sum(column)/len(rows) for column in zip(*rows)]
            def norm2(r):
                return sum(x*x for x in r)
            a = sqrt(norm2(p))
            W = sum(sqrt(norm2(r)) for r in rows)/(a*len(rows))
            tail = sum(sorted(p,reverse=True)[K:])
            assert W >= 1-1e-14 and K*W**2*norm2(p) >= 1-1e-14
            assert tail <= 1-1/W+a*sqrt(2*K*max(0,1-1/W))+1e-14
            count += 1
    for k in range(2,30):
        x = Fr(1,2**k)
        W2 = ((1-x)**2+x*x)/((1-x)**2+x*x/2)
        assert x*x/2 <= W2-1 <= x*x
        assert x/2 >= (W2-1)/(2*x)
    print("Finite-rank tail tests",count,"and 28 square-root counterexamples")

def hierarchy_checks():
    # Test transport, finite-branch decisions and exact representative
    # propagation for Q8 x S3 inside SU(2) x S3. The anchor tests here
    # use a supplied quaternion basis. Generic powered anchors are tested
    # separately below, since sixth powers of Q8 alone are central.
    rng = Random(9385723)
    q8 = [tuple(s*int(i==j) for j in range(4))
          for i in range(4) for s in (1,-1)]
    def mul(u,v):
        a,b,c,d = u
        e,f,g,h = v
        return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
    qm = [[q8.index(mul(u,v)) for v in q8] for u in q8]
    qi = [row.index(0) for row in qm]
    unit = (0,0)
    def compose(*lst):
        q,t = unit
        for a,b in lst:
            q,t = qm[q][a],times[t][b]
        return (q,t)
    def star(x):
        return (qi[x[0]],inv[x[1]])
    def act(x,p):
        return compose(x,p,star(x))
    def response(u):
        return tuple(tr[u[1]]*val for val in q8[u[0]])
    def detect(u):
        # Matrix of anchor pairings is I. The response norm is 1
        # after dividing by 3 exactly for the neutral component.
        r = response(u)
        if sum(val*val for val in r) != 9:
            return None
        return (q8.index(tuple(v//3 for v in r)),0)
    def linear_action(x):
        return {p:detect(act(x,p)) for p in product(range(8),(0,))}
    total = merges = calls = 0
    for size in (4,5,7,8,9):
        sites = list(product(range(size),repeat=3))
        def step(x,j):
            y = list(x)
            y[j] = (y[j]+1)%size
            return tuple(y)
        X = {(x,j):(rng.randrange(8),rng.randrange(6)) for x in sites for j in range(3)}
        def path(root,end):
            x = root
            out = unit
            for j in range(3):
                while x[j] != end[j]:
                    out = compose(out,X[x,j])
                    x = step(x,j)
            return out
        def join(block):
            nonlocal merges,calls
            root = min(block)
            if len(block) == 1:
                return {root:unit},[unit],{}
            children = {}
            hi = max(block)
            for x in block:
                code = tuple(2*x[i] > root[i]+hi[i] for i in range(3))
                children.setdefault(code,set()).add(x)
            assert 2 <= len(children) <= 8
            reps = [unit]
            def put(loop):
                nonlocal calls
                for i,r in enumerate(reps):
                    calls += 1
                    decoded = detect(compose(loop,star(r)))
                    if decoded is not None:
                        return i,decoded
                assert len(reps)<6
                reps.append(loop)
                return len(reps)-1,unit
            P = {}
            results = {}
            for A in children.values():
                q,s,previous = join(A)
                k = path(root,min(A))
                C = linear_action(k)
                P.update({x:compose(k,u) for x,u in q.items()})
                table = [put(act(k,v)) for v in s]
                for edge,(idx,v) in previous.items():
                    new,w = table[idx]
                    results[edge] = new,compose(C[v],w)
            for x in sorted(block):
                for j in range(3):
                    y = step(x,j)
                    if y not in block:
                        continue
                    u = compose(P[x],X[x,j],star(P[y]))
                    if (x,j) not in results:
                        results[x,j] = put(u)
                    idx,v = results[x,j]
                    assert v[1] == 0 and compose(v,reps[idx])==u
            assert len(set(v for _,v in reps))==len(reps)
            merges += 1
            return P,reps,results
        _,_,edges = join(set(sites))
        assert len(edges)==len(X)
        total += len(edges)
    print("Hierarchical dictionaries: recovered edges",total,
          "block merges",merges,"relative tests",calls)
    # H^3 -> H via u1^6 u2^6 u3^6, all S3 components vanish.
    # Integer numerators, common denominator 5^18.
    def power_anchor():
        q = q8[0]
        perm = 0
        for _ in range(3):
            u = [1,2,2,4]
            rng.shuffle(u)
            u = tuple(v*rng.choice((-1,1)) for v in u)
            f = rng.randrange(6)
            for _ in range(6):
                q,perm = mul(q,u),times[perm][f]
        assert perm==0 and sum(a*a for a in q)==5**36
        return q
    for _ in range(32):
        rows = [power_anchor() for _ in range(4)]
        det = 0
        for perm in permutations(range(4)):
            s = 1
            for i,j in enumerate(perm):
                s *= rows[i][j]
                for k in range(i):
                    if perm[k]>j:
                        s *= -1
            det += s
        assert det != 0
    print("SU2 x S3 sixth-power quaternion bases",32)


def sign_checks():
    rho = Fr(1,2**11)
    assert 16 * 17**4 * 16 < 4**(3*17)
    assert all((l+1)**4 < l**4 * 4**3 for l in (17,18,100))
    assert Fr(30,29)**21 < 3 and Fr(30,29)**11 < 2
    assert 3*rho/(1-1200*rho) == Fr(3,848) < Fr(1,30)
    a = Fr(8,2**14)
    assert (100*a)**4 / (100*(1-100*a)) < Fr(1,30)
    t = Fr(1,2**150)
    L, B, M = 3**506, 3**500, 2**3000
    d = 2 + M*2**180
    assert Fr(d,M)*t > 2**30 and Fr(d,M)*t/(1-t*t) < 2**32 < B
    assert Fr(M*B,d) > 1024
    low = t**12 - 12*(t/rho)**13/(1-t/rho)
    assert low > Fr(7,8)*t**12
    high = Fr(1,L**3) + Fr(6,2**2048)
    lower = low - high - Fr(48*B,d)
    assert lower > Fr(1,2**1801)
    # Every unoriented simple spatial quadrangle gives one minimal tube.
    m = 5
    sites = list(product(range(m),repeat=3))
    def neighbours(x):
        for i in range(3):
            for step in (1,-1):
                y = list(x)
                y[i] = (y[i]+step) % m
                yield tuple(y)
    adj = {x:set(neighbours(x)) for x in sites}
    walks = sum(len(adj[x].intersection(adj[z]))-1
                for x in sites for y in adj[x] for z in adj[y] if z != x)
    assert walks == 8*3*m**3
    print("Z2 tubes on spatial 5^3:", walks//8,
          "signed six-face integral at n=3 > 2^(-1801) (rational bound)")


# S_3, in its faithful 3-dimensional real permutation representation.
group = list(permutations(range(3)))
times = [[group.index(tuple(x[i] for i in y)) for y in group] for x in group]
inv = [times[x].index(0) for x in range(6)]
conj = [[times[times[g][x]][inv[g]] for x in range(6)] for g in range(6)]
tr = [sum(j == k for j,k in enumerate(g)) for g in group]
vec = [tuple(int(x == y) for x in perm for y in range(3)) for perm in group]


def word(*letters):
    p = 0
    for i in letters:
        p = times[p][i]
    return p


def tree_checks():
    m, rng = 7, Random(1927381)
    sites = list(product(range(m),repeat=3))
    def step(x, j):
        p = list(x)
        p[j] = (p[j]+1) % m
        return tuple(p)
    u = {(x,j):rng.randrange(6) for x in sites for j in range(3)}
    def face(x,j):
        return word(u[x,0], u[step(x,0),j], inv[u[step(x,j),0]], inv[u[x,j]])
    total = 0
    for width in (2,3,4,7):
        frame, rec = {}, {}
        for x in sites:
            i,y,z = x
            if i % width == 0:
                frame[x] = 0
            else:
                old = (i-1,y,z)
                frame[x] = word(frame[old],u[old,0])
        fixed = {(x,j):word(frame[x],u[x,j],inv[frame[step(x,j)]])
                 for x,j in u}
        for x in sites:
            if x[0] % width == 0:
                for j in (1,2):
                    rec[x,j] = fixed[x,j]
            if x[0]+1 == m or (x[0]+1) % width == 0:
                rec[x,0] = fixed[x,0]
                continue
            rec[x,0] = 0
            for j in (1,2):
                p = conj[frame[x]][face(x,j)]
                rec[step(x,0),j] = word(p,rec[x,j])
                total += 1
        assert rec == fixed
    print("S3 transported magnetic faces reconstructed", total)


def character_checks():
    # f = (Tr_perm - 1) / 3 = chi_std/3.
    rng = Random(7619453)
    count = 0
    targets = set()
    for a in (0,1,3):
        for b in (0,1,3):
            def sample(t):
                x = tuple(rng.randrange(6) for _ in range(3))
                return x + (word(inv[word(*x)],t),)
            x,y = sample(a),sample(b)
            vals = [0]*5
            for g in product(range(6),repeat=4):
                p = [1,0,0,0,0]
                for i in range(4):
                    c = tr[word(x[i],g[(i+1)%4],inv[y[i]],inv[g[i]])]-1
                    for j in range(4,0,-1):
                        p[j] += c*p[j-1]
                vals = [v+w for v,w in zip(vals,p)]
            assert vals[:4] == [6**4,0,0,0]
            coeff = Fr(vals[4], 6**4*3**4)
            assert coeff == Fr((tr[a]-1)*(tr[b]-1), 6**4)
            targets.add(coeff)
            count += 6**4
    assert min(targets) < 0 < max(targets)
    print("S3 four-edge Schur contractions", count,
          "unaveraged endpoint coefficients of both signs")


def multiply(a,b):
    bt = list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in bt] for row in a]


def trace_product(a,b):
    return sum(x*y for row,col in zip(a,zip(*b)) for x,y in zip(row,col))


def trace(a):
    return sum(row[i] for i,row in enumerate(a))

def bit_checks(power,classes):
    # Exact q(h,h) and p(h) from a genuine T^3, in Gauss orbit coordinates.
    d = [row[i] for i,row in enumerate(power)]
    Z = sum(d)
    Q = [[x*y for x,y in zip(row,col)] for row,col in zip(power,zip(*power))]
    H = sum(map(sum,Q))
    D2 = log(Z)-log(H)/2
    f = [[tr[word(x[i],x[j],inv[x[i]],inv[x[j]])]//3 for x in classes]
         for i,j in ((0,1),(1,2),(0,2))]
    assert all(set(row)=={0,1} for row in f)
    n = len(classes)
    count = 0
    for noisy in (False,True):
        order = (0,1,2,0,2,1) if noisy else (0,1,2)
        histories = [[1]*n]
        old_mu = old_w = next_w = total_r = increments = 0.
        scale = 1
        for step in range(len(order)+1):
            scores = f[order[step]] if step<len(order) else f[0]
            W = L = S = marginal = 0.
            ptotal = Fr()
            rterm = dterm = signed = 0.
            next_histories = []
            for code in histories:
                P = sum(a*b for a,b in zip(d,code))
                if P == 0:
                    continue
                R = [[a*code[i]*code[j] for j,a in enumerate(row)]
                     for i,row in enumerate(Q)]
                J = sum(map(sum,R))
                assert 0 < J <= P*P
                p,q = Fr(P,scale*Z), Fr(J,scale*scale*H)
                ptotal += p
                W += sqrt(q)
                L += p*log(sqrt(q)/p)
                S += q/p
                marginal += q / Fr(sum(sum(row)*k for row,k in zip(Q,code)),scale*H)
                if step==len(order):
                    continue
                count += 1
                read = scores if noisy else [2*v-1 for v in scores]
                a = Fr(sum(sum(row)*t for row,t in zip(R,read)),J)
                z = Fr(sum(v*w*t for v,w,t in zip(d,code,read)),P)
                c = Fr(sum(v*read[i]*read[j] for i,row in enumerate(R)
                           for j,v in enumerate(row)),J) - a*a
                assert 0 <= c <= 1-a*a
                sig = 2 if noisy else 1
                for b in (1,-1):
                    next_histories.append([w*(sig+b*x) for w,x in zip(code,read)])
                e = sum(sqrt((1+b*a/sig)**2+c/sig**2) for b in (1,-1))/2-1
                if noisy:
                    assert float(c)/12-1e-13 <= e <= float(c)/4+1e-13
                    loss = gain = 0.
                    for b in (1,-1):
                        r = (1+b*z/2)/2
                        loss += r*log(r/((1+b*a/2)/2))
                        gain += r*log(1+c/(2+b*a)**2)/2
                    assert float(c)/18-1e-13 <= gain <= float(c)/2+1e-13
                    signed += p*(gain-loss)
                    rterm += sqrt(q)*c
                else:
                    r = float(c)/(1-abs(float(a))+sqrt(c)) if c else 0.
                    assert r/4-1e-13 <= e <= r+1e-13
                    rterm += sqrt(q)*r
                dterm += sqrt(q)*e
            assert ptotal == 1
            assert L <= log(W)+1e-12 <= D2+2e-12
            assert W*W <= S+1e-12 <= exp(2*D2)+2e-12
            assert W*W <= marginal+1e-12
            if step:
                assert abs(W-next_w) < 1e-12
                if noisy:
                    assert abs(L-old_mu-increments) < 1e-12
                assert W+1e-13 >= old_w
            total_r += rterm/W
            old_mu,old_w,next_w,increments = L,W,W+dterm,signed
            histories = next_histories
            scale *= 4 if noisy else 2
        if noisy:
            assert total_r/15 <= log(W) <= total_r/4
        else:
            assert total_r/6 <= log(W) <= total_r
    print("S3 Wilson n=3 antipodal conditional sign tests",count,
          "log W=%.9g D2=%.9g"%(log(W),D2))


def group_heat_checks():
    # One spatial site and three genuine loops. Orbit sums implement Gauss
    # projection on each slice. Spatial commutator faces are retained.
    triples = list(product(range(6),repeat=3))
    orbit_rep = [min(tuple(conj[g][j] for j in x) for g in range(6))
                 for x in triples]
    classes = sorted(set(orbit_rep))
    index = [classes.index(x) for x in orbit_rep]
    size = [index.count(j) for j in range(len(classes))]
    m = len(classes)
    assert m == 49 and all(6%s == 0 for s in size)
    pairs = [(0,1),(1,2),(0,2)]
    mag = [sum(tr[word(x[i],x[j],inv[x[i]],inv[x[j]])]
               for i,j in pairs) for x in triples]
    fields = [sum((vec[z] for z in x),()) for x in triples]
    h = [sum((1+(j*7)%5 == 1)*a for j,a in enumerate(row)) for row in fields]
    def blank():
        return [[0]*m for _ in range(m)]
    def matrices(t,source,derivatives):
        # beta=6 log 2, u=(6-3t) log 2. Field chosen in units sqrt(3) log 2.
        # Field-independent overall scalars cancel in all ratios below.
        r = blank()
        ds = [blank() for _ in range(27)] if derivatives else []
        for i,x in enumerate(triples):
            c, mul = index[i],6//size[index[i]]
            for j,y in enumerate(triples):
                d = index[j]
                e = sum(tr[word(a,inv[b])] for a,b in zip(x,y))
                val = mul << (mag[i]+mag[j]+t*e+source*(h[i]+h[j]))
                r[c][d] += val
                for component,a,b in zip(ds,fields[i],fields[j]):
                    if a+b:
                        component[c][d] += val*(a+b)
        assert all(size[i]*r[i][j] == size[j]*r[j][i]
                   for i in range(m) for j in range(m))
        return r,ds
    t,_ = matrices(2,0,False)
    t2 = multiply(t,t)
    bit_checks(multiply(t2,t),classes)
    totals = []
    for j in (1,0):
        r,ds = matrices(j,1,True)
        if j == 0:
            assert all(r[i][k]*r[0][0] == r[i][0]*r[0][k]
                       for i in range(m) for k in range(m))
        a = multiply(r,t2)
        a2 = multiply(a,a)
        a3 = multiply(a,a2)
        z,H = trace(a),trace_product(a2,a2)
        near,far,loss = Fr(),Fr(),Fr()
        for d in ds:
            b = multiply(d,t2)
            ba = multiply(b,a)
            bb = multiply(b,b)
            mean = Fr(trace_product(b,a3),H)
            c1 = Fr(trace_product(bb,a2),H)-mean**2
            c2 = Fr(trace_product(ba,ba),H)-mean**2
            assert 0 <= c2 <= c1
            near += c1/3
            far += c2/3
            loss += (Fr(trace(b),z)-mean)**2/3
        assert near > 0
        if j == 0:
            assert H == z**4 and far == 0 and loss == 0
        else:
            assert H < z**4 and far > 0 and loss > 0
        totals.append((near,far,loss))
    print("S3 Wilson 4D, n=3 k=4, Gauss orbits",m,
          "C1,C2,source-mean loss (rational checks)")
    for row in totals:
        print("   ", " ".join("%.10g"%float(x) for x in row))

def two(a,b):
    x,y,z,w = a
    p,q,r,s = b
    return x*p+y*r, x*q+y*s, z*p+w*r, z*q+w*s


def t2(a):
    return a[0]+a[3]


def matrix_powers(a,n):
    ans = [(1,0,0,1)]
    for _ in range(n):
        ans.append(two(ans[-1],a))
    return ans


def cylinder_checks():
    # One loop with Z2 electric Fourier weights and a strictly positive
    # unequal boundary potential. Use counting measure, the common
    # normalization cancels from the ratios.
    cases = 0
    for j in (1,2,3,5):
        z = Fr(1,2**j)
        for m in (Fr(1,2),Fr(2,3)):
            t = (1,z*m,z*m,m*m)
            powers = matrix_powers(t,64)
            def pair(i,x,y):
                a,b,c,d = powers[i]
                return x[0]*(a*y[0]+b*y[1])+x[1]*(c*y[0]+d*y[1])
            v = (1,m)
            for n in range(3,9):
                for d in (1,5,9):
                    r = 2*d+n-1
                    w = pair(r,v,v)
                    A = B = 0
                    for sign in (1,-1):
                        factor = (1+sign*z)/2
                        u = (1,sign*m)
                        u2 = pair(n-1,u,u)
                        y2 = pair(d+n-1,v,u)**2
                        assert w*u2 >= y2
                        A += factor*(w*u2-y2)
                        B += factor*y2
                    assert B == pair(r+n,v,v)
                    assert 1 + A/B == w*t2(powers[n])/B
                    for k in (2,3,4):
                        # (R_m)^k <= Tr T^{nk}
                        assert (B/w)**k <= t2(powers[n*k])
                    cases += 1
    print("Open-cylinder square identities", cases)


def short_law_counterexample():
    # A tangent source on its first site, K=diag(4,1,...)+eps*11'.
    # Its A and B are K^2 and K |0><0| K, k=2.
    size = 65
    eps = Fr(1,10000)
    # Orthogonal split into e0, 1_{1:}/8, and 63 unit eigenvectors.
    K = (4+eps, 8*eps, 8*eps, 1+64*eps)
    A = two(K,K)
    B = two(two(K,(1,0,0,0)),K)
    z = t2(B)/(t2(A)+size-2)
    H = t2(two(A,A))+size-2
    m = t2(two(A,B))/H
    C = t2(two(B,B))/H - m*m
    assert C > 0 and C-(z-m)**2 < Fr(-19,100)
    print("Short-law signed integrand can be negative:",
          "%.9f"%float(C-(z-m)**2))

def green_checks():
    from math import comb
    spectra = [
        [Fr(1)], [Fr(1,2)]*2, [Fr(1,7)]*7,
        [Fr(i,55) for i in range(1,11)],
        [Fr(i,1024) for i in (1,17,33,33,207,733)],
    ]
    cases = 0
    for p in spectra:
        assert sum(p) == 1
        for q in range(1,20):
            h = sum(((1-t)-(1-t)**(q+1))/(q*(q+1)) for t in p)
            # (1-x)^(q-1) times the *missing* part of the density.
            gap = sum(Fr((-1)**j*comb(q-1,j),(j+1)*(j+2))*t**(j+2)
                      for t in p for j in range(q))
            assert h+gap == Fr(1,q+1)
            assert sum(t*t for t in p)/(q+1) <= gap <= max(p)/2
            # x^(q-1) against the piecewise-linear density.
            knots = sorted(set([Fr(),Fr(1)]+p))
            moment = 0
            for lo,hi in zip(knots,knots[1:]):
                slope = sum(t >= hi for t in p)-1
                offset = sum(t for t in p if t <= lo)
                moment += offset*(hi**q-lo**q)/q
                moment += slope*(hi**(q+1)-lo**(q+1))/(q+1)
            assert 1-q*(q+1)*moment == sum(t**(q+1) for t in p)
            cases += 1
    print("Green density: exact polynomial moment tests", cases)


def frobenius_checks():
    # Use right-weighted 2x2 products. They are conjugate to the
    # symmetric kernels, so every trace product is unchanged.
    from math import comb
    T = (Fr(7),Fr(2),Fr(2),Fr(4))
    U = (Fr(4),Fr(1),Fr(1),Fr(6))
    dU = (Fr(8),Fr(0),Fr(0),Fr(-12))
    A,dA = two(U,T),two(dU,T)
    z = t2(dA)/t2(A)
    R = tuple(v/t2(A) for v in A)
    B = tuple((b-z*a)/t2(A) for b,a in zip(dA,A))
    res = tuple(a-b for a,b in zip((1,0,0,1), R))
    p0,p1 = matrix_powers(R,15),matrix_powers(res,15)
    def responses(p,q):
        return sum(t2(two(two(B,p[a]),two(B,p[q-1-a]))) for a in range(q))
    G = [0]+[responses(p0,q) for q in range(1,16)]
    for q in range(1,16):
        J = responses(p1,q)/q
        assert J >= 0 and G[q] >= 0
        assert J == sum((-1)**(i-1)*comb(q,i)*G[i] for i in range(1,q+1))/q
    print("Alternating integer-power response identities", len(G)-1)


def simpson(lo,hi,n):
    assert n%2 == 0
    h = (hi-lo)/n
    for i in range(n+1):
        c = 1 if i==0 or i==n else 4 if i%2 else 2
        yield lo+i*h,c*h/3


def positive_integrals():
    # Independent quadrature on a 2-state temporal Wilson kernel.
    # Take u = beta*s^2 to smooth the degenerate Gaussian endpoint.
    beta = 0.53
    t = (1., exp(-2*beta), exp(-2*beta), 1.)
    powers = matrix_powers(t,24)
    worst = 0.
    for n,k in ((3,2),(3,4),(4,5)):
        Z0 = t2(powers[n])
        exact = log(Z0)-log(t2(powers[n*k]))/k
        b0 = powers[n-1]
        tilted = original = square = direct = renormalized = green = 0.
        entropy = [0.]*4
        for s,w in simpson(0.,1.,80):
            u = beta*s*s
            fac = w*beta*s
            f = cnu = cshort = loss = marked = purity = 0.
            for y,q in simpson(-10.,10.,160):
                g = q*exp(-y*y/2)/sqrt(2*pi)
                x = sqrt(u)*y
                a,b = exp(2*x-2*u),exp(-2*x-2*u)
                R = (a,t[1],t[2],b)
                A = two(R,b0)
                B = two((2*a,0.,0.,-2*b),b0)
                p = matrix_powers(A,k)
                Z,H = t2(A),t2(p[k])
                m = t2(two(B,p[k-1]))/H
                z = t2(B)/Z
                C = 0.
                for ell in range(1,k):
                    cov = t2(two(two(B,p[ell-1]),two(B,p[k-ell-1])))/H-m*m
                    assert cov >= -1e-12
                    C += cov
                gh = g*H**(1/k)
                f += gh
                cnu += gh*C
                cshort += g*Z*C/Z0
                loss += g*Z*(z-m)**2/Z0
                prob = g*Z/Z0
                purity += prob*H/Z**k
                marked += prob*(H/Z**k)*(C+(k-1)*(z-m)**2)
                if (n,k) == (3,2):
                    D = tuple((d-z*e)/Z for d,e in zip(B,A))
                    E = tuple(d-e/Z for d,e in zip((1.,0.,0.,1.),A))
                    Ep = matrix_powers(E,3)
                    for j in range(4):
                        J = sum(t2(two(two(D,Ep[p]),two(D,Ep[j-p])))
                                for p in range(j+1))/(j+1)
                        assert J > -1e-12
                        entropy[j] += fac*prob*J
            tilted += fac*cnu/f
            original += fac*(cshort-loss)
            square += fac*loss
            green += fac*marked
            renormalized += fac*marked/purity
            # Vary the temporal seam directly without any Gaussian.
            R = (1., exp(-2*u), exp(-2*u),1.)
            A = two(R,b0)
            B = two((0.,-2*R[1],-2*R[2],0.),b0)
            p = matrix_powers(A,k)
            direct += 2*fac*(t2(B)/t2(A)-t2(two(B,p[k-1]))/t2(p[k]))
        worst = max(worst,abs(tilted-exact),abs(original-exact),abs(direct-exact),
                    abs(renormalized-exact),abs(1-k*green-exp(-k*exact)))
        if (n,k) == (3,2):
            p = [(1+eps*t[1])**n/Z0 for eps in (-1,1)]
            for j in range(1,5):
                exact_q = sum(((1-x)-(1-x)**(j+1))/(j*(j+1)) for x in p)
                worst = max(worst,abs(entropy[j-1]-exact_q))
        assert square > 1e-8
        print("Two-state n=%d k=%d D=%.10g short-law correction=%.10g"
              %(n,k,exact,square))
    assert worst < 1e-7
    print("Quadrature maximum error across 19 identities (numerical): %.3g"%worst)


if __name__ == "__main__":
    periodic_checks()
    band_checks()
    information_checks()
    position_checks()
    bridge_checks()
    quaternion_checks()
    sparse_center_checks()
    low_rank_checks()
    hierarchy_checks()
    sign_checks()
    tree_checks()
    character_checks()
    group_heat_checks()
    cylinder_checks()
    short_law_counterexample()
    green_checks()
    frobenius_checks()
    positive_integrals()
    print("PASS. Finite algebra and quadrature only.")
