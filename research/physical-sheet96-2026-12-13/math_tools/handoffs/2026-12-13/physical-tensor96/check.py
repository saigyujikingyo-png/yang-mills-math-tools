"""Offline integer checks for the single-circle tensor test. No external imports or writes."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt, factorial
from random import Random


def require(test, msg="failed check"):
    if not test:
        raise ArithmeticError(msg)


U = 10**26


def log12(a, b):
    """Directed enclosure of U*log(a/b) for 1 <= a/b <= 2."""
    require(b <= a <= 2*b)
    n = 32
    u = (a-b)*U//(a+b)
    v = u
    lo = 0
    for j in range(n):
        lo += (2*v)//(2*j+1)
        v = (v*u*u)//(U*U)
    # v underestimates U*((a-b)/(a+b))^(2j+1) by < 2 units.
    # The omitted tail is < 1 unit.
    require(9*U < 4*3**(2*n+1))
    return lo, lo+6*n+1


LN2 = log12(2, 1)


def logq(a, b=1):
    require(a > 0 and b > 0)
    if a < b:
        l, h = logq(b, a)
        return -h, -l
    k = a.bit_length() - b.bit_length()
    if a < b << k:
        k -= 1
    l, h = log12(a, b << k)
    return l+k*LN2[0], h+k*LN2[1]


def enc(l, h, places=12):
    require(l <= h)
    m = 10**places
    return [int(l*m//1), int(-((-h*m)//1))]


def verify_coefficients():
    # π by Machin's identity; B(1/2,1/4) by x=1-t² after the fourth root.
    def arc(n, k):
        return sum(F((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(k))
    pi_lo = 16*arc(5, 14)-4*arc(239, 7)
    n = 1 << 15
    t = 10**15
    b_upper = 0
    for j in range(1, n+1):
        x = n*n-j*j
        den = n**6 + x*n**4 + x*x*n*n + x**3
        b_upper += isqrt(t*t*n**6//den)+1
    rho_lo = 3*pi_lo / F(8*b_upper, n*t)
    require(F(359, 200) < rho_lo)
    # Exact half-disk weights, tangency, and primitive of the angular integral.
    rad = F(3, 2)
    mass = 2*(2-1/rad-(rad-F(1, 2))/rad**2)
    require(mass == F(16, 9))
    require(2/mass * 4/rad == 3)
    require(2/mass * 2*rad/3 == F(9, 8))
    for d in map(F, range(2, 48)):
        require(((d+rad)**3-(d-rad)**3)/(3*d*rad) == 2*d + 2*rad**2/(3*d))
        # d/dD [(D+R)^3-(D-R)^3]/(3DR)
        der = (3*d*((d+rad)**2-(d-rad)**2) - ((d+rad)**3-(d-rad)**3))/(3*d*d*rad)
        require(2-der == 2*rad**2/(3*d*d))
    rows = []
    for p in [F(1, 4), F(1, 2), F(3, 4), F(19, 20), F(1)]:
        for r in range(6, 100):
            beta = F(9, 2*(r-1)**2)
            if beta >= p:
                continue
            out = F(7, 4)*p/(p-beta)
            if out < F(359, 200):
                require(F(40, (r-1)**2) < p)
                rows.append((str(p), r, str(out)))
                break
    require(rows[1] == ('1/2', 20, '2527/1408'))
    require(F(7,4)+F(9,10*5**2)==F(1786,1000))
    require(F(7,4)/(1-F(9,20**2)) == F(700,391))
    # Direct Lagrange constant, and the exact radius of the Remez estimate.
    for j in range(1, 151):
        require((12*j)**(j-1) <= 64**j * factorial(j-1))
        require(2*j*2**(16*j) <= 2**(18*j))
    return rows


def matmul(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def matvec(a, v):
    return [sum(x*y for x, y in zip(row, v)) for row in a]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def integer_grid():
    # Symmetric, strictly positive and positive definite stochastic kernels.
    rng = Random(961117)
    count = 0
    for n in (2, 3, 4):
        for _ in range(4):
            m = [[rng.randrange(1, 5) for _ in range(n)] for _ in range(n)]
            t = [[m[i][j]+m[j][i] for j in range(n)] for i in range(n)]
            b = 2*max(map(sum, t))+1
            for i in range(n):
                t[i][i] += b-sum(t[i])
            a = [None, t]
            for _ in range(2, 39):
                a.append(matmul(t, a[-1]))
            for k in range(1, 6):
                d = 2*k
                for L in (4*k+2, 28):
                    c, z = L-d, tr(a[L])
                    mom = F()
                    for i in range(n):
                        R = [F(b*b*x, y) for x, y in zip(a[d][i], a[d+2][i])]
                        # Weighted Schur and the 2k-1 row moment, before summing x.
                        require(sum(v*v*r for v, r in zip(a[c][i], R)) <= b*b*a[2*c-2][i][i]
                                if 2*c-2 < len(a) else
                                sum(v*v*r for v, r in zip(a[c][i], R)) <= b*b*sum(v*v for v in a[c-1][i]))
                        require(sum(v*v*r**(2*k-1) for v, r in zip(a[d][i], R)) <= b**(2*d-2)*a[2][i][i])
                        mom += sum(x*y*r**k for x, y, r in zip(a[d][i], a[c][i], R))/z
                    require(mom*mom <= F(tr(a[2]), b*b))
                    count += 1
    return count


def affine_lines():
    # Uniform random multiple of (1,y,...,y^5) in F_q^6.  k=1.
    # The Fourier eigenvalue is the fraction of roots of a degree <=5 polynomial.
    out = []
    for q in (7, 101, 1009, 10007):
        require(all(q % i for i in range(2, isqrt(q)+1)))
        n = q**6
        mult = {r: comb(q, r)*sum((-1)**j*comb(q-r, j)*(q**(6-r-j)-1)
                                  for j in range(6-r)) for r in range(6)}
        mult[q] = 1
        require(min(mult.values()) > 0 and sum(mult.values()) == n)
        if q == 7:
            direct = Counter()
            row = [[pow(y, i, q) for i in range(6)] for y in range(q)]
            for v in product(range(q), repeat=6):
                direct[sum(sum(a*b for a, b in zip(v, z)) % q == 0 for z in row)] += 1
            require(direct == mult)
        def hat(r):
            y = q*(r-1)
            return 1+y+(y*y-r*(q-1)**2-(q-r))//2
        a = {r: F(1) if r == q else F(q**3-1, q**3)*F(q*r+1, q*q+1) for r in mult}
        mass = lambda j: sum(mult[r]*a[r]**j*hat(r) for r in mult)/n
        K = sum(mult[r]*a[r]**2 for r in mult)
        require(mass(0) == 1 and mass(1) > mass(2) > mass(4) > 0)
        require(mass(2) == (1-F(1, q**3))**2+(1-(1-F(1, q**3))**2)*F(hat(q), n))
        low = mass(2)**2/mass(4)
        require(low**2 <= K and low > F(q*q, 32))
        out.append((q, enc(K, K, 3), enc(low, low, 3)))
    return out


# Signed quaternions, 0=1,1=i,2=j,3=k, bit 4 is the sign.
def mul(x, y):
    a, b = x % 4, y % 4
    flip = a and b and b != a % 3 + 1
    return (x ^ y) ^ (4 if flip else 0)


def inv(x):
    return x ^ (4 if x % 4 else 0)


def real(x):
    return (x == 0)-(x == 4)


def conj(x, h):
    return mul(mul(h, x), inv(h))


def orbit(x):
    return min(tuple(conj(y, h) for y in x) for h in range(4))


def quaternion():
    states = list(product(range(8), repeat=3))
    count = Counter(orbit(x) for x in states)
    reps = sorted(count)
    ix = {x: j for j, x in enumerate(reps)}
    num = [count[x] for x in reps]
    n = len(reps)
    require(n == 176 and sum(num) == 512)
    mag = [sum(mul(a, b) != mul(b, a) for a, b in combinations(x, 2)) for x in reps]
    flat = [j for j in range(n) if not mag[j]]
    require(len(flat) == 92 and sum(num[j] for j in flat) == 176)
    ph = [[tuple(conj(t, h) for t in x) for h in range(4)] for x in reps]
    E = [[Counter(3+sum(real(mul(a, inv(b))) for a, b in zip(x, z)) for z in ys)
          for ys in ph] for x in reps]
    adj = [[0]*n for _ in range(n)]
    for i, x in enumerate(reps):
        for j in range(3):
            for h in (1, 2, 3, 5, 6, 7):
                w = list(x)
                w[j] = mul(h, w[j])
                adj[i][ix[orbit(w)]] += 1
    for i, j in product(range(n), repeat=2):
        require(E[i][j] == E[j][i])
        require(E[i][j][6]*num[j] == 4*int(i == j))
        require(E[i][j][5]*num[j] == 4*adj[i][j])
    visited = {0}
    while True:
        nxt = visited | {j for i in visited for j in flat if adj[i][j]}
        if nxt == visited:
            break
        visited = nxt
    require(visited == set(flat))
    fadj = [[adj[i][j] for j in flat] for i in flat]
    triangles = tr(matmul(matmul(fadj, fadj), fadj))
    require(tr(fadj) == 0 and triangles == 2304)
    print('Q8 flat orbit trace(A^3), derivative of Var',triangles,F(triangles,len(flat)))

    # Generate exact symmetries, checking magnetic and all electric powers.
    actions = []
    for j in range(3):
        for fn in (inv, lambda a: a ^ 4):
            actions.append([ix[orbit(tuple(fn(t) if l == j else t for l, t in enumerate(x)))] for x in reps])
    for shift in (1, 2):
        actions.append([ix[orbit((x[shift], x[1 if shift == 2 else 0], x[0 if shift == 2 else 2]))] for x in reps])
        def rename(t):
            s = 3 if shift == 2 else 2
            return (t & 4) | {1: s, s: 1}.get(t % 4, t % 4)
        actions.append([ix[orbit(tuple(map(rename, x)))] for x in reps])
    for g in actions:
        require(sorted(g) == list(range(n)))
        require(all(mag[i] == mag[g[i]] and num[i] == num[g[i]] for i in range(n)))
        require(all(E[i][j] == E[g[i]][g[j]] for i in range(n) for j in range(n)))
    groups = []
    waiting = set(range(n))
    while waiting:
        init = min(waiting)
        pool, todo = {init}, [init]
        while todo:
            i = todo.pop()
            for g in actions:
                if g[i] not in pool:
                    pool.add(g[i])
                    todo.append(g[i])
        waiting -= pool
        groups.append(sorted(pool))
    require(len(groups) == 7)
    return E, mag, num, groups


def quotient(a, blocks):
    return [[sum(a[I[0]][j] for j in J) for J in blocks] for I in blocks]


def refine(a, origin):
    # Column propagation with identical row sums to every colour.
    blocks = [[origin], [i for i in range(len(a)) if i != origin]]
    while True:
        newer = []
        for I in blocks:
            classes = defaultdict(list)
            for i in I:
                classes[tuple(sum(a[i][j] for j in J) for J in blocks)].append(i)
            newer.extend(map(list, classes.values()))
        if len(newer) == len(blocks):
            return blocks, quotient(a, blocks)
        blocks = newer


def rotor(data, b, s, m, k):
    E, mag, num, groups = data
    n = len(E)
    wt = [num[i]*b**(6-2*mag[i]) for i in range(n)]
    T = [[wt[j]*sum(h*b**t for t, h in E[i][j].items()) for j in range(n)] for i in range(n)]
    H = quotient(T, groups)
    v = [1]*len(H)
    for _ in range(80*b+100):
        y = matvec(H, v)
        v = [1+10**48*z//max(y) for z in y]
    bounds = [F(y, x) for y, x in zip(matvec(H, v), v)]
    lo, hi = min(bounds), max(bounds)
    L, d, c = m*s, k*s, (m-k)*s
    time = {s, d-s, d, c, L-s, L, d+s, L+s, 3*s//2, 2*s}
    Z = Counter()
    items = []
    plus = []
    for G in groups:
        x = G[0]
        blocks, A = refine(T, x)
        w = [1]+[0]*(len(A)-1)
        V = {}
        for t in range(1, L+s+1):
            w = matvec(A, w)
            if t in time:
                Z[t] += len(G)*w[0]
                V[t] = w
        for j, J in enumerate(blocks):
            den = wt[x]
            scale = len(G)*sum(wt[i] for i in J)*V[c][j]
            mass, rem = divmod(scale*V[d][j], den)
            other, res = divmod(scale*V[d-s][j], den)
            require(not rem and not res)
            items.append((mass, other))
            bp, remp = divmod(scale*V[d+s][j], den)
            require(not remp)
            plus.append((mass, bp))
    require(sum(v for _,v in plus) == Z[L+s])
    require(sum(u for u, _ in items) == Z[L])
    require(sum(v for _, v in items) == Z[L-s])
    Klo, Khi = Z[s]/hi**s, Z[s]/lo**s
    require(Khi-Klo < F(1, 10**14))
    sl = sh = 0
    for u, v in items:
        l, h = logq(v*Z[s], u)
        sl += l*u
        sh += h*u
    EL, EH = F(sl, U*Z[L]), F(sh, U*Z[L])
    ll = F(logq(Klo.numerator, Klo.denominator)[0], U)
    lh = F(logq(Khi.numerator, Khi.denominator)[1], U)
    norm = logq(Z[L-s]*Z[s], Z[L])
    D = (F(norm[0], U)-EH, F(norm[1], U)-EL)
    require(D[0] > 0)
    tests = []
    for lam in (1, 4, 16, 2187):
        hits = [min(lam*u, v*Z[s]) for u, v in items]
        # min(1, lam/R) for R=Z_s T_{d-s}/T_d
        w = sum(u*hit*U//(v*Z[s]) for (u, v), hit in zip(items, hits))
        p0, p1 = F(w, U*Z[L]), F(w+len(items), U*Z[L])
        require(sum(hits) <= lam*Z[L])
        require(sum(hits)*Klo <= lam*Z[L-s]*Z[s])
        require(p0*max(0, ll-F(logq(lam)[1], U)) <= D[1]+1)
        tests.append((lam, enc(p0,min(F(1),p1))))
    # B on the original long square, and the new k-th Schur moment.
    Lplus=F()
    Hplus=F()
    pmass=0
    mhi=0
    factor=hi**s
    for u,v in plus:
        l,h=logq(u*Z[L+s],v*Z[L])
        Lplus+=l*u
        Hplus+=h*u
        pmass+=U*u*16*v//(16*v+u*Z[s])
        rhi=U*u*factor.numerator//(v*factor.denominator)+1
        mhi+=u*(rhi**k//U**(k-1)+1)
    moment=F(mhi,U*Z[L])
    B0=F(pmass,U*Z[L])
    B1=F(pmass+len(plus),U*Z[L])
    require(moment**2<=Klo and Lplus>0 and 0<B0<=B1<=16/(16+Klo))
    affinity=F(Z[3*s//2]**2,Z[s]*Z[2*s])
    require(0<affinity<1)
    return dict(b=b, s=s, m=m, k=k, blocks=len(items), K=enc(Klo, Khi),
                plus_entropy=enc(Lplus/(U*Z[L]),Hplus/(U*Z[L])),B_16=enc(B0,B1),
                pair_s_2s=enc(affinity,affinity),
                log_price=enc(EL, EH), reverse_log=enc(ll-EH, lh-EL), entropy=enc(*D), test=tests)



def sector():
    # p=4/3.  Amplitudes r^3 give dual amplitudes r.
    directions = [(1,0),(-1,0),(0,1),(0,-1)]
    for a in range(1, 9):
        for b in range(a+1, 10):
            directions.append((F(b*b-a*a, a*a+b*b), F(2*a*b, a*a+b*b)))
    cnt = 0
    for r, t in product(range(13), repeat=2):
        for x, y in directions:
            realpart = r**4+t**4-r*t*(r*r+t*t)*x
            imagpart = r*t*(r*r-t*t)*y
            require(x*x+y*y == 1 and realpart >= 0)
            require(3*imagpart**2 <= realpart**2)
            cnt += 1
    return cnt


def su_two():
    # Degree-five positive cubature on S^3. Two rational rotations.
    roots = [tuple(F(z if i == j else 0) for i in range(4))
             for j in range(4) for z in (1,-1)]
    roots += list(product([F(1,2),F(-1,2)],repeat=4))
    require(len(set(roots)) == 24)
    def moment(power):
        if any(a%2 for a in power):
            return F()
        m = F(1)
        for a in power:
            for t in range(a//2):
                m *= F(2*t+1,2)
        return m/factorial(1+sum(power)//2)
    sets = [roots, [(F(3*x-4*y,5),F(4*x+3*y,5),F(3*z-4*w,5),F(4*z+3*w,5))
                    for x,y,z,w in roots]]
    val = []
    for nodes in sets:
        require(all(sum(v*v for v in r) == 1 for r in nodes))
        count = 0
        for power in product(range(6),repeat=4):
            if sum(power)>5:
                continue
            def ev(r):
                m = F(1)
                for v,e in zip(r,power):
                    m *= v**e
                return m
            require(sum(map(ev,nodes)) == 24*moment(power))
            count += 1
        require(count == 126)
        # exp(tau x), tau=10 log(21/20).  2*tau<1<6/(2e).
        require(all((10*r[0]).denominator==1 for r in nodes))
        val.append(sum(F(21,20)**int(10*r[0]) for r in nodes)/24)
    require(min(val) < max(val) <= min(val)*64/63)
    return [enc(v,v,14) for v in val]


def residual():
    # Z/2 links. Two legal rewires of the same three-step open arc.
    # Every link label remains shared on incident factors.
    w = (7,5)
    link = (5,1)
    def contraction(bits, ends, d):
        x,y = ends
        total = 0
        for labels in product(range(2),repeat=3):
            a,b,c = (i^j for i,j in zip(bits,labels))
            # untouched path x a b c y, detached path x a y and loop b c.
            edges = (x^a,a^b,b^c,c^y) if not d else (x^a,a^y,b^c,b^c)
            mass = 1
            for z in labels:
                mass *= w[z]
            for z in edges:
                mass *= link[z]
            total += mass
        return total
    reports = list(product(range(2),repeat=3))
    tests = []
    for ends in product(range(2), repeat=2):
        o = [contraction(h, ends, False) for h in reports]
        d = [contraction(h, ends, True) for h in reports]
        o0 = (6**4 + (-1)**sum(ends)*4**4)//2
        d0 = ((6**2 + (-1)**sum(ends)*4**2)//2)*(6**2+4**2)
        require(sum(o)==o0*12**3 and sum(d)==d0*12**3)
        kl = sum(x*logq(x*sum(d),y*sum(o))[1] for x,y in zip(o,d))
        upper = F(kl, U*sum(o))
        require(0 < upper <= F(3,2)*F(logq(7,5)[1],U)**2)
        chain = F()
        # Condition on every prefix of the common report.
        for n in range(3):
            for prefix in product(range(2),repeat=n):
                cond = lambda q,j: sum(z for h,z in zip(reports,q) if h[:n+1]==prefix+(j,))
                g,f = [cond(o,i) for i in (0,1)],[cond(d,i) for i in (0,1)]
                require(max(g)*5<=min(g)*7 and max(f)*5<=min(f)*7)
                for a,b in zip(g,f):
                    chain += F(a*logq(a*sum(f),b*sum(g))[1],U*sum(o))
        require(abs(chain-upper) < F(1,10**21))
        lam=F(2)
        h = [min(1,lam*a/b) for a,b in zip(o,d)]
        p = sum(a*z for a,z in zip(o,h))/sum(o)
        q = sum(b*z for b,z in zip(d,h))/sum(d)
        require(q*d0 <= lam*o0 and p > 0)
        tests.append((ends,enc(upper,upper,8),enc(p,p,8)))
    # Swapped ancillary labels can defeat a one-bit claim without entropy control.
    c = 10**20
    p = F(c,c+1)*min(1,F(c,c))+F(1,c+1)*min(1,F(1,c*c))
    require(p>1-F(1,10**19))
    return tests




def trial_tensors():
    # An actual Z/2 path integral with Boltzmann factors 1 and 1/2.
    # First-failed-face expansion, exact truncated histories, directed lower sums.
    n, N, lam = 5, 5, 2
    l = F(69314718,10**8)
    require(l < F(LN2[0],U) < F(LN2[1],U) < F(7,10))
    delta = F(7,10)**(n+1)/factorial(n+1)
    law = [F(1),F(1,2)]
    rej = [1-z for z in law]
    ap = [sum(l**j/factorial(j) for j in range(n+1))/2,F(1,2)]
    ar = [F(),sum(l**j/factorial(j) for j in range(1,n+2))/2]
    require(all((1-delta)*v<=u<=v for v,u in zip(law+rej,ap+ar)))
    def path(x,y,length,cycle,approx):
        good, bad = (ap,ar) if approx else (law,rej)
        mass = F()
        failure = F()
        count = 0
        for bits in product(range(2),repeat=length-1+cycle):
            raw = (x,)+bits[:length-1]+(y,)
            labels = [a^b for a,b in zip(raw,raw[1:])]
            if cycle:
                loop = bits[length-1:]+(bits[-2],)
                labels += [a^b for a,b in zip(loop,loop[1:])]
            require(len(labels)==length+cycle)
            val = F(1)
            for z in labels:
                failure += val*bad[z]
                val *= good[z]
            mass += val
            count += 1
        require(mass+failure<=count)
        if not approx:
            require(mass+failure==count)
        return mass/count, failure/count
    results=[]
    for scheme in ('A','B'):
        data=[]
        extra = 2 if scheme=='B' else 0
        for approximate in (False,True):
            den,num=F(),F()
            for x,y in product(range(2),repeat=2):
                root = path(x,y,4,0,approximate)[0]**2
                o,of = path(x,y,4+extra,0,approximate)
                d,df = path(x,y,2+extra,2,approximate)
                fail = (lam*of+df)/(lam+1)
                prob = lam*o/(lam+1)*sum(fail**t for t in range(N))
                if not approximate:
                    require(prob == lam*o/(lam*o+d)*(1-fail**N))
                num += root*prob
                den += root
            data.append(num/den)
        lower = (1-delta)**8*data[1]
        require((1-delta)**(16+N*(4+extra))*data[0] <= lower <= data[0])
        results.append((scheme,enc(lower,lower,8),enc(data[0],data[0],8)))
    return results


def tensor_rates():
    # Directed rare-event square-root distances.  Work at U**(-1) precision.
    def sqrtlog(x,y,n):
        lo,hi=logq(x,y)
        require(lo>0)
        return isqrt(lo*U//n),1+isqrt(hi*U//n)
    def gap(xx,yy):
        l,h=xx
        a,b=yy
        return F(max(0,l-b)**2,U*U),F(max(0,h-a)**2,U*U)
    rows=[]
    # P=(1/2,1/2), Q=(1/5,4/5), alpha=2 tilt R=(4/5,1/5).
    alpha2 = F(logq(25,16)[1],2*U)
    # D(R|Q) = log(4^3)/5 ; D(R|P)=log(8^4*2/5^5)/5
    lim = gap(sqrtlog(4**3,1,5),sqrtlog(8**4*2,5**5,5))
    require(lim[0] > alpha2)
    last=0
    for n in (10,50,250,1250,6250):
        v=comb(n,n//5)
        r=gap(sqrtlog(5**n,v*4**(n//5),n), sqrtlog(2**n,v,n))
        require(last < r[0] <= r[1] < lim[0])
        last = r[1]
        rows.append((n,enc(*r,places=9)))
    require(r[0]>alpha2)
    # Non-simple vacuum, exact thermal projector expenditures and alpha-moments.
    spectrum=(F(1),F(1),F(1,2),F(1,3))
    K=lambda n: sum(z**n for z in spectrum)
    for s,L in ((1,2),(1,7),(2,21)):
        Q=[z**s/K(s) for z in spectrum]
        P=[z**L/K(L) for z in spectrum]
        for m in range(1,5):
            mass=sum(Q[:m])
            R=[q/mass if i<m else F() for i,q in enumerate(Q)]
            for alpha in range(2,13):
                require(sum(q*(r/q)**alpha for q,r in zip(Q,R)) == mass**(1-alpha))
                value=K(s+alpha*(L-s))*K(s)**(alpha-1)/K(L)**alpha
                require(sum(q*(p/q)**alpha for p,q in zip(P,Q))==value)
                require(value<=(K(s)/K(L))**(alpha-1))
    # Layer-cake bound for all prefixes, counting the double vacuum together.
    for s in (1,2,3):
        thermal=[z**s for z in spectrum]
        for weights in ((2,1,4,3),(7,13,5,0),(0,1,2,10)):
            upper=max(sum(weights[:i])/sum(thermal[:i]) for i in (2,3,4))
            for j in (1,2,9):
                num=sum(a*z**j for a,z in zip(weights,spectrum))
                den=sum(a*z**j for a,z in zip(thermal,spectrum))
                require(num/den<=upper)
    return rows,enc(*lim,places=9)



def geom_checks():
    # Four-point obstruction, entirely rational arguments to the logs.
    z = F(11,10)
    ch = lambda n: (z**n+z**(-n))/2
    loglo = lambda v:F(logq(v.numerator,v.denominator)[0], U)
    loghi = lambda v:F(logq(v.numerator,v.denominator)[1], U)
    diag = (7*ch(2)+1)/8
    cross = (7*ch(1)+ch(49))/(8*ch(1))
    dlow, dhigh = loglo(diag)+loglo(cross)/600,loghi(diag)+loghi(cross)/600
    rlow, rhigh = 2*loglo(z)**2,2*loghi(z)**2
    require(rhigh<F(18169,10**6) < F(19181,10**6)<dlow)
    # Lazy torus Fourier comparison; every possible number of odd coordinates.
    for n in range(1,76):
        m = 2*(isqrt(n-1)+1)
        for b in range(n+1):
            require(4*b <= 2*m*m*(1-F(m*m-4,m*m)**b))
    # One cusp at r. Its distance kernel is bounded by the squared
    # difference of square roots, with exact optimizer for r>t.
    def tent(s,t,r,al):
        h=lambda u:max(r-u,0)
        return (h(s+al*(t-s))-al*h(t)+(al-1)*h(s))/(al*(al-1))
    count=0
    for j in range(2,28):
        for l in range(1,j):
            s,r,t = F(1), F(j*j+1), F(j*j-l*l+1)
            best=F(j,j-l)
            require(tent(s,t,r,best)==(j-l)**2)
            for al in (F(11,10),F(6,5),F(3,2),F(2),F(3),F(20),best*2):
                require(0<=tent(s,t,r,al)<=(j-l)**2)
                require(tent(s,t,(s+t)/2,al)==(t-s)/(2*al))
                require(tent(s,t,s,al)==0)
                count+=1
    # Exact monotone-coordinate variance bound in the Gaussian comparison.
    for i,j in combinations(range(8),2):
        base=[F(t+1,2) for t in range(8)]
        rows=[[F(max(t-a+1,0),2) for t in range(8)] for a in range(8)]
        diff=[u-v for u,v in zip(rows[i],rows[j])]
        require(sum(z*z for z in diff)<=sum(z*b for z,b in zip(diff,base)))
    return dict(edge_upper=enc(rlow,rhigh),diagonal_lower=enc(dlow,dhigh),tent_tests=count)


def three_endpoints():
    # Check exact cancellation for arbitrary logs and half-times, no spectral
    # or monotonicity assumptions. Units t0=4 keep half-periods integral.
    for N in range(2,31):
        L=4*2**N
        a,b=2-F(2,2**N),1-F(2,2**N)
        weights=Counter()
        for j in range(1,N):
            t=4*2**j
            for start,finish,coeff in ((t//2,3*t//2,2),(t,2*t,1)):
                c=coeff*(1-F(1,2**j))
                weights[start]+=c
                weights[finish]+=c
                weights[(start+finish)//2]-=2*c
        weights[L//2]+=a
        weights[L]+=a
        weights[3*L//2]-=a
        require({k:v for k,v in weights.items() if v}=={4:1,L:a+b,3*L//2:-a})
        require(sum(abs(v)*k for k,v in weights.items())==6*(L-4))
    # Fidelity cannot replace thermal Euclidean positions. Degeneracy B^4
    # at energy log B, so the kink by rescaling is at t=4.
    for B in (10,100,1000,10000):
        K=lambda t: 1+F(B)**(4-t)
        H=lambda a,b: K((a+b)//2)**2/(K(a)*K(b))
        require(H(2,4)>F(1,2) and H(4,6)>F(1,2))
        require(H(2,6)<F(1,16))
    return '29 exact weighted cancellations, 4 thermal triangle obstructions'


def circles():
    # Positive convolution T=[[3,1],[1,3]]/4, heat eigenvalues 1,1/2.
    K=lambda j:1+F(1,2**j)
    def endpoints(n):
        return [F(1+(-1)**(x^y)*F(1,2**(n//2)),2)
                for x,y in product(range(2),repeat=2)]
    def H(a,b):
        A,B=endpoints(a),endpoints(b)
        hs=F()
        hs2=F()
        for i,j in product(range(4),repeat=2):
            u,v=A[i]*B[j],A[j]*B[i]
            hs += u*u*2*u*v/(u*u+v*v)
            hs2 += (u-v)**2
        require(hs==K((a+b)//2)**2)
        require(hs2==2*(K(a)*K(b)-hs))
        return hs/(K(a)*K(b))
    for N in range(2,7):
        t=[4*2**j for j in range(N+1)]
        n=2**(N-1)
        rhs = K(t[N-1])**(2*n-1)/K(t[N])**(n-1)
        for j in range(1,N):
            u=t[j]
            h=H(u//2,3*u//2)**2*H(u,2*u)
            require(h==K(u)**3/(K(u//2)**2*K(2*u))<=1)
            rhs /= h**(n-n//(2**j))
        require(rhs==K(t[0])**n)
    # Piecewise-linear log heat trace, in a multiplicative rational encoding:
    # exp of each signed sum, on nonuniform knots and with endpoint correction.
    t=(2,5,8,12,18,30,42)
    d=12
    slope=[None] + [(K(b)/K(a))**(d//(b-a)) for a,b in zip(t,t[1:])] + [F(1)]
    a=[None]+[v/u for u,v in zip(slope[1:],slope[2:])]
    require(all(x>=1 for x in a[1:]))
    for i,u in enumerate(t):
        mass=K(t[-1])**d
        for b,x in zip(t[1:],a[1:]):
            mass*=x**max(b-u,0)
        require(mass==K(u)**d)
    return '30 circle pairs, 5 dyadic grids, 7 nonuniform knots'

if __name__ == '__main__':
    print('geometry (scale 10^12)',geom_checks())
    print('circles',circles(),three_endpoints())
    print('positive lower sums A,B bounds and exact trials (scale 10^8)',trial_tensors())
    print('tensor event gap and limit (scale 10^9)',tensor_rates())
    print('coefficient rows p,k,exponent', verify_coefficients(), flush=True)
    print('sector tests',sector(),flush=True)
    print('SU(2) one-link averages (scale 10^14)',su_two(),flush=True)
    print('common-label chain upper and bit (scale 10^8)',residual(),flush=True)
    print('integer moment systems', integer_grid(), flush=True)
    print('finite-field rows q,K,lower (scale 1000)', affine_lines(), flush=True)
    model = quaternion()
    print('Q8 intervals (scale 10^12)', flush=True)
    for b in (8, 48):
        print(rotor(model, b, 4, 81, 21), flush=True)
