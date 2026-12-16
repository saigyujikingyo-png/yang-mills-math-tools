"""Offline checks for the finite identities in FT1-61 and FC1-2. Standard library."""
from fractions import Fraction as Q
from itertools import product
from math import comb, cos, log, pi, sqrt
from random import Random

COUNTS = {}


def verify(label, condition):
    if not condition:
        raise AssertionError(label)
    COUNTS[label] = COUNTS.get(label, 0) + 1


def probs(weights):
    s = sum(weights)
    return [Q(x, s) for x in weights]


def tv(p, r):
    return sum(abs(x - y) for x, y in zip(p, r)) / 2


def vecmat(v, a):
    return [sum(x * y for x, y in zip(v, c)) for c in zip(*a)]


def mul(a, b):
    return [vecmat(row, b) for row in a]


def mix(a, b, t):
    return [[t*x + (1-t)*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def part(q, labels):
    return [probs([x if v == key else 0 for x, v in zip(q, labels)])
            for key in labels]


def qtile(xs, p, a):
    total = Q(0)
    for x, weight in sorted(zip(xs, p)):
        total += weight
        if total >= a:
            return x
    raise ArithmeticError("quantile not attained")


def check_quantile():
    # In FT3 take exp(R)=2**k. The upper bound 2/k is rational and
    # dominates 1/(k log(2)). All inequalities below use exact fractions.
    rng = Random(813131)
    for it in range(24):
        n = 4 + it % 4
        q = probs([rng.randint(1, 11) * 2**rng.randrange(0, 13) for _ in range(n)])
        labels = [rng.randrange(n//2 + 1) for _ in range(n)]
        b0 = part(q, labels)
        b1 = part(q, [rng.randrange(3) for _ in range(n)])
        b = mix(b0, b1, Q(2**it-1, 2**it))
        b = mix(b, [q]*n, Q(2**(it+1)-1, 2**(it+1)))
        b2 = mul(b, b)
        eps = 2 * sum(qi * tv(x, y) for qi, x, y in zip(q, b, b2))
        d = [[a/r for a, r in zip(row, q)] for row in b]
        ids = range(n)
        verify("FT2 symmetric", d == [list(x) for x in zip(*d)])
        verify("FT2 stochastic", vecmat(q, b) == q)
        verify("FT2 block", mul(b0, b0) == b0)
        rowtv = sum(q[i]*b[i][j]*tv(b[i], b[j]) for i in ids for j in ids)
        chain = [(x, y, z, q[x]*b[x][y]*b[y][z]) for x in ids for y in ids for z in ids]
        both = sum(q[x]*q[y]*b[y][z]*max(0, d[x][y]-d[x][z])
                   for x, y, z, _ in chain)
        verify("FT5 positive part", both == rowtv)
        delta, gamma = Q(1, 16), Q(1, 4)
        low = [qtile(row, br, delta) for row, br in zip(d, b)]
        high = [qtile(row, br, 1-gamma) for row, br in zip(d, b)]
        for k in (1, 2, 6, 31):
            M = 2**k
            zr = eps + Q(2, k) + Q(1, M)
            for pos in (0, 1):
                tail = sum(p for x,y,z,p in chain
                           if d[x][z] > M * (d[x][y] if pos == 0 else d[y][z]))
                verify("FT3 permutation", tail <= Q(1, M))
            for t in (low, high):
                event = sum(p for x,y,z,p in chain
                            if d[x][y] >= t[x] and M*M*d[y][z] < t[x])
                verify("FT3 conditional", event <= zr)
                event2 = sum(q[x]*b[x][y] for x in ids for y in ids
                             if d[x][y] >= t[x] and M*M*low[y] < t[x])
                verify("FT4 comparison", event2 * delta <= event)
            bad = sum(q[x] for x in ids if high[x] > M**4 * low[x])
            verify("FT4 quantiles", bad*gamma <= 2*zr/delta + delta)
        for x in ids:
            r = d[x]
            D = 16
            v = [min(z, 2*D*low[x]) for z in r]
            e = sum(q[y]*b[y][z]*(v[y]-v[z])**2 for y in ids for z in ids)
            ip = 2*sum(z*(a-c) for z, a, c in zip(v, b[x], b2[x]))
            err = 2*tv(b[x], b2[x])
            verify("FT5 energy", 0 <= e <= ip <= 4*D*low[x]*err)
            kept = sum(q[y]*b[y][z]*max(0, r[y]-r[z])
                       for y in ids for z in ids if low[x] <= r[y] <= D*low[x])
            verify("FT5 Cauchy", kept**2 <= 4*D*err)
        # Coupled rejection sampling gives exact equality if rows agree.
        for i in ids:
            for j in ids:
                inter = sum(min(u, v) for u, v in zip(b[i], b[j]))
                union = sum(max(u, v) for u, v in zip(b[i], b[j]))
                verify("FT2 common candidate", 1-inter/union <= 2*tv(b[i], b[j]))
        # Average rows in a partition. The mean L1 cost to the within-class
        # resampling law equals exactly twice the crossing mass.
        av = mul(b0, b)
        crossing = sum(q[i]*b[i][j] for i in ids for j in ids if labels[i] != labels[j])
        verify("FT2 crossing", sum(q[i]*tv(av[i], b0[i]) for i in ids) == crossing)
        # A symmetric sub-Markov kernel needs its row deficit included.
        D = [[b[i][j] if labels[i] == labels[j] else 0 for j in ids] for i in ids]
        r = [1-sum(row) for row in D]
        D2 = mul(D, D)
        verify("FT8 deficit", sum(q[i]*(sum(D[i])-sum(D2[i])) for i in ids)
               == sum(qi*v*(1-v) for qi,v in zip(q, r)))
        missing = sum(x*y for x,y in zip(q, r))
        if missing:
            fill = [[D[i][j] + r[i]*r[j]*q[j]/missing for j in ids] for i in ids]
            verify("FT8 fill", all(sum(row) == 1 for row in fill) and vecmat(q, fill) == q)


def check_semigroup():
    # Unequal classes 0..3 form the D part. Last class is an ordinary
    # bounded-density atom whose report is unbiased. Time multiplication
    # is exact for any two survival parameters a and b.
    q = probs([1, 2, 2, 1, 3, 4, 1, 6, 2, 9])
    labels = [0,0,1,1,2,2,3,3,4,4]
    n, m = len(q), 5
    ids = range(n)
    p = [sum(q[i] for i in ids if labels[i] == j) for j in range(m)]
    P = part(q, labels)
    G = [q]*n
    D = [row if lab != m-1 else [Q(0)]*n for lab, row in zip(labels, P)]
    verify("FT9 partial", mul(D,D) == D and sum(p[:-1]) < 1)
    verify("FT9 projection", mul(P,P) == P and mul(P,G) == mul(G,P) == G)
    # A bounded Bernoulli test with exactly zero weighted mean drift.
    d = [Q(1,4), -Q(1,4), Q(-1,5), Q(1,5), Q(0)]
    rates = [Q(1,2) + x for x in d]
    # Inside each class introduce different rates, retaining class means.
    report = []
    for j in range(m):
        report += [rates[j]+q[2*j+1]/5, rates[j]-q[2*j]/5]
    base = sum(qi*fi for qi,fi in zip(q,report))
    verify("FT20 rates", base == Q(1,2))
    du = sum(mass*abs(r-base) for mass,r in zip(p,rates))
    verify("FT28 nonzero", du > 0)
    for a in (Q(1,7), Q(1,2), Q(3,4)):
        K = mix(P,G,a)
        verify("FT6 normalized", vecmat(q,K) == q)
        # Centering a test in a block kills both flanking conditional averages.
        for j in range(m):
            F = [v-rates[j] if k == j else 0 for v,k in zip(report, labels)]
            centered = [[row[i]*F[i] for i in ids] for row in K]
            verify("FT17 centered insertion", all(v == 0 for row in mul(centered,K) for v in row))
            verify("FT31 centered", all(sum(f*u for f,u in zip(F,row)) == 0 for row in K))
        # Conditional U probability on the right endpoint of a stationary path.
        actual = vecmat([q[i]*report[i] for i in ids],K)
        verify("FT28 row", all(actual[i]-base*q[i] == a*q[i]*d[labels[i]] for i in ids))
        verify("FT28 TV", sum(abs(actual[i]-base*q[i]) for i in ids) == a*du)
        for b in (Q(1,7), Q(1,2), Q(3,4)):
            K2 = mix(P,G,b)
            verify("FT6 closure", mul(K,K2) == mix(P,G,a*b))
            loss = Q(0)
            law = [[Q(0)]*m for _ in range(3)]
            observed = [Q(0)]*3
            for x in ids:
                for y in ids:
                    by_class = [Q(0)]*m
                    marked = [Q(0)]*m
                    for z in ids:
                        mass = q[z]*K[z][x]*K2[z][y]
                        by_class[labels[z]] += mass
                        marked[labels[z]] += mass*report[z]
                    verify("FT57 conditional", marked == [t*r for t,r in zip(by_class,rates)])
                    # Give a noisy function of the two outside points.
                    for k in range(3):
                        chance = Q(1,9)+Q(2,3)*(k == (x+2*y)%3)
                        for j in range(m):
                            law[k][j] += by_class[j]*chance
                        observed[k] += sum(marked)*chance
                    signed = sum(marked)-base*sum(by_class)
                    i,j = labels[x],labels[y]
                    predicted = q[x]*q[y]*(a*b*d[i]*(i == j)/p[i] +
                                         a*(1-b)*d[i]+b*(1-a)*d[j])
                    verify("FT30 expansion", signed == predicted)
                    loss += abs(signed)
            verify("FT30 endpoints", max(a,b)*du <= loss <= (a+b-a*b)*du)
            adv = sum(abs(obs-base*sum(row)) for obs,row in zip(observed,law))
            posterior = sum(abs(sum(t*r for t,r in zip(row,d))) for row in law)
            verify("FT58 posterior", adv == posterior <= loss)
            for threshold in (Q(11,10), Q(3,2), Q(4)):
                high = [(t,u*sum(row)) for row in law for t,u in zip(row,p)
                        if t > threshold*sum(row)*u]
                verify("FT59 likelihood", threshold*sum(r for t,r in high)
                       <= sum(t for t,r in high) <= 1)
    # A pair of independent bits and their parity need a joint calculation.
    parity = [Q(int((x ^ y) == z),4) for x in (0,1) for y in (0,1) for z in (0,1)]
    verify("FT30 parity", tv(parity, [Q(1,8)]*8) == Q(1,2) and
           all(parity[i]+parity[i+2] == Q(1,4) for i in (0,1,4,5)) and
           all(parity[i]+parity[i+4] == Q(1,4) for i in range(4)))


def check_schedules():
    for L in (8, 19, 131, 501, 1201):
        A = 5
        N = 16*A*L
        for l in range(2, 3*L+1):
            step = N//(2*A*l)
            lo, extra = divmod(N,step)
            verify("FT15 schedule", lo >= A*l and lo*step+extra == N
                   and 4*A*l*step >= N and 2*A*l*step <= N)
    # Requiring survival at every sample is strictly stronger than requiring a
    # small expected fraction of failures, even for an iid chain.
    for m in (8,16,32):
        verify("FT16 fraction", (1-Q(1,m))**(m*m) < Q(1,m))
    # Evidence in the correct order uses only tests with prior >= own prior.
    # A lighter index tested on a heavier class may be spuriously perfect.
    n = 64
    p = probs(range(n,0,-1))
    a = [[int(i == j) for i in range(n)] for j in range(n)]
    scores = [[max(x, int(p[i] < p[j])) for i,x in enumerate(row)]
              for j,row in enumerate(a)]
    pick = [max((i for i,x in enumerate(row) if x), key=lambda i:p[i]) for row in scores]
    verify("FT19 own chart", all(scores[j][i] == a[j][i] for i in range(n)
                                for j in range(n) if p[i] >= p[j]))
    verify("FT20 heaviest", pick == list(range(n)))
    yes = sum(p[j]*p[k] for j in range(n) for k in range(n)
              if scores[k][pick[j]] and scores[j][pick[k]])
    wrong = sum(p[j]*p[k] for j in range(n) for k in range(n)
                if scores[k][pick[j]])
    verify("FT34 mutual", yes == sum(mass**2 for mass in p) <= max(p))
    verify("FT34 unilateral fails", wrong == (1+yes)/2 > Q(1,2))


def check_thresholds():
    # Full-support positive semigroup. At time one exp(c)=2, so the active
    # row law is q and the ordinary diagonal is (1+q_i)/(h+1).
    for m in (4,16,64,256):
        h = m*m
        high = (1-Q(1,m))/m
        low = Q(1,m)/(h-m)
        top = m*high
        verify("FT24 rare", top == 1-Q(1,m) and (m+top)/(h+1) <= Q(2,m))
        collision = m*high**2 + (h-m)*low**2
        same = Q(1,2) + collision/2
        verify("FT24 full", collision <= Q(1,m) and same-collision/2 == Q(1,2))
    # FT23 alone. On the N-cycle a lazy step has eigenvalues cos^2(pi*j/N).
    # Exact walk counts check the Fourier evaluation with an explicit tolerance.
    for n in (16,32,64):
        counts = [1]+[0]*(n-1)
        kmax = n*n//8
        for k in range(1,kmax+1):
            counts = [counts[i-1]+2*counts[i]+counts[(i+1)%n] for i in range(n)]
            if k in (1,n,kmax):
                verify("FT23 walk mass", sum(counts) == 4**k)
                e = sum(cos(pi*j/n)**(2*k) for j in range(n))
                verify("FT23 Fourier", abs(e-float(Q(n*counts[0],4**k))) < 2e-11)
                verify("FT23 heat", e <= 1+sqrt(pi/(4*k))*n+1e-10)
        E1 = -2*n*n*log(cos(pi/n))
        verify("FT26 not from FT23", E1 > 2 and abs(E1-pi*pi) < 1)


def check_fixed_time():
    # A fixed nonzero duration need not have survival probability near one.
    # The conditional path endpoints of a vanishing-mass class converge to
    # the normalized class row, before conditioning survival.
    for power in (1, 4, 10):
        for h in (16,256,65536):
            a = Q(1,2**power)
            b = Q(1,2**(2*power))
            row = a*b+(1-a*b)/h
            through = (a+(1-a)/h)*(b+(1-b)/h)
            off = (h-1)*(1-a)*(1-b)/h**2
            verify("FT37 midpoint", row == through + off and
                   0 <= row - a*b < Q(1,h) and 0 <= off < Q(1,h))
    # A random table from the marginal hits a test with prior >= d/M with
    # probability at least 1 - 1/(1+d) by Bernoulli's inequality.
    for d in (Q(1,8),Q(1,4),Q(1,2)):
        for size in (1,2,7,17,64):
            verify("FT41 random table", 1-(1-d/size)**size >= d/(1+d))
    # Each of the three nonempty same-class terms charges an actual endpoint.
    q = probs([1,2,3,4,5])
    p = part(q, [0,0,1,1,2])
    D = [row if i < 4 else [Q(0)]*5 for i,row in enumerate(p)]
    G = [q]*5
    for u,v in ((Q(1,3),Q(2,5)),(Q(1,2),Q(1,2))):
        K,K2 = mix(p,G,u),mix(p,G,v)
        for x,y in product(range(5), repeat=2):
            base = sum(q[i]*K[i][x]*K2[i][y] for i in range(5))
            left = sum(q[i]*u*D[i][x]*K2[i][y] for i in range(5))
            right = sum(q[i]*(K[i][x]-u*D[i][x])*v*D[i][y] for i in range(5))
            verify("FT40 charge", 0 <= left + right <= base and
                   (x < 4 or left == 0) and (y < 4 or right == 0))


def check_counter():
    # Given the group sum, any proper subset of the shares is uniform.
    for h in (2,4,8):
        counts = {}
        for a,b,c in product(range(h), repeat=3):
            key = (a,b,a ^ b ^ c)
            counts[key] = counts.get(key,0) + 1
        verify("FC1 hidden sum", len(counts) == h**3 and set(counts.values()) == {1})
    # Enumerate small complete sign arrays. The mean-zero likelihood columns
    # are orthogonal, including tests which use the entire array adaptively.
    for h,n in ((2,3),(4,2)):
        for e in (Q(1,4),Q(1,2)):
            columns = []
            for row in product((-1,1), repeat=h*n):
                vals = []
                for j in range(h):
                    l = Q(1)
                    for i in range(n):
                        l *= 1+e*row[i*h+j]
                    vals.append(l-1)
                test = 1 if row[0]*row[-1] > 0 or row[1] > 0 else -1
                columns.append((vals,test))
            size = len(columns)
            var = (1+e*e)**n-1
            for j,k in product(range(h),repeat=2):
                val = sum(row[j]*row[k] for row,_ in columns)/size
                verify("FC2 orthogonal", val == (var if j == k else 0))
            second = sum((sum(row)/h)**2 for row,_ in columns)/size
            verify("FC2 mixture", second == var/h)
            bessel = sum((sum(row[j]*f for row,f in columns)/size)**2 for j in range(h))
            verify("FC2 single test", bessel <= var)
            data = [1+((1+e*e)**k-1)/h for k in (1,3,7)]
            verify("FC2 resets", data[0]*data[1]*data[2] <= 1+((1+e*e)**11-1)/h)
    # With n=256,e=1/2, the signal-to-noise ratio squared is exactly 64.
    n,e = 256,Q(1,2)
    def hit(p):
        return sum(comb(n,k)*p**k*(1-p)**(n-k) for k in range(n+1)
                   if 2*k-n > n*e/2)
    null,alt = hit(Q(1,2)),hit((1+e)/2)
    verify("FC2 classifier", null <= Q(1,16) and alt >= Q(15,16)
           and (alt-null)/2 >= Q(7,16))


def check_two_lags():
    # Two-state blocks with exp(-u) a rational. c=1. Time variables are
    # represented only by their exact exponentials.
    group_weights = probs([2**(7-i) for i in range(8)])
    q = [p/2 for p in group_weights for _ in range(2)]
    points = range(len(q))

    def row(r, x):
        i = x//2+1
        return [(1-r)*q[y] +
                (r*(1+(1 if x == y else -1)*r**i)/2 if x//2 == y//2 else 0)
                for y in points]

    for a,b in ((Q(1,2),Q(9,10)), (Q(2,3),Q(99,100)), (Q(7,8),Q(19,20))):
        Ku = [row(a,x) for x in points]
        Kv = [row(b,x) for x in points]
        verify("FT45 group kernel", mul(Ku,Kv) == [row(a*b,x) for x in points])
        D = [[y-x for x,y in zip(r,s)] for r,s in zip(Ku,Kv)]
        for x in points:
            verify("FT45 row threshold", tv(Ku[x],Kv[x]) <= b-a+a/2 <= 1-a/2)
        # At fixed u one must choose i large enough before v tends to zero.
        # For an eight-pair truncation and exp(-u)=7/8, i=8 is too small.
        if a == Q(7,8):
            verify("FT45 early index", tv(Ku[-1],row(Q(1),len(q)-1)) < Q(1,2))
        i = 64
        mass = Q(1, 2**i-1)
        holding = a*(1+a**i)/2+(1-a)*mass/2
        verify("FT45 threshold strict", 1-holding > Q(1,2))
        rho = Q(1,3)
        residual = sum(q[i]*max(Q(0),sum(map(abs,D[i]))-rho)**2 for i in points)
        for k in (1,2,3):
            for i in (1,4,8):
                # The antisymmetric vector in class i has squared mass p_i.
                amp = abs(b**(i+1)-a**(i+1))**k
                lhs = group_weights[i-1] * max(Q(0),amp-rho**k)**2
                rhs = residual * sum(rho**j for j in range(k))**2
                verify("FT43 clipping", lhs <= rhs)
        for c in (Q(1), Q(4,5), Q(3,2)):
            for i in points:
                d = [x-c*y for x,y in zip(Kv[i],Ku[i])]
                eigen = b**(i//2+2)-c*a**(i//2+2)
                verify("FT44 signed", abs(eigen) <= sum(map(abs,d)))


def check_common_mass():
    # Single-site classes for the strictly positive reset model. The
    # ordinary heat diagonal at exp(cs)=2 is exactly (1+q)/(h+1).
    for h in (4, 16, 64, 256):
        q = probs([(i+1)**2 for i in range(h)])
        ordinary = [(1+x)/(h+1) for x in q]
        verify("FT47 lower envelope", sum(max(0,Q(1,h)-p) for p in ordinary) <= Q(1,h+1))
        for B in (Q(1,2), Q(1), Q(3)):
            joint = [min(x,B*y) for x,y in zip(q,ordinary)]
            approximation = [min(x,B/h) for x in q]
            verify("FT46 exact envelope", sum(abs(a-b) for a,b in zip(joint,approximation))
                   <= 2*B/(h+1))
            tail = sum(x for x in q if h*x > 2*B)
            verify("FT51 tail", tail <= 2*(1-sum(approximation)))
        # Ordinary time D with exp(cD)=8, and retained time b with exp(cb)=2.
        # Only diagonal and aggregated off-diagonal parts are needed.
        ordinary_diag = [(1+x)*(1+3*x)/(h+7) for x in q]
        cold_diag = [x*(1+x)/2 for x in q]
        off = (1-sum(x*x for x in q))*min(Q(3,h+7),Q(1,2))
        common = sum(min(x,y) for x,y in zip(ordinary_diag,cold_diag))+off
        model = sum(min(x/2,Q(1,h)) for x in q)
        verify("FT52 paths", abs(common-model) <= Q(18,h))
    # FT50 is a rowwise comparison, no assumption of uniform class weights.
    for v in product((0,1,2,3,5), repeat=4):
        total, high, squares = sum(v), max(v), sum(x*x for x in v)
        verify("FT50 matching", 0 <= total*total-high*high <= 2*(total*total-squares))


def check_grid():
    # Every cold class contains two distinguishable points. On the complement
    # of their union retain both original points in the state, only collapsing
    # them to a star when evaluating the posterior of the middle label.
    for h, outside in ((4,0),(5,2),(8,2)):
        n = 2*h+outside
        state = [i//2 for i in range(2*h)] + list(range(h,h+outside))
        label = [min(s,h) for s in state]
        q = probs([1+(i*i+i)%13 for i in range(n)])
        ids = range(n)
        p = [sum(q[i] for i in ids if label[i] == j) for j in range(h+1)]
        P = part(q,state)
        a,b = Q(2,5),Q(3,7)
        beta = (1-a)*(1-b)
        K = mix(P,[q]*n,a)
        L = mix(P,[q]*n,b)
        verify("FT53 resampling", mul(mul(P,K),P) == K and mul(mul(P,L),P) == L)
        if outside:
            T = part(q,label)
            verify("FT53 outside", mul(mul(T,K),T) != K)
        same = [Q(0)]*h
        back = [Q(0)]*h
        fresh = [Q(0)]*h
        D = 3
        rare = low = known = Q(0)
        ks = (1,3,6,10)
        misses = {k:Q(0) for k in ks}
        for x,y in product(ids,repeat=2):
            ratio = K[x][y]/q[y]
            if label[x] < h and label[x] == label[y]:
                verify("FT60 same", ratio*p[label[x]] == a+(1-a)*p[label[x]])
            elif state[x] != state[y]:
                verify("FT60 different", ratio == 1-a)
            verify("FT61 diagonal", ratio**2 <= K[x][x]*K[y][y]/(q[x]*q[y]))
            along = [Q(0)]*(h+1)
            for z in ids:
                along[label[z]] += q[z]*K[z][x]*L[z][y]
            total = sum(along)
            for j,mass in enumerate(along):
                given = mass/total
                if j < h and label[x] == label[y] == j:
                    same[j] += mass
                    back[j] += total-mass
                if j == h or j in (label[x],label[y]):
                    known += mass*(given < Q(1,D))
                    continue
                fresh[j] += mass
                low += mass*(D*given < p[j])
                rare += p[j]*q[x]*q[y]*(given > D*p[j])
                for k in ks:
                    misses[k] += mass*(k*p[j] < 1)
        for j,t in enumerate(p[:h]):
            verify("FT54 all same", same[j] == t*(a+(1-a)*t)*(b+(1-b)*t))
            verify("FT54 return", back[j] == beta*t*t*(1-t))
            verify("FT54 ends", same[j]+back[j] == t*(a*b+(1-a*b)*t))
            verify("FT55 conditional", fresh[j] == beta*t*(1-t)**2)
        verify("FT55 tails", D*rare <= 1 and D*low <= 1 and D*known <= 3)
        for k in ks:
            model = beta*sum(t for t in p[:h] if k*t < 1)
            verify("FT56 lists", 0 <= model-misses[k] <= 2*beta*max(p[:h]))


def main():
    check_quantile()
    check_semigroup()
    check_schedules()
    check_thresholds()
    check_fixed_time()
    check_counter()
    check_two_lags()
    check_common_mass()
    check_grid()
    print("FT finite checks passed:", sum(COUNTS.values()), "checks in", len(COUNTS), "groups")
    print("Exact rational or integer except FT23 Fourier/heat and FT26 cycle energy.")


if __name__ == "__main__":
    main()
