"""Finite offline checks for QT1-38, independent of Wilson gap claims."""
import argparse
import os
import subprocess
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from functools import lru_cache
from math import pi, cos, log, log1p, isclose, gcd, sqrt
from random import Random

checks = Counter()
rng = Random(8889169)
HERE = Path(__file__).resolve().parent


def verify(name, result):
    if not result:
        raise AssertionError((name, checks[name]))
    checks[name] += 1


def pp(x):
    return max(Q(x), Q(0))


def tents():
    for q in [2] + list(range(4, 133, 4)):
        a, p = Q(2, q), Q(q, q-1)
        for q1 in sorted({2, 4, 8, 12, 16, 36, 8*q, 12*q, 16*q} |
                         {rng.randrange(1, 4*q+1)*4 for _ in range(6)}):
            if q1 > 16*q:
                continue
            A, p1 = Q(32, q1), Q(q1, q1-1)
            eta = min(Q(1), Q(15, q1-1))
            z = min(1, pp(2*A/a-2))
            for t in (0, a, 3*a/2, 2*a, 1, 2, 4, 32, 40, A, (a+A)/2):
                w = p*pp(t-a) - pp(t-2)/(q-1) - p1*pp(t-A) + pp(t-32)/(q1-1)
                v = 2*pp(t-1)-3*pp(t-2)+pp(t-4)
                j = pp(t-a) - 2*pp(t-3*a/2) + pp(t-2*a)
                verify("tents", w >= max(eta*v, z*j) >= 0)
                if t == 2:
                    verify("height", w == 2*eta)
                if t >= 32:
                    verify("endpoint", w == 0)
    # Too fast an increase of denominators invalidates the ordering.
    a, A = Q(1), Q(1, 2)
    verify("fast_change", -Q(64, 63)*(a-A) < 0)
    for q in (2, 4, 8, 16, 20, 64):
        p = Q(q, q-1)
        for j in range(1, 101):
            c = j/200.
            for u in (0, .01, .025, .5):
                cost = -float(p)*log1p(-c)+log1p(-u*c)
                first = float(p-u)*c
                verify("cost", first-1e-14 <= cost <= first+2*c*c+1e-14)
    for _ in range(900):
        # Independent random lower and upper endpoints.
        q, t = rng.choice((2, 4, 8, 16, 32, 60)), rng.randrange(0, 6401)
        s, l, u = [Q(rng.randrange(1, 100), 100) for _ in range(3)]
        l, s, u = sorted((l, s, u))
        theta = Q(rng.randrange(1, 60), 150)
        f = lambda x: 1-theta+theta*x
        verify("lower", l**q*f(s)**(q-1) <= s**q*f(l)**(q-1))
        verify("upper", l**q*f(s)**(q-1) <= s**q*f(u)**(q-1))
        v = Q(t, 6400)
        h, b = Q(rng.randrange(1,100), 50), Q(rng.randrange(1,100), 50)
        verify("dual", (1+float(h*h))**.5-float(h*v) >= sqrt(1-float(v*v))-1e-14)
        verify("dual2", h*h+b*b-(h*v+b*float(1-v*v)**.5)**2 >= -1e-13)
    # A positive sequence can have sparse drops, persistent recovery and
    # summable products after individual clipping to 1.
    for n in range(1, 121):
        v = Q(1)
        S = Q(0)
        for i in range(n):
            t = Q(2) if i%2 else Q(1, 2)
            S += v
            v *= t
        verify("abel", S >= Q(n, 2) and v in (Q(1,2), 1) and Q(1, 2**((n+1)//2)) <= v)


def word_weight(bits, w):
    return w ** sum(bits[i] == bits[i-1] for i in range(len(bits)))


def trace_word(terms):
    """Trace of a product of 2 by 2 integer matrices in row-major order."""
    a, b, c, d = 1, 0, 0, 1
    for e, f, g, h in terms:
        a, b, c, d = a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h
    return a+d


def conditional_cycle(cost, step, w):
    size = len(cost)
    k = gcd(size, step)
    ans = 1
    for i in range(k):
        ans *= trace_word((w*q, q, r, w*r)
                          for q, r in (cost[(i+step*j) % size] for j in range(size//k)))
    return ans


def short_screws(n, w):
    """1 x 2n, vertical screw = 2j. Fix even sites and sum odd cycles."""
    out = [0]*(n//2+1)
    for x in product(range(2), repeat=n):
        cost = [(w**(2-y-z), w**(y+z)) for y,z in zip(x,x[1:]+x[:1])]
        for j in range(n//2+1):
            v = w**sum(x[k] == x[k-j] for k in range(n))
            out[j] += v*conditional_cycle(cost, j, w)
    return out + out[-2:0:-1]


def two_rows(n, shifts, w):
    """2 x n, fix first row, sum other row independently."""
    out = {j: 0 for j in shifts}
    for x in product(range(2), repeat=n):
        a = word_weight(x, w)
        for j in shifts:
            cost = [(w**(2-y-z), w**(y+z)) for y,z in zip(x,x[j:]+x[:j])]
            out[j] += a*conditional_cycle(cost, 1, w)
    return out


@lru_cache(None)
def ising(space, time, shift, w):
    """An ordinary or twisted cyclic trace with a short spatial circumference."""
    if space > 8:
        raise ValueError("use a cross section of width at most 8")
    n = 1 << space
    def rot(i, h):
        return ((i << h) | (i >> (space-h))) & (n-1)
    edge = [w**(space-(i ^ rot(i, 1)).bit_count()) for i in range(n)]
    # Apply the time kernel as a product of independent site kernels.
    z = 0
    for start in range(n):
        v = [0]*n
        v[start] = 1
        for _ in range(time):
            v = [u*p for u,p in zip(v, edge)]
            for d in range(space):
                for i in range(n):
                    j = i ^ (1 << d)
                    if i < j:
                        v[i], v[j] = w*v[i]+v[j], v[i]+w*v[j]
        z += v[rot(start, shift)]
    return z


def screw_test():
    n = 16
    w = 2
    A = short_screws(n, w)
    verify("A", A[0] == ising(1, 32, 0, w))
    B = two_rows(n,[0,1,3,5,7],w)
    verify("B", B[0] == ising(2,16,0,w))
    for j in range(1, n):
        d = n//gcd(n,j)
        h = j*d//n
        inv = pow(h,-1,d)
        b = B[0] if d==16 else ising(d,32//d,0,w)
        y = B[min(inv, d-inv)] if d==16 else ising(d,32//d,inv,w)
        verify("seams", A[j] == y > 0 and y <= b <= B[0] <= A[0])
        if d in (2, 16):
            verify("cost_exact", Q(A[j], A[0])/Q(y,b) == Q(B[0],A[0]))
    for w in (2,3,5):
        C, D = ising(2,8,0,w), ising(4,4,0,w)
        # C in coordinates (time,space)=(2,8) for this shift.
        Ct = two_rows(8, [4], w)[4]
        Dt = ising(4,4,2,w)
        verify("denominator", C>=D>=Ct==Dt>0)
        verify("QT14", Q(B[0]**2*C,A[0]**2*D)
               == (Q(A[1],A[0])/Q(B[1],B[0]))**2*Q(Dt,D)/Q(Ct,C))
    for k in range(n):
        S = sum(cos(2*pi*k*j/n) for j in range(1,n))
        verify("orthogonal", isclose(S, n-1 if not k else -1,abs_tol=1e-12))
    print("ordinary Ising, 32 sites, A B", A[0], B[0])

def qmul(x,y):
    a,b,c,d = x
    e,f,g,h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def qinv(x):
    return (x[0],-x[1],-x[2],-x[3])


def walsh():
    for trial in range(250):
        v = []
        for _ in range(8):
            r = [rng.randrange(-4,5) for _ in range(3)]
            w = sum(t*t for t in r)
            v.append(tuple(Q(t,w+1) for t in (1-w, *(2*x for x in r))))
        def real_face(bits):
            a,b,c,d = (v[2*i+((bits >> i)&1)] for i in range(4))
            return qmul(qmul(a,b),qinv(qmul(d,c)))[0]
        val = [real_face(t) for t in range(16)]
        y = [val[t] + val[t^15] for t in range(16)]
        chi = lambda i,k: 1-2*((i&k).bit_count()%2)
        rows = [sum(chi(i,k)*y[k] for k in range(16))/16 for i in range(16)]
        for i in range(16):
            verify("walsh", sum(chi(i,j)*rows[j] for j in range(16))==y[i])
            if i.bit_count() % 2:
                verify("odd", not rows[i])
            h = i ^ rng.randrange(16)
            flip = [j for j in range(1,16) if chi(i^h,j)==-1]
            diff = -2*sum(abs(rows[j]) for j in flip if rows[j]*chi(i,j)>0)
            verify("one_sided", diff <= min(0,y[h]-y[i]))
        if not trial:
            verify("quartic", rows[-1] != 0)


def straight_plaquettes(dims):
    sites = list(product(*(range(i) for i in dims)))
    def link(x,i,j):
        y = list(x)
        if j is not None:
            y[j] = (y[j]+1) % dims[j]
        return 4*sites.index(tuple(y))+i
    for x in sites:
        for i,j in combinations(range(4), 2):
            yield (link(x,i,None),link(x,j,i),link(x,i,j),link(x,j,None))


def straight(dims):
    masks = []
    for es in straight_plaquettes(dims):
        q = 0
        for e in es:
            q ^= 1 << e
        masks.append(q)
    return sum(1 << sum((m&x).bit_count()%2==0 for m in masks)
               for x in range(1<<16))


def cover_faces():
    dims = (2,1,1,1)
    for i, es in enumerate(straight_plaquettes(dims)):
        mu, nu = list(combinations(range(4),2))[i%6]
        # Edge bits 2*e + l. Paired Wilson weights are 2 for positive, 1 otherwise.
        parities = []
        for twist in (0,1):
            jump = (0, int(mu==twist and (mu!=0 or i>=6)),
                    int(nu==twist and (nu!=0 or i>=6)),0)
            masks = []
            for ell in (0,1):
                m = 0
                for e, off in zip(es, jump):
                    m ^= 1 << (2*e+(ell^off))
                masks.append(m)
            parities.append(masks)
        yield tuple(parities)


@lru_cache(None)
def passage(data):
    # An active term multiplies the two-sheet weight by 4 instead of 1.
    # At a satisfied positive pair, probabilities of open/closed are 3/4,1/4.
    # Combine the factors 4 with those probabilities before eliminating bits.
    nfree, rows = data
    rows = Counter(rows)
    def recurse(left, span):
        if not left:
            return 1
        (row, mult), *tail = left
        z = recurse(tail, span)
        m = row
        for v in span:
            m = min(m,m^v)
        if m != 1:
            ext = tuple(sorted((*span,m),reverse=True)) if m else span
            z += (4**mult-1)*recurse(tail,ext)
        return z
    return (1<<nfree)*recurse(list(rows.items()),())


def covers():
    # Tiny degenerate axes intentionally test repeated edge occurrences on a face.
    rects = [(4,1,1,1),(2,2,1,1)]
    targets = list(map(straight,rects))
    weights, success, exact, greedy = [0,0], [0,0], 0, 0
    desc = list(cover_faces())
    for x in range(1<<16):
        mask = (x^(x>>1))&0x5555
        totals, rows = [0,0], [[],[]]
        agreed = 0
        for pair in desc:
            vals = [sum(1-((x&m).bit_count()%2) for m in item) for item in pair]
            agreed += min(vals)
            for i in (0,1):
                totals[i] += vals[i]
                if vals[i]==2:
                    m = pair[i][0]
                    # Toggle at either occurrence. Augment the row with its RHS.
                    r = (((m^(m>>1)) & mask)<<1) | int(vals[1-i]==0)
                    rows[i].append(r)
        for i in (0,1):
            weights[i] += 1<<totals[i]
            success[i] += passage((totals[i]-2*len(rows[i]),tuple(sorted(rows[i]))))
        greedy += 1<<agreed
        exact += 1<<min(totals)
    verify("Wilson", weights==targets)
    verify("involution", 0<success[0]==success[1]<=min(weights))
    verify("joint", success[0]>=greedy>0 and greedy<=exact<=min(weights))
    print("Z2 degenerate period stress test, sums", weights, success, greedy, exact)


def cochains():
    # Check all 2^12 vertex assignments on a 3 x 2 x 2 slice.
    sizes=(3,2,2)
    sites=list(product(*(range(k) for k in sizes)))
    def move(x,d):
        a=list(x)
        a[d]=(a[d]+1)%sizes[d]
        return tuple(a)
    seq=[(x,d) for x in sites for d in range(3)]
    faces=[]
    for x in sites:
        for i,j in combinations(range(3),2):
            faces.append([seq.index(p) for p in
                          ((x,i),(x,j),(move(x,i),j),(move(x,j),i))])
    neigh=[set() for _ in seq]
    for face in faces:
        for x in face:
            neigh[x].update(face)
    lines=[[seq.index((x,0)) for x in sites if x[1:]==u[1:]] for u in sites if u[0]==0]
    for val in product(range(2),repeat=len(sites)):
        e={j for j,(x,d) in enumerate(seq) if
           val[sites.index(x)] ^ val[sites.index(move(x,d))] ^
           int(x[d]+1==sizes[d] and d!=1)}
        found=False
        while e:
            k=e.pop()
            v, stack={k}, [k]
            while stack:
                extra=e.intersection(neigh[stack.pop()])
                stack.extend(extra)
                v.update(extra)
                e-=extra
            num=[len(v.intersection(row))%2 for row in lines]
            verify("lines", len(set(num))==1)
            verify("closed", all(len(v.intersection(face))%2==0 for face in faces))
            if num[0]:
                found=True
                verify("area",len(v)>=len(lines))
        verify("nonzero",found)


def antisymmetric_tail():
    """QT32-35 compressed spectral experiment, exact rationals in all directions.

    The nontrivial reversible one-site spectrum comes from a pair of
    two-state kernels on latent and noisy bits. A noisy hard partition
    is compared with unperturbed labels. The mixing rate differs between
    coordinates. We use all one-, two-, three-bit tensor products.
    """
    # An independent character is attenuated by the Fourier coefficient of
    # the noise. The two-replica projector fixes the identical mode pair.
    for k in (1,2,3):
        n=1<<k
        for h in (16,24,32,80):
            x=Q(1,h*h)
            spectrum={}
            for latent,noise in product(range(n),repeat=2):
                mul=Q(1)
                for i in range(k):
                    mul*=1-(i+1)*x*((latent>>i)&1)
                    mul*=1-Q(1,2)*((noise>>i)&1)
                spectrum[latent,noise]=mul
            # Labels are a bitwise xor of latent state and an iid biased
            # noise of flip probability x. Their Walsh transforms have
            # orthogonal supports indexed by latent character.
            mass={}
            for i in range(n):
                row={}
                for j in range(n):
                    if (i|j)!=i: continue
                    r=j.bit_count()
                    row[j]=(4*x*(1-x))**r*(1-2*x)**(2*(i.bit_count()-r))
                verify("hard normalized",sum(row.values())==1)
                mass[i]=row
            for a,b in combinations(range(n),2):
                d1=1-spectrum[a,0]*spectrum[b,0]
                screen=Q(24)*x
                verify("wedge energy",0<d1<=12*x)
                # diagonal Gram on wedge of distinct latent characters.
                basis=[(wu*wv,spectrum[a,u]*spectrum[b,v])
                       for u,wu in mass[a].items() for v,wv in mass[b].items()]
                verify("no fixed",max(l for w,l in basis)<1)
                projs=sum(w for w,l in basis if 1-l<=screen)
                err=2-2*(1-2*x)**(a.bit_count()+b.bit_count())
                verify("projector bound",projs>=1-2*err-2*d1/screen)
                verify("projector exact",projs==mass[a][0]*mass[b][0])
                for step in (0,1,5,24,79):
                    score=sum(w*l**step for w,l in basis)
                    verify("no additive loss",score>=projs*(1-screen)**step)
                    pa=sum(w*spectrum[a,u]**step for u,w in mass[a].items())
                    pb=sum(w*spectrum[b,u]**step for u,w in mass[b].items())
                    verify("both signs",score==pa*pb)
                    verify("product loss",1-score<=2-pa-pb)
    # Geometric thresholds for QT37: on a simplex one active column per
    # row, and mismatch costs squared error at least 1/16 per column.
    for a,b,c in product(range(17), repeat=3):
        if a+b+c>16:continue
        for truth in range(4):
            y=[Q(a,16),Q(b,16),Q(c,16)]
            step=[min(Q(1),pp(12*(t-Q(2,3))))**2 for t in y]
            dsq=sum((t-int(i==truth))**2 for i,t in enumerate(y))
            miss=sum(t!=int(i==truth) for i,t in enumerate(step))
            verify("mutual exclusion",sum(t>0 for t in step)<=1)
            verify("plateau",miss<=2 and miss<=16*dsq)


def lean():
    root=HERE.parents[3]/"VerifiedCore"
    libs=sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Requires a local read-only Mathlib cache")
    env=dict(os.environ, LEAN_PATH=os.pathsep.join(str(p) for p in libs))
    res=subprocess.run(["elan","run","leanprover/lean4:v4.32.0","lean","-j2",
                        "-DwarningAsError=true","Audit.lean"],cwd=HERE,env=env,
                       check=True,text=True,stdout=subprocess.PIPE)
    assert "sorryAx" not in res.stdout
    print(res.stdout,end="")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser=argparse.ArgumentParser()
    parser.add_argument("--lean",action="store_true")
    args=parser.parse_args()
    for audit in tents, screw_test, walsh, covers, cochains, antisymmetric_tail:
        audit()
    print("QT169", dict(checks),sum(checks.values()),flush=True)
    if args.lean:
        lean()
