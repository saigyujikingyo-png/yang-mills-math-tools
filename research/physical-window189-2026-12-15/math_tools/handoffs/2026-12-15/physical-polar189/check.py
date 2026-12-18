"""Deterministic rational tests for FP1–48. Lean uses existing, read-only libraries."""
import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
from random import Random
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
RNG = Random(1891218)

def docs():
    md = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{FP(\d+)\}", md)
    assert tags == [str(i) for i in range(1, 49)], tags
    for l, r in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        assert md.count(l) == md.count(r), (l, md.count(l), md.count(r))
    for expr in re.findall(r"\\\[(.*?)\\\]", md, re.S):
        assert expr.count("{") == expr.count("}")
        stack = []
        for op, env in re.findall(r"\\(begin|end)\{([^}]+)\}", expr):
            if op == "begin":
                stack.append(env)
            else:
                assert stack.pop() == env
        assert not stack
    local = set(re.findall(r"\]\(([^)]+)\)", md))
    for p in local:
        assert (HERE / p).is_file(), p
    count = len(re.findall(r"^theorem (\w+)", (HERE / "Audit.lean").read_text(), re.M))
    assert f"核验 {count} 条" in md
    print(f"README       {len(tags)} displays, {len(local)} local links OK")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert any(p.parts[-5] == "mathlib" for p in libs), libs
    path = HERE / "Audit.lean"
    body = path.read_text()
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide)\b", body)
    names = re.findall(r"^theorem (\w+)", body, re.M)
    assert len(set(names)) == len(names)
    assert names == re.findall(r"^#print axioms (\w+)", body, re.M)
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    axs = re.findall(r"'Polar189\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axs += [(name, "") for name in re.findall(
        r"'Polar189\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(name for name, _ in axs) == sorted(names), proc.stdout
    for name, dep in axs:
        assert not dep or set(dep.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, name
    print(f"Lean         {len(names)} theorems, standard axioms only, {release} OK")




def row(n):
    raw = [RNG.randrange(1, 18) for _ in range(n)]
    return [F(x, sum(raw)) for x in raw]


def delta(m):
    # Subtract the row marginals product on a 2-by-2 table.
    return [m[j] - sum(m[j//2*2:j//2*2+2])*sum(m[j % 2::2]) for j in range(4)]


def l1(v):
    return sum(abs(x) for x in v)


def tensor(d, e):
    return [x*y for x in d for y in e]


def maxmass(p, tau):
    return sum(max(w*r[j] for w, r in zip(p, tau)) for j in range(len(tau[0])))


def spacing():
    count = 0
    for L in range(192, 192*9, 192):
        for w in range(2, L//4-2, 2):
            for p, shift, n in [(L//2, L//4, 4), (L//3, L//3, 3)]:
                starts = sorted({0, p, shift, shift+p})
                assert len(starts) == n and all((b-a) > w for a, b in
                                              zip(starts, starts[1:]+[L]))
                free = [j for j in range(0, L, 2)
                        if all((j-k) % L > w for k in starts)]
                assert len(free) >= 2
                count += 1
        for v in range(2, L//32, 2):
            spans = [(0, 11*L//32), (3*L//8, 3*L//8)]
            spans.extend((j*L//32-v//2, j*L//32+v//2) for j in [13, 15, 17, 19])
            spans += [(5*L//8, 5*L//8), (21*L//32, L)]
            assert all(x[1] < y[0] for x, y in zip(spans, spans[1:]))
            assert spans[4][0]-spans[3][0] == L//16
            count += 1
    print(f"FP2–5,27–29   {count} fixed placements and free slots OK")


def square_inputs():
    checks = 0
    for n in (2, 4, 6):
        for _ in range(18):
            p = row(n)
            tau = [row(3) for _ in p]
            joint = [row(4) for _ in p]
            dif = [delta(m) for m in joint]
            prod = [[x-y for x,y in zip(m,d)] for m,d in zip(joint,dif)]
            for i in range(n):
                for l,r in product(range(4), repeat=2):
                    a,b,c,d = joint[i][l],prod[i][l],joint[i][r],prod[i][r]
                    assert (a-b)*(c-d) == (a*c-a*d)+(a*c-b*c)-(a*c-b*d)
                    checks += 1
            # In the thirds layout the surviving pair crosses source labels.
            # Only the fully separated mixture is unchanged by this permutation.
            for j in range(3):
                def vals(a,b,c,d):
                    w = [q*t[j] for q,t in zip(p,tau)]
                    return [sum(q*u[2*a+b]*v[2*c+d] for q,u,v in zip(w,x,y))
                            for x,y in ((joint,joint),(prod,prod),(joint,prod))]
                table = {t:vals(*t) for t in product(range(2),repeat=4)}
                cost = [0,0,0]
                for (a,b,c,d),(D,E,G) in table.items():
                    _,Es,Gs = table[c,b,a,d]
                    assert E==Es
                    cost[0] += abs(D-G)
                    cost[1] += abs(D-E)
                    cost[2] += abs(D-Gs)
                    checks += 1
                assert cost[0] <= 2*cost[1]+cost[2]
            tau_g = [tau[i//2] if i % 2 == 0 else tau[i//2][::-1] for i in range(n)]
            rho = [row(4) for _ in p]
            rho[1::2] = [r[::-1] for r in rho[::2]]
            aw = [F(1, i//2+2) for i in range(n)]
            move = [[x-y for x,y in zip(r,r[::-1])] for r in rho]
            for weights, extra, errors in [(p,tau,dif), (aw,tau_g,move)]:
                ds = [l1(e)/2 for e in errors]
                pr = [a*b*b for a,b in zip(weights,ds)]
                upper = maxmass(pr,extra)
                selected, norm, post = 0,0,0
                for j in range(3):
                    coeff = [w*t[j] for w,t in zip(weights,extra)]
                    best = max(range(n), key=lambda i: coeff[i]*ds[i]**2)
                    f = [F(int(x > 0)) for x in errors[best]]
                    selected += sum(c*sum(x*y for x,y in zip(f,e))**2
                                    for c,e in zip(coeff,errors))
                    signed = [sum(c*e[l]*e[r] for c,e in zip(coeff,errors))
                              for l,r in product(range(4), repeat=2)]
                    norm += l1(signed)
                    total = sum(coeff)
                    post += total*max(c/total*d*d for c,d in zip(coeff,ds))
                    for size in range(1,n+1):
                        subset = sorted(range(n), key=lambda i:-coeff[i])[:size]
                        listed = sum(coeff[i] for i in subset if ds[i] > F(1,7))
                        assert listed/49 <= size*max(c*d*d for c,d in zip(coeff,ds))
                        checks += 1
                assert post == upper <= selected <= norm
                # A deterministic packing argument with actual conditional mistakes.
                chosen = {j:max(range(n),key=lambda i:extra[i][j]) for j in range(3)}
                caught = sum(pr[i]*sum(extra[i][j] for j in range(3) if chosen[j] == i)
                             for i in range(n))
                assert caught <= upper <= sum(pr)
            for j in range(3):
                for b,c in product(range(4), repeat=2):
                    x = sum(aw[i]*tau_g[i][j]*rho[i][b]*move[i][c] for i in range(n))
                    y = sum(aw[i]*tau_g[i][j]*rho[i][3-b]*move[i][c] for i in range(n))
                    assert x-y == sum(aw[i]*tau_g[i][j]*move[i][b]*move[i][c] for i in range(n))
                    checks += 1
    print(f"FP3–4,12–18   {checks} posterior lists and signed squares OK")


def gap_response():
    # A strictly positive one-step two-state transfer. Twist exchanges both endpoints.
    count = 0
    for m in [1, 2, 4, 9, 16, 31, 64, 97]:
        r = F(1, 16*m)
        same = [((1+r)**k+(1-r)**k)/2 for k in range(17)]
        cross = [((1+r)**k-(1-r)**k)/2 for k in range(17)]
        def T(k,a,b):
            return (same if a == b else cross)[k]
        for k in range(17):
            for j in range(17-k):
                for a,b in product(range(2),repeat=2):
                    assert sum(T(k,a,z)*T(j,z,b) for z in (0,1)) == T(k+j,a,b)
        a_ig = 16*r
        assert 2*m*m*a_ig == 2*m
        for j in range(1,15):
            for k in range(1,16-j):
                e = F(0)
                for a,b in product(range(2),repeat=2):
                    def exact(v):
                        return T(v,a,b)*T(16-v,b,1-a)
                    first = F(k,16)*a_ig*(int(b != a)-int(b == a))
                    e += abs(exact(j+k)-exact(j)-first)
                    count += 1
                assert m*m*e <= F(2,m)
        # Endpoints of two blocks recorded in full. Off-diagonal rows must be paid.
        for u,v,j,k in [(2,4,2,3),(8,3,1,1),(11,1,1,2)]:
            end = 16-u-v
            remainder = F(0)
            for i,t,b,c in product(range(2),repeat=4):
                def both(gap):
                    return T(u,i,t)*T(gap,t,b)*T(v,b,c)*T(end-gap,c,1-i)
                first = k*r*int(i==t and b==c)*(int(b!=i)-int(b==i))
                remainder += abs(both(j+k)-both(j)-first)
                count += 1
            assert m*m*remainder <= F(2,m)
    # Noncommuting recorded kernels M,N in FP9. Compute both traces independently.
    size = 4
    for _ in range(20):
        g = [1,0,3,2]
        def new():
            return [row(size) for _ in g]
        M,N,V,R = new(),new(),new(),new()
        def mm(A,B):
            return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
        def tr(A):
            return sum(A[i][g[i]] for i in g)
        def transpose(A):
            return [list(x) for x in zip(*A)]
        V = [[(V[i][j]+V[g[i]][g[j]])/2 for j in g] for i in g]
        Vt = transpose(V)
        K,B = mm(V,Vt),mm(mm(V,R),Vt)
        x = tr(mm(mm(mm(M,B),N),K))-tr(mm(mm(mm(M,K),N),B))
        U,H = mm(mm(Vt,M),V),mm(mm(Vt,N),V)
        y = sum(R[i][j]*(U[g[k]][i]*H[j][k]-U[g[j]][k]*H[k][i])
                for i,j,k in product(g,repeat=3))
        assert x == y
        count += size**3
    for vals in product([F(0),F(3,4),F(1),F(2),F(11,3)],repeat=4):
        d = [abs(x-1) for x in vals]
        bound = sum(x*x for x in d)+sum(math.prod(d[i] for i in range(4) if mask>>i&1)
                                          for mask in range(1,16) if mask.bit_count()>=2)
        # (sqrt(prod vals)-1)^2 <= 32*bound, using exact rational comparisons.
        a = math.prod(vals)
        q = a+1-32*bound
        assert q <= 0 or q*q <= 4*a
        count += 1
    print(f"FP7–12       {count} gap responses, traces, endpoint bounds OK")


def walls():
    count = 0
    for m in range(2,6):
        states = list(product(range(2), repeat=m))
        # Conditional on a wall, the m open regions have a product law.
        p = [row(2) for _ in range(m)]
        mass = {x:math.prod(s[j] for s,j in zip(p,x)) for x in states}
        assert sum(mass.values())==1
        theta = {x:F(RNG.randrange(15),15) for x in states}
        eta = F(1, 12*m)
        reports = [{x:theta[x[:i]+(0,)+x[i+1:]] for x in states} for i in range(m)]
        local = sum(mass[x] for i in range(m) for x in states
                    if abs(reports[i][x]-theta[x])>eta)
        joint = F(0)
        for x,y in product(states, repeat=2):
            bad = 0
            for i in range(m):
                u,v = y[:i]+x[i:],y[:i+1]+x[i+1:]
                assert reports[i][u]==reports[i][v]
                bad += int(abs(theta[u]-reports[i][u])>eta)+int(abs(theta[v]-reports[i][v])>eta)
            if abs(theta[x]-theta[y])>2*m*eta:
                assert bad
                joint += mass[x]*mass[y]
            count += 1
        assert joint <= 2*local
        chosen = min(sum(mass[x] for x in states if abs(theta[x]-theta[z])>2*m*eta)
                     for z in states)
        assert chosen <= joint
        # Two interlaced wall families with fixed positive gaps.
        n = 16*m
        W = list(range(0,n,16))
        W2 = list(range(8,n,16))
        assert len(set(W+W2))==2*m and all(abs(a-b)>=8 for a in W for b in W2)
        for crack in [18, 20, 24]:
            for x in W+W2:
                assert all((u-(x-2))%n < crack for u in range(x,x+16))
    print(f"FP19–21      {count} two-copy wall replacement paths OK")


def tickets():
    # Exact Metropolis transport for two independent full records (A,Y,J).
    count = 0
    for _ in range(15):
        n = 3
        states = list(product(range(2), range(n), range(n)))
        sample = row(len(states))
        P = dict(zip(states,sample))
        score = row(n)
        r = [[sum(P[a,y,j] for j in range(n)) for y in range(n)] for a in range(2)]
        pJ = [sum(P[a,y,j] for a,y in product(range(2),range(n))) for j in range(n)]
        moved, finished = defaultdict(F),defaultdict(F)
        for x,w in product(states,repeat=2):
            tx,tw = (*x[:2],w[2]),(*w[:2],x[2])
            before,after = P[x]*P[w],P[tx]*P[tw]
            flow = before*min(1,after/before)
            assert flow==after*min(1,before/after)
            moved[x]+=flow
            finished[tx,tw]+=flow
            finished[x,w]+=before-flow
            count += 1
        assert all(finished[x,w]==P[x]*P[w] for x,w in product(states,repeat=2))
        eps = sum(P[a,y,j] for a,y,j in states if (a+j)%n != y)
        lhs = sum(moved[a,y,j]*score[y] for a,y,j in states)
        assert all(moved[a,y,j] <= r[a][y]*pJ[j] for a,y,j in states)
        assert lhs <= max(score)*eps+sum(max(x*y for x,y in zip(q,score)) for q in r)
        # Sign compensation with a non-product conditional table of loop signs.
        nodes = list(product(range(2), repeat=4))
        pt = dict(zip(nodes,row(16)))
        ps = {s:sum(v for u,v in pt.items() if u[0]==s) for s in range(2)}
        pe = {t:sum(v for u,v in pt.items() if u[1]==t) for t in range(2)}
        pst = {(s,t):sum(v for u,v in pt.items() if u[:2]==(s,t))
               for s,t in product(range(2),repeat=2)}
        pi = {(t,b):sum(v for u,v in pt.items() if (u[1],u[3])==(t,b))/pe[t]
              for t,b in product(range(2),repeat=2)}
        assert sum(pt[u]/pi[u[1],u[3]] for u in nodes)==2
        for s,t,a,b in nodes:
            # Conditional trials are applied to the first coordinate y, distributed
            # as the actual joint table. The extra prior ticket has marginal ps.
            lam = [pst[u,t]/(ps[u]*pe[t]) for u in range(2)]
            l = sum(ps[u]*lam[u]/(lam[s]+lam[u]) for u in range(2))
            assert l <= min(1,1/lam[s])
            assert pt[s,t,a,b]*l*pi[t,b] <= ps[s]*pe[t]*pi[t,b]
            count += 1
    for d in range(2,60):
        q = F(1,d)
        assert q*(1/q)+(1-q)*(1/(1-q)) == 2 and q*q < q
        count += 1
    print(f"FP22–26      {count} original-to-product transports and sign checks OK")


def wilson():
    # The subgroup Q8 ⊂ SU(2) is used for deterministic action identities only.
    # The real part of a quaternion equals half of the defining trace.
    unit = (1,2,3,4,-1,-2,-3,-4)
    mul = ((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    def times(a,b):
        return (1 if a*b>0 else -1)*mul[abs(a)-1][abs(b)-1]
    def inv(a):
        return a if abs(a)==1 else -a
    assert all(times(a,inv(a))==1 for a in unit)
    L = 4
    sites = list(product(range(L),repeat=4))
    def step(x,d):
        return x[:d]+((x[d]+1)%L,)+x[d+1:]
    edges = list(product(sites, range(4)))
    faces = [(x,i,j) for x in sites for i in range(4) for j in range(i+1,4)]
    def rim(x,i,j):
        return ((x,i),(step(x,i),j),(step(x,j),i),(x,j))
    def value(f,U):
        a,b,c,d = (U[x] for x in rim(*f))
        w = times(times(a,b),inv(times(d,c)))
        return w if abs(w)==1 else 0
    def inside(x):
        return (x[0] in (0,1,3)) and (x[1] in (1,2,3))
    field = {e for e in edges if inside(e[0]) and inside(step(*e))}
    boundary = [f for f in faces if 0<sum(e in field for e in rim(*f))<4]
    for _ in range(8):
        U,V = ({e:RNG.choice(unit) for e in edges} for _ in range(2))
        A = {e:(V if e in field else U)[e] for e in edges}
        B = {e:(U if e in field else V)[e] for e in edges}
        def shift(fs):
            return sum(value(f,U)+value(f,V)-value(f,A)-value(f,B) for f in fs)
        change = shift(faces)
        assert change == shift(boundary)
        # exp(-beta) = 1/2. Compare both directions as exact rational numbers.
        ratio = F(2)**(-change)
        assert min(1,ratio)==ratio*min(1,1/ratio)
        flip = {e:(-U[e] if e[1]==1 and e[0][1]==1 and e[0][0] in [1,2] else U[e]) for e in edges}
        seam = {f for f in faces if f[1:]==(0,1) and f[0][1]==1 and f[0][0] in [0,2]}
        assert all(value(f,flip)==(-1 if f in seam else 1)*value(f,U) for f in faces)
    print(f"FP6,25       {8*len(faces)} SU(2) faces, {len(boundary)} cross-boundary faces per swap OK")


def decisions():
    # Sum over the four independent times keeping the first A in each difference.
    checked = 0
    for _ in range(9):
        joint = row(4)
        signed = defaultdict(F)
        for ix in product(range(4),repeat=4):
            mass = math.prod(joint[i] for i in ix)
            for a,b in product(range(2),repeat=2):
                left = (ix[0]//2)*2+ix[a]%2
                right = (ix[2]//2)*2+ix[2+b]%2
                signed[left,right]+=mass*(-1)**(a+b)
                checked+=1
        dif = delta(joint)
        assert all(signed[i,j] == dif[i]*dif[j] for i,j in product(range(4),repeat=2))
        assert l1(signed.values())==l1(dif)**2
        # Two unmatched kinematic rows separated by a complete label on W.
        p,q = row(2)
        d1,d2 = dif,delta(row(4))
        kept = [p*x for x in tensor(d1,d1)]+[q*x for x in tensor(d2,d2)]
        assert l1(kept) == p*l1(d1)**2+q*l1(d2)**2
        for h in (1,2,3):
            pos,neg = row(4),row(4)
            buf = row(4)
            a,b = ([u+h*v for u,v in zip(r,buf)] for r in [pos,neg])
            minus = [x-y for x,y in zip(a,b)]
            bayes = sum(min(x,y) for x,y in zip(a,b))/(2*(1+h))
            assert F(1,2)-bayes == l1(minus)/(4*(1+h))
            for signs in product([0,1],repeat=4):
                trial = sum((x if t else y) for t,x,y in zip(signs,a,b))/(2*(1+h))
                assert trial >= bayes
                checked += 1
        # Moving response under an independent observation on the first arc.
        r0 = row(4)
        r1 = r0[::-1]
        for j,k in product(range(4),repeat=2):
            val = (r0[j]-r1[j])*(r1[k]-r0[k])
            assert -val==(r0[j]-r1[j])*(r0[k]-r1[k])
            checked += 1
    print(f"FP27–32      {checked} four-window terms, centre changes and Bayes decisions OK")


def characters():
    terms = 0
    for k in range(1,7):
        n = 2**k
        rows = [[1-2*((i & j).bit_count()%2) for j in range(n)] for i in range(1,n)]
        scalar = sum(abs(sum(r[x]*r[y] for r in rows))
                     for x,y in product(range(n),repeat=2))
        assert scalar == 2*n*(n-1)
        for xi in (F(1,4),F(3,5)):
            thin = xi**2*F(scalar,n*n*(n-1))
            marked = xi**2*F(sum(sum(abs(x) for x in r)**2 for r in rows),n*n*(n-1))
            assert thin == 2*xi**2/n and marked==xi**2
            assert F(1,n-1)*(xi/2)**2 == xi**2/(4*(n-1))
        terms += n*n*(n-1)
    print(f"Controls     {terms} high-rank character summands OK")



def three_bridges():
    def mul(A,B):
        return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
    count = 0
    # A finite symmetric transfer with exactly eight positive steps per turn.
    # The partial row A is the first bit of each near endpoint.
    for _ in range(6):
        M = [[RNG.randrange(1,7) for _ in range(4)] for _ in range(4)]
        t = mul(M,[list(x) for x in zip(*M)])
        s = mul(t,t)
        e = mul(s,s)
        l = mul(s,e)
        for a,b,c,d in product(range(4),repeat=4):
            for u,v in product([a,a^1],[b,b^1]):
                mark = t[c][a]*s[a][b]*t[b][d]*e[d][c]
                mark2 = t[c][u]*s[u][v]*t[v][d]*e[d][c]
                base = s[a][b]*l[b][a]
                base2 = s[u][v]*l[v][u]
                B = t[c][a]*t[b][d]*l[v][u]
                B2 = t[c][u]*t[v][d]*l[b][a]
                assert mark*base2*B2 == mark2*base*B
                assert F(mark2*base,mark2*base+mark*base2)==F(B2,B+B2)
                count += 1
    print(f"FP33–35      {count} three-bridge odds with true near marginal OK")


def posterior():
    def H(x,y):
        return x*y/(x+y) if x+y else F(0)
    checks = 0
    for k in (2,3,5):
        for _ in range(24):
            r = row(k)
            noise = F(1,RNG.randrange(3,100))
            conditional = []
            for i in range(k):
                local = row(k)
                conditional.append([(1-noise)*(i==j)+noise*p for j,p in enumerate(local)])
            mu = [sum(a*p[j] for a,p in zip(r,conditional)) for j in range(k)]
            errs = [1-conditional[i][i] for i in range(k)]
            eps = sum(a*b for a,b in zip(r,errs))
            excess = 0
            for i,nu in enumerate(conditional):
                u,v = 1-nu[i],mu[i]-r[i]*nu[i]
                low,high = r[i]/2,r[i]/2+2*u+2*v
                flow = F(0)
                for j in range(k):
                    l = F(0)
                    for z in range(k):
                        x,y = nu[j]*mu[z],nu[z]*mu[j]
                        common = r[i]*nu[j]*nu[z]
                        assert min(x,y) >= common
                        assert common/2 <= H(x,y) <= common/2+(x-common)+(y-common)
                        assert H(x,y) == x*((nu[z]/mu[z])/(nu[z]/mu[z]+nu[j]/mu[j]))
                        l += H(x,y)/nu[j]
                        checks += 1
                    assert l >= r[i]/2
                    for n in (1,2,4,10,19):
                        hit = 1-(1-l)**n
                        control = 1-(1-r[i]/2)**n
                        assert 0<=hit<=n*l and abs(hit-control)<=n*abs(l-r[i]/2)
                        checks += 1
                    flow+=nu[j]*l
                assert low <= flow <= high
                excess += r[i]*(2*flow-r[i])
            assert 0 <= excess <= 8*eps
            # An arbitrary perturbation of (true name, visible tag, near J).
            # Give both the same A,J marginal by mixing in an independent product.
            for i,j,z in product(range(k),repeat=3):
                x = r[i]*conditional[i][j]*mu[z]
                y = r[i]*conditional[i][z]*mu[j]
                u = (1-noise)*x + noise*r[i]*mu[j]*mu[z]
                v = (1-noise)*y + noise*r[i]*mu[j]*mu[z]
                assert abs(H(x,y)-H(u,v))<=abs(x-u)+abs(y-v)
                checks += 1
    print(f"FP34,36–40   {checks} posterior transports, harmonic flows and repeats OK")


def projectors():
    count = 0
    for n in range(2,10):
        for _ in range(12):
            G = [[F(RNG.randrange(-9,10),11) for j in range(n)] for i in range(n)]
            # An A-dependent orthogonal projection onto the cell means of a partition.
            groups = [RNG.randrange(n) for _ in range(n)]
            rank = len(set(groups))
            PG = [[sum(G[k][j] for k in range(n) if groups[k]==g)/groups.count(g)
                   for j in range(n)] for g in groups]
            m = max(sum(x*x for x in v) for v in zip(*G))
            diag = sum(G[i][i]**2 for i in range(n))
            inside = sum(PG[i][i]**2 for i in range(n))
            tail = sum((G[i][j]-PG[i][j])**2 for i,j in product(range(n),repeat=2))
            assert inside/rank <= m
            # Test sqrt(diag/rank) <= sqrt(m)+sqrt(tail/rank) using integers only.
            gap = diag/rank-m-tail/rank
            assert gap<=0 or gap**2<=4*m*tail/rank
            count += 1
    print(f"FP41–42      {count} conditional rank and squared-tail checks OK")



def measured_mass():
    count = 0
    for m in (1, 2, 7, 21, 113):
        r = F(1,16*m)
        def T(k,i,j):
            return ((1+r)**k+(1 if i == j else -1)*(1-r)**k)/2
        for u,v,j,k in [(2,2,4,2),(8,1,1,2),(2,3,5,1)]:
            s = 16-u-v-j
            plus,minus = defaultdict(F),defaultdict(F)
            delta_total = F(0)
            for i,t,b,c in product(range(2),repeat=4):
                common = T(u,i,t)*T(v,b,c)
                gap0,gap1 = T(j,t,b)*T(s,c,1-i),T(j+k,t,b)*T(s-k,c,1-i)
                val = common*(gap1-gap0)
                plus[i,t]+=max(0,val)
                minus[i,t]+=max(0,-val)
                delta_total+=abs(val)
                assert max(0,val)==common*max(0,gap1-gap0)
                count+=1
            assert sum(plus.values())==sum(minus.values())==delta_total/2
            h = F(k,16)
            assert abs(m*m*delta_total/(2*h)-2*m) <= F(10,m)
            # The internal block is a real bridge in both geometries.
            assert all(plus[x]==minus[x] for x in plus)
            assert sum(abs(m*m*plus[a,b]/h - (m if a==b else 0))
                       for a,b in plus) <= F(10,m)
    # Finite positive parts and two noisy decoders.
    for _ in range(48):
        a,b = row(2)
        eps = F(1,RNG.randrange(8,81))
        left = [[1-eps,eps],[eps,1-eps]]
        right = [[1-2*eps,2*eps],[2*eps,1-2*eps]]
        under,over = F(0), F(0)
        for i,j in product(range(2),repeat=2):
            p = sum(w*left[t][i]*right[1-t][j] for t,w in enumerate((a,b)))
            q = sum(w*left[t][i]*right[t][j] for t,w in enumerate((a,b)))
            under+=p-max(p-q,0)
            over+=p if i==j else q
            assert p-max(p-q,0)==min(p,q)
            count+=1
        assert under<=over<=6*eps
    # Row-dependent conditional copies from finite measures of unequal mass, zeros allowed.
    points = list(product(range(3),range(3),range(2)))
    for _ in range(72):
        laws = [{p:F(RNG.randrange(0,10),19) for p in points} for _ in range(2)]
        for p in points:
            if p[0]==0:
                laws[1][p]=F(0)
        def augment(mu):
            ans = {}
            for a,j,t in points:
                den = sum(v for (aa,_,_),v in mu.items() if aa==a)
                for j2 in range(3):
                    num = sum(mu[a,j2,t2] for t2 in range(2))
                    ans[a,j,t,j2]=mu[a,j,t]*num/den if den else F(0)
            return ans
        def flow(mu):
            ans = {}
            for (a,j,t,j2),v in mu.items():
                w = mu[a,j2,t,j]
                ans[a,j,t,j2]=v*w/(v+w) if v+w else F(0)
            return ans
        def dist(pair):
            u,v = pair
            return l1(u[x]-v[x] for x in u)
        K = [augment(p) for p in laws]
        assert dist(K)<=3*dist(laws)
        assert dist([flow(k) for k in K])<=6*dist(laws)
        count+=len(K[0])
    print(f"FP43–48      {count} positive parts, moving masses and conditional changes OK")


def physical():
    v1,v3 = (1/math.tanh(math.pi*j/32) for j in [1,3])
    for k in (1,3):
        assert 0 < (4*v1*v3/(v1+v3)**2)**k < 1
    for x in (1,10,100,1000):
        a = x/100000
        E = 2*math.asinh(math.sin(math.pi*a/x))/a
        assert abs(x*E-2*math.pi)<1e-8 and 2*x*E < 32
        if x>=100:
            assert E<0.1
    assert F(2**6,3**3)==F(64,27)
    for p,q in product(range(1,8),repeat=2):
        u,v = F(1),F(p+q,p+q+1)
        def K(t):
            return p*u**t+q*v**t
        assert K(1)*K(3)-K(2)**2==p*q*u*v*(u-v)**2>0
    assert 2-40*F(1,20)==0
    for k in range(4,26):
        L = 2**k
        assert 4*math.sin(math.pi/L)**2*math.log(L)<1
        assert F(1,L)<F(1,k) and F(16,L)<=1
    assert abs(8*math.sin(math.pi/4)**2-4)<1e-14
    print("Scales       compact U(1), Maxwell both orders, BZ, thermal N=4, fixed Zc, UV OK")



def rational_table(values):
    if not isinstance(values, list) or not values:
        raise ValueError("expected a nonempty rectangular table")
    table = [[F(x) if type(x) in (int, str) else None for x in r] for r in values]
    if (not table[0] or any(len(r)!=len(table[0]) for r in table)
        or any(x is None or x < 0 for r in table for x in r)):
        raise ValueError("table entries must be nonnegative integers or rational strings")
    return table


def readout(data):
    """One conditional A stratum, or two unnormalised gap measures on common cells."""
    if "jt" in data:
        t = rational_table(data["jt"])
        n = data.get("repeats",1)
        if type(n) is not int or n < 1 or not sum(map(sum,t)):
            raise ValueError("positive repeats and nonzero mass required")
        mass = sum(map(sum,t))
        p = [sum(v)/mass for v in t]
        hb,metro = [],[]
        avg,hit = F(0),F(0)
        for j,r in enumerate(t):
            bh,bm = [],[]
            for y,v in enumerate(r):
                if not v:
                    bh.append(None)
                    bm.append(None)
                    continue
                a,b = F(0),F(0)
                for k,w in enumerate(p):
                    if not w:
                        continue
                    x,z = v*w,t[k][y]*p[j]
                    a+=w*z/(x+z)
                    b+=w*min(1,z/x)
                bh.append(str(a))
                bm.append(str(b))
                avg+=v*a/mass
                hit+=v*(1-(1-a)**n)/mass
            hb.append(bh)
            metro.append(bm)
        return {"heat_bath":hb,"metropolis":metro,"twice_mean":str(2*avg),"any":str(hit)}
    earlier,later = map(rational_table,(data["earlier"],data["later"]))
    if any(len(a)!=len(b) for a,b in [(earlier,later),(earlier[0],later[0])]):
        raise ValueError("the two tables must have the same cells")
    if sum(map(sum,earlier))!=sum(map(sum,later)):
        raise ValueError("equal mass required, do not separately normalise")
    h = F(data["h"])
    if not 0<h<1:
        raise ValueError("the gap change must be in (0,1)")
    pos = [sum(max(0,v-u) for u,v in zip(a,b))/h for a,b in zip(earlier,later)]
    l = sum(abs(v-u) for a,b in zip(earlier,later) for u,v in zip(a,b))
    assert sum(pos)==l/(2*h)
    return {"var":str(l),"D_readout":str(sum(pos)),"positive_first":[str(x) for x in pos]}


def table_tests():
    assert readout({"jt":[[1,0],[0,1]],"repeats":2})=={
        "heat_bath":[["1/4",None],[None,"1/4"]],"metropolis":[["1/2",None],[None,"1/2"]],
        "twice_mean":"1/2","any":"7/16"}
    assert readout({"earlier":[[3,1],[1,3]],"later":[[2,2],[2,2]],"h":"1/8"})=={
        "var":"4","D_readout":"16","positive_first":["8","8"]}
    for data in [{"jt":[[0]]},{"jt":[[1],[2,3]]},{"jt":[[-1]]},
                 {"earlier":[[1]],"later":[[2]],"h":"1/7"}]:
        try:
            readout(data)
        except ValueError:
            continue
        raise AssertionError("bad input accepted")
    print("Tables       two exact readouts and four invalid inputs OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    parser.add_argument("--tables", choices=["-"], help="read a finite rational table from stdin")
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions required")
    if args.tables:
        try:
            print(json.dumps(readout(json.load(sys.stdin)),ensure_ascii=False))
        except (TypeError,KeyError,ZeroDivisionError,ValueError) as exc:
            parser.error(str(exc))
        if args.lean:
            lean()
        return
    docs()
    table_tests()
    spacing()
    square_inputs()
    gap_response()
    walls()
    tickets()
    wilson()
    decisions()
    three_bridges()
    posterior()
    projectors()
    measured_mass()
    characters()
    physical()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()

