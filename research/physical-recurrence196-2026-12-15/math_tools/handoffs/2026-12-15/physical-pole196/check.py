"""Exact finite audits for EPO. Uses only Python's standard library and the existing Lean cache."""
import argparse
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
from random import Random
import re
import subprocess

HERE = Path(__file__).resolve().parent
BITS = (0, 1)


def manuscript():
    src = (HERE / 'README.md').read_text()
    labels = re.findall(r'\\tag\{EPO([0-9]+)\}', src)
    assert labels == [str(i) for i in range(1, 65)], labels
    refs = re.findall(r'\]\(([^()]+)\)', src)
    for ref in refs:
        assert ref.startswith(('../', './')) and (HERE / ref).is_file(), ref
    assert src.count(r'\[') == src.count(r'\]') >= len(labels)
    assert src.count(r'\(') == src.count(r'\)')
    return len(labels), len(refs)


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert any('mathlib' in p.parts for p in libs), 'Read-only Mathlib cache needed'
    target = HERE / 'Audit.lean'
    src = target.read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) == 111
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    result = subprocess.run(['elan', 'run', release, 'lean', '-j1',
                            '-DwarningAsError=true', str(target)],
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    output = re.findall(r"'Pole196\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    output += [(name, '') for name in re.findall(
        r"'Pole196\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(name for name, _ in output) == sorted(names)
    for name, deps in output:
        assert not deps or set(deps.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
    print('Lean', len(names), release, 'warnings fatal, single thread, standard axioms only')


# These routines preserve integers and rationals throughout the transfer tests.
def tab(n, f):
    return tuple(tuple(f(i,j) for j in range(n)) for i in range(n))


def diag(a):
    return tab(len(a), lambda i,j:a[i] if i==j else 0)


def tr(A):
    return sum(r[i] for i,r in enumerate(A))


def trans(A):
    return tuple(zip(*A))


def mul(A,B,*tail):
    bt = trans(B)
    C = tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in bt) for row in A)
    return mul(C,*tail) if tail else C


def lin(*terms):
    return tab(len(terms[0][1]),lambda i,j: sum(c*A[i][j] for c,A in terms))


def sub(A,B):
    return lin((1,A),(-1,B))


def matpow(A,n):
    if n == 0:
        return diag([1]*len(A))
    if n == 1:
        return A
    H = matpow(A,n//2)
    return mul(H,H,A) if n%2 else mul(H,H)


def comm(A,B):
    return sub(mul(A,B),mul(B,A))


def twisttrace(A,permutation):
    return sum(r[permutation[i]] for i,r in enumerate(A))


def circ(w,shift,flip=0):
    return tuple(w[(j+shift)%len(w)] ^ flip for j in range(len(w)))


def shiftindex(m,shift,flip=0):
    rows = list(product(BITS,repeat=m))
    indices = {a:i for i,a in enumerate(rows)}
    return tuple(indices[circ(a,shift,flip)] for a in rows)


def bond(a,b,masked=0):
    # Equal to (V^2)_ab without thinning.  A masked unequal bond
    # survives with probability 1/4, independently for each such bond.
    return 5 if a==b else (1 if masked else 4)


def seam(row,twist,masked=0):
    return math.prod(bond(a,b,masked) for a,b in zip(row,row[1:]+(row[0]^twist,)))


def time_transfer(m,xflip,masked):
    rows = list(product(BITS,repeat=m))
    V = tuple(tuple(math.prod(2 if i==j else 1 for i,j in zip(a,b))
                    for b in rows) for a in rows)
    D = diag([seam(w,xflip,masked) for w in rows])
    return mul(V,D,V)


def space_transfer(pattern,tflip):
    cols = list(product(BITS,repeat=len(pattern)))
    # Integer realization similar, via a diagonal similarity, to the
    # reflection-positive transfer with half of each column weight per end.
    return tuple(tuple(seam(a,tflip)*math.prod(
        bond(i,j,p) for i,j,p in zip(a,b,pattern)) for b in cols) for a in cols)


def axes():
    cases = strict = screws = 0
    for m in (2,3,4):
        tables = {(e,s):time_transfer(m,e,s) for e,s in product(BITS,repeat=2)}
        for n in (2,3,4):
            for p in product(BITS,repeat=n):
                t = [mul(*(tables[e,s] for s in p)) for e in BITS]
                x = [matpow(space_transfer(p,e),m) for e in BITS]
                for tx,xx in product(BITS,repeat=2):
                    a = twisttrace(t[xx],shiftindex(m,0,tx))
                    b = twisttrace(x[tx],shiftindex(n,0,xx))
                    assert 0<a==b<=tr(x[tx])
                    assert a<=tr(t[xx])
                    cases += 1
                    strict += a<tr(x[tx])
    assert strict>0
    # The columns twisted by a shift of n/l have the same partition
    # function as a time circle of length n/l with a spatial shift of m.
    for l,m,k in [(2,1,1),(2,2,2),(3,1,1),(3,1,2),(4,1,1),(5,1,1)]:
        for s,sign in product(BITS,(-1,1)):
            n = k*l
            A = matpow(space_transfer((s,)*n,0),m)
            B = matpow(time_transfer(m*l,0,s),k)
            assert twisttrace(A,shiftindex(n,sign*k)) == twisttrace(B,shiftindex(m*l,sign*m))
            screws += 1
    return cases,strict,screws


def mixed_traces():
    rng = Random(196001)
    swaps = remainders = derivatives = failures = 0
    for _ in range(12):
        d = 2
        k = 2*d
        # Build a nontrivial commuting flip Z and two noncommuting
        # symmetric positive kernels by a common half-step and row mask.
        Y = tab(d,lambda i,j:rng.randrange(1,6))
        W = tab(d,lambda i,j:rng.randrange(1,5))
        H = tab(k,lambda i,j:(Y if i//d==j//d else W)[i%d][j%d])
        Z = tab(k,lambda i,j:int(i==(j+d)%k))
        I = diag([1]*k)
        B = mul(trans(H),H)
        A = mul(trans(H),diag([1,0]*2),H)
        L = sub(B,A)
        assert mul(A,Z)==mul(Z,A) and mul(B,Z)==mul(Z,B)
        assert tr(mul(L,L))<=tr(mul(L,B))
        assert tr(mul(L,B,Z))<=tr(mul(L,B))
        # Keep *every* mixed term in (B-L)^3-(B-L)^2.
        corr = lin((-1,mul(B,B,L)),(-1,mul(B,L,B)),(-1,mul(L,B,B)),
                   (1,mul(B,L)),(1,mul(L,B)),(1,mul(B,L,L)),(1,mul(L,B,L)),
                   (1,mul(L,L,B)),(-1,mul(L,L)),(-1,mul(L,L,L)))
        assert sub(sub(matpow(A,3),matpow(A,2)), sub(matpow(B,3),matpow(B,2)))==corr
        derivatives += 1
        P = [matpow(A,i) for i in range(18)]
        Q = [matpow(B,i) for i in range(4)]
        bend = matpow(sub(P[2],P[1]),2)
        for n in range(2,len(P)):
            rhs = lin((1,P[2]),(n-2,sub(P[3],P[2])),
                      *((n-3-i,mul(bend,P[i])) for i in range(n-3)))
            assert P[n]==rhs
            assert tr(mul(bend,Z))<=tr(bend)
            remainders += 1
        for i,j,h,v in product((1,2,6),(1,3),(1,3,7),(1,2)):
            a,b,c,e = P[i],Q[j],P[h],Q[v]
            diff = sub(mul(a,b,c,e),mul(a,c,b,e))
            cm = mul(comm(a,b),comm(c,e))
            for z in (I,Z):
                assert 2*tr(mul(z,diff))==tr(mul(z,cm))
                swaps += 1
                failures += tr(mul(z,diff))!=0
    assert failures>0
    return swaps,failures,remainders,derivatives


def swap_sign():
    # Evaluate all output atoms without commuting either report through a gap.
    # A fifth, fixed label contributes zero.  The diagonal of Delta is arbitrary.
    g = (1,0,3,2,4)
    n = len(g)
    C = tab(n,lambda i,j:int(i==g[j]))
    eye = diag([1]*n)
    a = (3,3,7,7,0)
    Delta = tab(n,lambda i,j:(i//2-7 if i==j else a[i] if i==g[j] else i//2+j//2))
    row = [(2,8),(8,2),(4,1),(1,4),(3,3)]
    assert mul(Delta,C)==mul(C,Delta)
    cases = nz = 0
    for j in range(5):
        for seq in product(BITS,repeat=j):
            prefix = [math.prod(r[y] for y in seq) for r in row]
            pair = {}
            for y,z in product(BITS,repeat=2):
                h = diag([q*r[y] for q,r in zip(prefix,row)])
                l = diag([r[z] for r in row])
                raw = tr(sub(mul(h,Delta,l,eye,C),mul(h,eye,l,Delta,C)))
                assert raw == sum(prefix[i]*r[y]*a[i]*(row[g[i]][z]-r[z])
                                  for i,r in enumerate(row))
                pair[y,z] = raw
            for y,z in product(BITS,repeat=2):
                out = -(pair[y,z]-pair[y,1-z]-pair[1-y,z]+pair[1-y,1-z])
                want = sum(prefix[i]*a[i]*(r[y]-row[g[i]][y])*(r[z]-row[g[i]][z])
                           for i,r in enumerate(row))
                assert out == 2*want
                cases += 1
                nz += want!=0
    assert nz>0
    return cases,nz



def normalized(row):
    tot = sum(row)
    return tuple(F(x,tot) for x in row)


def entropy(row):
    return -sum(float(x)*math.log(x) for x in row if x)


def tv(p,q):
    return sum(abs(x-y) for x,y in zip(p,q))/2


def phi(x):
    return math.log(2)-entropy(((1+x)/2,(1-x)/2))


def posterior():
    out = range(4)
    flip = lambda u: u^1
    g = (1,0,3,2,5,4,6)
    I = range(len(g))
    base = [(2,8,3,5),(4,1,7,1),(1,1,1,1),(1,1,2,2)]
    r = [normalized(tuple(base[i//2][u^(i%2)] for u in out)) for i in I]
    s = [F(u,7) for u in (6,6,4,4,0,0,7)]
    a = (3,3,7,7,2,2,0)
    theta = [[s[i]*r[i][u] for u in out] for i in I]
    rejected = [normalized((3,2,9,1) if i%2==0 else (2,3,1,9)) for i in I]
    sigma = [[theta[i][u]+(1-s[i])*rejected[i][u] for u in out] for i in I]
    acts = [tv(r[i],r[g[i]]) for i in I]
    raw = [tv(sigma[i],sigma[g[i]]) for i in I]
    assert all(theta[i][u]==theta[g[i]][flip(u)] for i in I for u in out)
    assert all(abs(raw[i]-acts[i])<=2*(1-s[i]) for i in I)
    atom_count = histories = experiments = 0
    for k in range(1,5):
        for d,i in product((F(1,8),F(1,3),F(1,2),F(1)),I):
            assert int(raw[i]>=d)<=int(acts[i]>=d/2)*s[i]**(k+1) + (
                int(raw[i]>=d)*(k+1+4/d)*(1-s[i]))
        for keep in [(1,1,1,1,1,1,1),(1,0,F(1,4),F(3,4),0,1,1)]:
            b = [a[i]*s[i]**(k+1)*keep[i] for i in I]
            L = sum(b)
            rho = normalized(b)
            goal = sum(float(p)*phi(d) for p,d in zip(rho,acts))
            total_I = log_losses = 0.
            spent = []
            for j in range(k):
                second = selected = norm = F(0)
                information = 0.
                for seq in product(out,repeat=j):
                    likelihood = [math.prod(row[u] for u in seq) for row in r]
                    weight = [rho[i]*likelihood[i] for i in I]
                    marginal = sum(weight)
                    post = normalized(weight)
                    pred = [sum(post[i]*r[i][u] for i in I) for u in out]
                    R = tv(pred,[pred[flip(u)] for u in out])
                    E = {u for u in out if pred[u]>pred[flip(u)]}
                    assert R==sum(pred[u]-pred[flip(u)] for u in E)
                    reward = [sum(r[i][u]-r[i][flip(u)] for u in E) for i in I]
                    square = sum(weight[i]*reward[i]**2 for i in I)
                    assert marginal*R**2<=square
                    second += marginal*R**2
                    q = entropy(pred)-sum(float(post[i])*entropy(r[i]) for i in I)
                    assert q+1e-12>=sum(float(post[i])*phi(acts[i]) for i in I)-math.log1p(R)
                    information += float(marginal)*q
                    # Compute the signed tail from subprobabilities, then
                    # apply the selected event on both coordinates.  Thin only here.
                    coefficient = [a[i]*math.prod(theta[i][u] for u in seq) for i in I]
                    tensor = tab(4,lambda u,v:sum(coefficient[i]*
                           (theta[i][u]-theta[g[i]][u])*(theta[i][v]-theta[g[i]][v]) for i in I))
                    z = sum(tensor[u][v] for u in E for v in E)
                    assert z == sum(a[i]*s[i]**(j+2)*likelihood[i]*reward[i]**2 for i in I)
                    assert z>=L*square
                    selected += z
                    norm += sum(abs(v) for row in tensor for v in row)
                    atom_count += 16
                    histories += 1
                assert L*second<=selected<=norm
                loss = math.log1p(math.sqrt(second))
                assert information+loss>=goal-1e-12
                spent.append(norm)
                total_I += information
                log_losses += loss
            assert entropy(rho)>=total_I-1e-12>=k*goal-log_losses-2e-12
            assert goal <= entropy(rho)/k + math.log1p(math.sqrt(max(spent)/L))+1e-12
            experiments += 1
    return experiments,histories,atom_count


def overlap():
    rng = Random(196032)
    cuts = decompositions = 0
    for n in range(2,8):
        rows = [normalized([rng.randrange(0,9)+int(i==j) for j in range(n)]) for i in range(n)]
        X = n
        prior = normalized([1+i%2 for i in range(n)])
        p = [sum(prior[i]*rows[i][u] for i in range(n)) for u in range(n)]
        nu = [normalized([rng.randrange(0,11)+int(i==j) for j in range(n)]) for i in range(3)]
        coeff = (F(1,3),F(1,7),F(3,8))
        a = [sum(c*r[u] for c,r in zip(coeff,nu)) for u in range(n)]
        for L in (F(1,2), F(1), F(3), F(7), F(20)):
            b = [X*x/L for x in p]
            w = sum(min(x,y) for x,y in zip(a,b))
            opt = {u for u in range(n) if a[u]>b[u]}
            assert sum(x for i,x in enumerate(a) if i not in opt)<=w
            assert X*sum(p[i] for i in opt)<=L*w
            values = [sum((a,b)[flag][i] for i,flag in enumerate(mask))
                      for mask in product(BITS,repeat=n)]
            cuts += len(values)
            assert min(values)==w
            masses = [sum(min(c*x,y) for x,y in zip(r,b)) for c,r in zip(coeff,nu)]
            assert sum(masses)>=w
            r = nu[masses.index(max(masses))]
            z = [min(x,y) for x,y in zip(r,b)]
            assert sum(z)>=w/len(nu)
            pieces = [[z[u]*prior[i]*rows[i][u]/p[u] if p[u] else 0
                       for u in range(n)] for i in range(n)]
            assert [sum(q[u] for q in pieces) for u in range(n)]==z
            assert all(q[u]<=2*rows[i][u]/L for i,q in enumerate(pieces) for u in range(n))
            for j in range(n):
                assert sum(sum(q) for q in pieces[j:])>=sum(z)-2*j/L
                decompositions += 1
    # Threshold inversion at several finite margins, taking logarithms first.
    for C,alpha in product((1.,3.,99.),(.05,.5,.95)):
        c = (1-alpha)/(8*C)
        for H in (100.,1000.,10000.):
            assert math.log(math.exp(-alpha*H)+c)+(alpha+2*C*c)*H < H
    return cuts,decompositions


def eig_top(A):
    assert math.isclose(A[1][0],A[0][1],rel_tol=1e-10,abs_tol=1e-10)
    return (tr(A)+math.hypot(A[0][0]-A[1][1], 2*A[0][1]))/2


def poles():
    # Test a signed high eigencolumn, an asymmetric half-step, an empty
    # high spectrum, and a repeated eigenvalue without a basis convention.
    cases = signed = collective = 0
    for z,y,angle in product((1.1,1.6,2.1),(.2,1.,1.05,1.1),(.0,.19,.53,1.34)):
        c,s = math.cos(angle),math.sin(angle)
        U = ((c,-s),(s,c))
        def spectral(values):
            return mul(U,diag(values),trans(U))
        B = spectral((z,y))
        H0 = spectral((math.sqrt(z),math.sqrt(y)))
        for weights in ((1,1,1,1),(1,.2,.9,.6),(1,0,0,0),(.1,.3,.7,1),(0,0,0,0)):
            H = tab(2,lambda i,j: H0[i][j]*weights[2*i+j])
            M = mul(trans(H),H)
            assert all(-1e-12<=M[i][j]<=B[i][j]+1e-12 for i,j in product(BITS,repeat=2))
            root = eig_top(M)
            g0 = None
            for t in (1.,1.01,1.06,1.2,1.8,2.5):
                excess = (max(0,z-t),max(0,y-t))
                R = spectral(excess)
                J = mul(H,U,diag([math.sqrt(u) for u in excess]))
                gram = mul(trans(J),J)
                value = eig_top(gram)
                via_R = eig_top(mul(H,R,trans(H)))
                assert abs(value-via_R)<1e-10
                if t==1:
                    g0 = value
                assert -1e-10<=g0-value<=(t-1)*root+1e-10
                v = [math.sqrt(max(0,R[i][i])) for i in BITS]
                upper = sum(v[i]*M[i][j]*v[j] for i,j in product(BITS,repeat=2))
                cost = tr(mul(R,M))
                assert root*(root-t)<=value+1e-10
                assert value<=cost+1e-10<=upper+2e-10
                assert root<=t+value+1e-10
                if root>1:
                    assert math.log(root)<=math.log(t)+value+1e-10
                absolute = sum(excess[k]*abs(U[i][k])*abs(U[j][k])*M[i][j]
                               for i,j,k in product(BITS,repeat=3))
                assert cost<=absolute+1e-10
                signed += cost+1e-8<absolute
                collective += value>max(gram[0][0],gram[1][1])+1e-8
                cases += 1
    assert min(signed,collective)>0
    return cases,signed,collective



def geometry():
    folds = gaps = chords = 0
    for R in (2,4,8,16,32,64):
        w = 3*R+2
        a = w+1
        T = 48*a
        for l in (12,24):
            p = T//l
            for sign in (-1,1):
                # A single x-cell, x-forward closes at time +sign*p.
                # The alternate chart is a p-by-l strip.  Verify every
                # oriented neighbor including both boundary wraps.
                chart = lambda i:(i%p,(sign*(i//p))%l)
                assert len({chart(i) for i in range(T)})==T
                for i in range(T):
                    y,x = chart(i)
                    assert chart((i+sign*p)%T)==(y,(x+1)%l)
                    assert chart((i+1)%T)==((y+1)%p,(x+sign*int(y==p-1))%l)
                    folds += 1
        for s,t in product((0,2*a),repeat=2):
            for j,k in ((s,t),(0,t),(s,0),(0,0)):
                h = [12*a+j,8*a,-4*a-k,-8*a]
                g = [min((u-v)%T,(v-u)%T)-w for u in h for v in h if u!=v]
                assert len(g)==12 and min(g)>=w+2
                assert all(-T//2+w//2<u<T//2-w//2 and (2*u-w)%2==0 for u in h)
                assert all(T%l==0 for l in (12,24))
                gaps += 1
        for b in range(1,R+1):
            groups = R//b
            assert b*groups<=R<=2*b*groups
            # EPO46, including the lower tail after 16 candidates fail.
            delta = F(1,8)
            U = max(10000,4*b)
            s0 = delta*U/65536
            t = delta*R*U/(512*b)
            assert (delta*groups/2)*(U-s0)-groups-10*s0-3 > 16*t
    for l in (2,12,24):
        for j in range(1,l):
            ang = 2*math.pi*j/l
            assert abs(1-complex(math.cos(ang),math.sin(ang))) <= (
                (1-math.cos(ang))/math.sin(math.pi/l)+1e-12)
            chords += 1
    return folds,gaps,chords


def toy():
    ranks = moves = switches = 0
    for n in range(2,12):
        I = diag([1]*n)
        P = tab(n,lambda i,j:F(1,n))
        assert mul(P,P)==P
        for b in (F(1,10),F(1,3),F(2,5)):
            # 1+alpha is exactly (1+b)^2, and the half-step uses 1+b.
            alpha = (1+b)**2-1
            B = lin((1,I),(alpha,P))
            H = lin((1,I),(b,P))
            assert mul(H,H)==B
            assert tr(B)==n+alpha
            for j in range(n):
                Q = diag([0]*j+[1]*(n-j))
                A = mul(H,Q,H)
                A2 = mul(Q,B,Q)
                root = 1+alpha*F(n-j,n)
                assert all(sum(row)==root for row in A2[j:])
                for m in (1,2,3):
                    assert tr(matpow(A,m))==n-j-1+root**m
                ranks += 1
            L = lin((b,P),(-b/n,I))
            M = sub(H,L)
            assert M==diag([1+b/n]*n)
            assert tr(mul(L,H))==b*b*(1-F(1,n))
            local = diag([1+alpha]+[1]*(n-1))
            assert all(tr(matpow(B,m))==tr(matpow(local,m)) for m in range(1,5))
            moves += 1
    I = diag([1,1])
    C = ((0,1),(1,0))
    for t in range(2,100):
        n = t*t
        L = lin((F(1,t),C))
        B = lin((1,I),(1,L))
        assert n*tr(mul(L,L))==n*tr(mul(L,B))==2
        assert n*tr(mul(L,B,C))==2*t
        switches += 1
    return ranks,moves,switches

def repeated():
    # Integer, strictly positive transfer.  The third positive mode vanishes
    # on two states.  Products below keep signs until the full half-step.
    I = range(4)
    v = (1,1,-1,-1)
    z = (1,-1,0,0)
    T = tab(4,lambda i,j:8*(i==j)+2+v[i]*v[j]+z[i]*z[j])
    assert min(min(r) for r in T)>0
    eig = [(16,(1,1,1,1)),(12,v),(10,z),(8,(0,0,1,-1))]
    mv = lambda A,x: tuple(sum(a*b for a,b in zip(row,x)) for row in A)
    norm2 = lambda x: sum(t*t for t in x)
    assert all(mv(T,x)==tuple(l*y for y in x) for l,x in eig)
    configs = paths = strict = 0
    for h in (2,3,4):
        W = matpow(T,h+1)
        allpaths = [(seq,math.prod(T[a][b] for a,b in zip(seq,seq[1:])))
                    for seq in product(I,repeat=h+2)]
        for sets in [({0,1},{0,1,2}),({0,2},{0,1,2},{0,3}),
                     ({0},{2},{1}),({1},{0,3}), (set(),{1,3}), (set(I),{1,2})]:
            b = len(sets)
            A = [[0]*4 for _ in I]
            for seq,weight in allpaths:
                # Reject a column only if it hits at every one of h times.
                if not any(all(i in f for i in seq[1:-1]) for f in sets):
                    A[seq[0]][seq[-1]] += weight
                paths += 1
            A = tuple(map(tuple,A))
            terms = []
            for pick in product(BITS,repeat=b):
                q = [int(all(i in f for u,f in zip(pick,sets) if u)) for i in I]
                U = mul(T,matpow(mul(diag(q),T),h))
                terms.append(((-1)**sum(pick),sub(U,W)))
                for l,x in eig:
                    err = norm2(mv(sub(U,W),x))
                    bad = sum(t*t for t,y in zip(x,q) if not y)
                    assert err<=h*h*16**(2*(h+1))*bad
            assert A==lin(*terms)
            for l,x in eig:
                err = norm2(mv(A,x))
                bad = sum(x[i]**2 for f in sets for i in I if i not in f)
                assert err<=(2**b*h)**2*16**(2*h+2)*bad
                if not bad:
                    assert err==0
                    strict += norm2(mv(A,tuple(map(abs,x))))>0
                configs += 1
    assert strict>0
    return configs,paths,strict


def moment_dual():
    # Manufacture exact boundary and interior optimizers from their
    # supporting hyperplane, then test them against a rational grid.
    rng = Random(196062)
    virtual = (F(0),F(1,3),F(2,3),F(1))
    dot = lambda x,y:sum(a*b for a,b in zip(x,y))
    cuts = candidates = moments = 0
    for h,L in product((2,3,4,7),(F(3,2),F(4),F(17))):
        rows = [normalized([rng.randrange(1,17) for _ in virtual]) for _ in range(7)]
        u = [dot(row,virtual) for row in rows]
        b = [h/L*v**(h-1) for v in u]
        p = [dot(b,col) for col in zip(*rows)]
        rho = [r*k for r,k in zip(p,(F(1,2),1,1,F(3,2)))]
        obj = lambda f:sum(r*(1-x) for r,x in zip(rho,f))+sum(dot(q,f)**h for q in rows)/L
        omega = obj(virtual)
        for g in product((F(0),F(1,2),F(1)),repeat=4):
            assert obj(g)>=omega+dot([r-t for r,t in zip(p,rho)],
                                    [x-y for x,y in zip(g,virtual)])>=omega
            candidates += 1
        cut = [int(2*t>=1) for t in virtual]
        assert all(dot(row,cut)<=2*u0 for row,u0 in zip(rows,u))
        assert all(1-y<=2*(1-x) for y,x in zip(cut,virtual))
        z = [min(a,c) for a,c in zip(p,rho)]
        assert sum(z)==omega+(h-1)/L*sum(t**h for t in u)
        assert max(b)<=h/L
        # Avoid fractional powers.  Since b_i=h/L*u_i^(h-1), the
        # conjugate norm inequality follows by clearing the (h-1)-th root.
        assert (h/L)**h*sum(t**h for t in u)**(h-1)<=h**h/L*omega**(h-1)
        for f in product(BITS,repeat=4):
            assert dot(z,f)**h<=(h/L)**h*sum(t**h for t in u)**(h-1)*sum(
                dot(row,f)**h for row in rows)
            cuts += 1
    for t,m in product(range(2,9),range(2,7)):
        # X=t^m flat rows, p_i=1/t.  The single-hit cost diverges
        # with t, the m-hit cost is exactly one before the additive constant.
        assert t**m*F(1,t)**m==1 and t**m*F(1,t)==t**(m-1)
        moments += 1
    return candidates,cuts,moments


def count_all_hits():
    # The same Gram perturbation as in EPO63, with a nondiagonal
    # V^*V and independent, noncommuting left/right remainders.
    rng = Random(196063)
    n = 3
    V = ((F(1), F(3,5), F(0)), (F(0), F(4,5), F(5,13)), (F(0), F(0), F(12,13)))
    G = mul(trans(V),V)
    assert all(G[i][i]==1 for i in range(n))
    E = sub(G,diag([1]*n))
    hs2 = lambda A:tr(mul(trans(A),A))
    count = singles = 0
    for h in range(2,6):
        for _ in range(3):
            p = [F(rng.randrange(1,11),10) for i in range(n)]
            D = diag(p)
            T = mul(V,D,trans(V))
            errs = [tab(n,lambda i,j:F(rng.randrange(0,3),30)) for k in range(h)]
            full = mul(*(lin((1,T),(1,H)) for H in errs))
            by_order = [0]*(h+1)
            gram = [0]*(h+1)
            for flags in product(BITS,repeat=h):
                j = sum(flags)
                term = tr(mul(*(H if flag else T for H,flag in zip(errs,flags))))
                by_order[j] += term
                gterm = tr(mul(*(mul(D,E) if f else D for f in flags)))
                gram[j] += gterm
                if j==1:
                    H = errs[flags.index(1)]
                    assert term**2<=hs2(H)*hs2(matpow(T,h-1))
                    assert gterm==0
                    singles += 1
                count += 1
            assert tr(full)==sum(by_order)
            assert by_order[0]==sum(gram)
            assert gram[0]==sum(x**h for x in p)
            assert gram[1]==0
    return count,singles


def physical():
    v = [1/math.tanh(math.pi*s/32) for s in (1,3)]
    upper = 4*math.prod(v)/sum(v)**2
    assert 0 < upper**3 < upper < 1
    iso, elongated = [],[]
    for n in (8,32,128,512,2048):
        iso.append(2*n*math.asinh(math.sin(math.pi/n)))
        elongated.append(2*n*math.asinh(math.sin(math.pi/(n*n))))
        if n>=32:
            assert 4*math.sin(math.pi/n)**2 < 1/math.log(n)
    assert iso==sorted(iso) and abs(iso[-1]-2*math.pi)<1e-5
    assert elongated==sorted(elongated,reverse=True) and elongated[-1]<.004
    assert F(4,3)**3==F(64,27) and 4*math.pi<32 and 2-40*F(1,20)==0
    assert math.isclose(8*math.sin(math.pi/4)**2,4)
    count = 0
    for p,q,a,b in product(range(1,6),repeat=4):
        K = lambda j:p*a**j+q*b**j
        assert K(1)*K(3)-K(2)**2==p*q*a*b*(a-b)**2
        assert (p+q)*K(2)-K(1)**2==p*q*(a-b)**2
        count += 1
    for beta in (0.4,1.,3.):
        assert 0<math.tanh(beta)**500<math.tanh(beta)**50<1
    return f'U1 {upper:.6g}, {upper**3:.6g}; Maxwell {iso[-1]:.7g}, {elongated[-1]:.7g}; heat {count}'



if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--lean',action='store_true')
    args = parser.parse_args()
    print('EPO manuscript labels, relative links',manuscript())
    print('EPO7–8,43 two axes, strict parity comparisons, screws',axes())
    print('EPO10–16,28 swaps, nonzero, remainders, cubic masks',mixed_traces())
    print('EPO19–22 projected signs, nonzero',swap_sign())
    print('EPO23–26 priors, histories, atoms',posterior())
    print('EPO31–38 threshold masks, deletions',overlap())
    print('EPO32,47–49 Gram cases, strict sign savings, coherent gains',poles())
    print('EPO42–46 folded cells, layouts, chords',geometry())
    print('EPO51–53 rank-one masks, changed ends, parity obstruction',toy())
    print('EPO54–59 signed modes, enumerated paths, exact cancellations',repeated())
    print('EPO60–62 convex alternatives, dual cuts, rare rows',moment_dual())
    print('EPO63 cyclic terms, lone-remainder tests',count_all_hits())
    print(physical())
    if args.lean:
        lean()
    print('EPO OK')

