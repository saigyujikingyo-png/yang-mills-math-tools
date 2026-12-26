"""Finite EB cross-checks. Deterministic, offline, no new gauge trajectories."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    toolchain = (core / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    cache = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert cache
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache)))
    path = here / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(sorry|admit|axiom|unsafe)\b", src)
    proc = subprocess.run(["elan", "run", toolchain, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    report = re.findall(r"'IsoBox214\.(\w+)' depends on axioms: \[([^\]]+)\]",
                        proc.stdout)
    report.extend((name, "") for name in re.findall(
        r"'IsoBox214\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert sorted(a for a, _ in report) == sorted(names) and len(set(names)) == len(names)
    assert len(names) == 95
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in report)
    print(len(report), "Lean declarations checked by name")


def close(x, y, tol=1.e-10):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def odds():
    ct = 0
    for u, w, h in product(range(-7, 25), range(-7, 25), range(23)):
        cost = (2*u-w > h)+(2*w-u > h)
        assert (max(u, w)>h)+(2*min(u, w)-max(u, w)>h) <= cost
        ct += 1
    # Common-corner row/column bookkeeping, including the projection with a corner omitted.
    def info(x, y, z):
        x, y, z = set(x), set(y), set(z)
        assert x.isdisjoint(y) and (x | y).isdisjoint(z)
        return Counter({frozenset(x|y|z):1, frozenset(z):1,
                        frozenset(x|z):-1, frozenset(y|z):-1})
    def linear(*c):
        x = Counter()
        for a, b in c:
            x.update({j:a*v for j, v in b.items()})
        return x
    for i in range(16):
        k = ''.join('0123'[j] for j in range(4) if (i>>j)&1)
        a = info('BL','DR','AC'+k)
        b = linear((1,info('B','D','ACLR'+k)), (1,info('L','DR','AC'+k)),
                   (1,info('B','R','ACL'+k)))
        assert a == b
        assert info('B0','D2','AC'+k.replace('0','').replace('2','')) != info('B','D','AC'+k)
    print("EB1-4", ct, "direction/threshold tests, 16 common-corner expansions")


axes = tuple(range(4))


def move(v, i, N):
    return tuple((u+(j==i)) % N[j] for j, u in enumerate(v))


def coboundary(N, k):
    points = list(product(*(range(n) for n in N)))
    src = [(x,a) for x in points for a in combinations(axes,k)]
    dst = [(x,a) for x in points for a in combinations(axes,k+1)]
    pos = {e:j for j,e in enumerate(src)}
    d = np.zeros((len(dst),len(src)), dtype=np.int64)
    for z,(v,a) in enumerate(dst):
        for j,i in enumerate(a):
            g = a[:j]+a[j+1:]
            d[z,pos[v,g]] -= (-1)**j
            d[z,pos[move(v,i,N),g]] += (-1)**j
    return d, src


def theta(a):
    r = np.arange(-150,151)
    return np.exp(-a*r*r).sum()


def gaussian():
    grids = [(2,2,2,2), (2,2,3,3), (3,3,3,3), (4,3,3,3)]
    shapes = traces = 0
    for N in grids:
        v = math.prod(N)
        d0, x0 = coboundary(N,0)
        d1, x1 = coboundary(N,1)
        d2, x2 = coboundary(N,2)
        assert not (d1@d0).any() and not (d2@d1).any()
        vals = np.linalg.eigvalsh(d0.T@d0)[1:]
        close(np.linalg.svd(d1,compute_uv=False)[:3*(v-1)]**2,np.repeat(vals[::-1],3))
        assert np.linalg.matrix_rank(d2)==3*(v-1)
        # The integral bases of harmonic periods use one cut at coordinate zero.
        chi = np.array([[int(a==(i,) and x[i]==0) for i in axes] for x,a in x1])
        assert not (d1@chi).any()
        basis = np.column_stack((d0[:,:-1],chi))
        logdet = np.log(vals).sum()
        close(np.linalg.slogdet(basis.T@basis)[1], logdet+math.log(v))
        for i,j in combinations(axes,2):
            cut = np.array([int(a==(i,j) and x[i]==x[j]==0) for x,a in x2])
            assert not (d2@cut).any()
            h = np.array([int(a==(i,j))/(N[i]*N[j]) for _,a in x2])
            close(h@h, v/(N[i]*N[i]*N[j]*N[j]))
            close(d1@np.linalg.lstsq(d1,cut-h,rcond=None)[0],cut-h)
        for beta in (.15, .3, .8):
            b = 2*math.pi**2*beta
            logz = -1.5*(v-1)*math.log(2*math.pi*beta)+.5*math.log(v)-logdet
            for i,j in combinations(axes,2):
                logz += math.log(theta(b*v/(N[i]*N[j])**2))
            for d in axes:
                H, vol = N[d], v//N[d]
                spatial = axes[:d]+axes[d+1:]
                energies = [2*math.asinh(math.sqrt(sum(math.sin(math.pi*p/N[i])**2
                                for p,i in zip(r,spatial))))
                            for r in product(*(range(N[i]) for i in spatial)) if any(r)]
                ll = -1.5*vol*math.log(2*math.pi*beta)-sum(energies)
                lk = -2*sum(math.log1p(-math.exp(-H*z)) for z in energies)
                for i in spatial:
                    lk += math.log(theta(H*N[i]**2/(2*beta*vol)))
                for i,j in combinations(spatial,2):
                    lk += math.log(theta(b*H*vol/(N[i]*N[j])**2))
                close(logz, H*ll+lk)
                traces += 1
        shapes += 1
    # Shape comparison of EB9 by accelerated theta integral and lattice differences.
    def mean_energy(n):
        a = np.sin(math.pi*np.arange(n)/n)**2
        u = a[:,None]+a
        return sum(float((2*np.arcsinh(np.sqrt(u+t))).sum()) for t in a)/n**3
    # integral of t*(theta(pi*t)^3-1) over (0,infty), including the dual zero term
    pts, ws = np.polynomial.legendre.leggauss(80)
    t = (pts+1.)*3.5+1
    ref = 1.5+3.5*sum(w*(y+y**(-1.5))*(theta(math.pi*y)**3-1) for w,y in zip(ws,t))
    # theta(t)=t^-1/2 theta(1/t), so dual integrand has exponent -3/2.
    estimates=[]
    for n in (12,24,48,96):
        estimates.append((mean_energy(2*n)-mean_energy(n))*n**4*16/15)
    assert abs(estimates[-1]-ref)<.001
    assert all(abs(x-ref)>abs(y-ref) for x,y in zip(estimates, estimates[1:]))
    print("EB6-9", shapes, "cochain lattices,",traces,"axis/flux trace identities,",
          "pressure", round(ref,9), "lattice comparison", round(estimates[-1],9))


def finite_periodic(rng):
    tests = slabs = 0
    for q,P in ((2,3),(3,4),(4,5)):
        c = 2*math.pi**2*.25
        n = P*q
        k = np.arange(n)
        x = k/q
        h = (np.arange(P)==0).astype(float)+.003
        f = sum(np.exp(-c*(x+P*j)**2/4) for j in range(-12,13))
        for a in [h,f,f**4,h**2]:
            w = np.fft.fft(a)/len(a)
            assert np.max(abs(w.imag)) < 1.e-12 and np.min(w.real)>-1.e-12
            tests += 1
        # The unfolded zero-winding Gaussian is a minorant already on each lift.
        for d in range(-2*q,2*q+1):
            for j in range(P):
                t = d/q+j
                assert f[(d+q*j)%n]**4+1.e-13 >= sum(math.exp(-c*(t+P*r)**2)
                                                      for r in range(-12,13))
                tests += 1
        # The normal angles must be integrated, leaving a nonnegative Fourier projector.
        for _ in range(15):
            g = rng.integers(n,size=(12,4))
            w = rng.integers(P,size=(12,2))
            delta = g[None,:,:]-g[:,None,:]
            a = sum(f[(delta-l)%n].prod(axis=2) for l in range(n))/n
            s = a*h[(w[None,:,:]-w[:,None,:])%P].prod(axis=2)
            close(s,s.T)
            assert np.linalg.eigvalsh(s)[0] > -1.e-10
            slabs += 1
    print("EB10,11,14",tests,"Fourier and winding comparisons,",slabs,"cross-layer Gram tests")


# Symbolic incidence for all direction choices in EB12--14. A, H, D, F are formal symbols.
# The tag used to address H is represented by the full partner edge. With distinct tags
# this is the fine partition. Identifying any tags preserves these identities.
def cell_word(a, exterior):
    out=Counter()
    def vertex(pos):
        return tuple(int(d in pos) for d in axes)
    def edge(v,i):
        return (i,tuple(b if j!=i else 0 for j,b in enumerate(v)))
    def share(v,e):
        return (v,e,1-2*v[e] if e in a else exterior[e])
    def add_A(i,v,s):
        I = edge(v,i)
        out[('A',I)] += s
        for end in (0,1):
            vv = tuple(v[j] if j!=i else end for j in axes)
            for e in axes:
                if e!=i:
                    out[('D',I,share(vv,e))] += s*(-1)**end
    def add_face(i,j,base,s):
        if i>j:
            add_face(j,i,base,-s)
            return
        for x,y in product(range(2),repeat=2):
            v = vertex(base|({i} if x else set())|({j} if y else set()))
            t = s*(-1)**(x+y)
            I,J=edge(v,i),edge(v,j)
            out[('H',I,J)] += t
            out[('H',J,I)] -= t
            for e in axes:
                if e not in (i,j):
                    out[('F',I,J,share(v,e))] += t
    if len(a)==2:
        i,j=a
        add_A(j,vertex({i}),1)
        add_A(j,vertex(set()),-1)
        add_A(i,vertex({j}),-1)
        add_A(i,vertex(set()),1)
        add_face(i,j,set(),1)
    else:
        for k,i in enumerate(a):
            b = a[:k]+a[k+1:]
            add_face(*b,{i},(-1)**k)
            add_face(*b,set(),-(-1)**k)
    return out


def transform(word,a,perm,flip):
    out=Counter()
    def vec(v):
        w = [0]*4
        for i in axes:
            w[perm[i]] = v[i] ^ int(i in flip and i in a)
        return tuple(w)
    def edge(I):
        i,v=I
        w=list(vec(v))
        w[perm[i]]=0
        return (perm[i],tuple(w))
    def share(sh):
        v,e,z=sh
        return (vec(v),perm[e], -z if e in flip else z)
    for tag,s in word.items():
        b,I,*other=tag
        t=[b,edge(I)]
        if b=='A' and I[0] in flip:
            s=-s
        if b in ('H','F'):
            t.append(edge(other[0]))
            if b=='F' and t[1][0]>t[2][0]:
                t[1],t[2]=t[2],t[1]
                s=-s
        if b in ('D','F'):
            t.append(share(other[-1]))
        out[tuple(t)] += s
    return out


def incidence():
    count=terms=0
    for k in (2,3):
        for a in combinations(axes,k):
            rest = [j for j in axes if j not in a]
            for d in product((-1,1),repeat=len(rest)):
                exterior = dict(zip(rest,d))
                w = cell_word(a,exterior)
                for perm in permutations(axes):
                    order=[perm[i] for i in a]
                    inv=sum(x>y for i,x in enumerate(order) for y in order[i+1:])
                    for flip in [()] + [(i,) for i in axes]:
                        ext={perm[i]:(-s if i in flip else s) for i,s in exterior.items()}
                        b = tuple(sorted(order))
                        sign = (-1)**(inv+sum(i in flip for i in a))
                        v = cell_word(b,ext)
                        assert transform(w,a,perm,flip)==Counter({j:sign*s for j,s in v.items()})
                        count += 1
                for i in a:
                    for key in w:
                        # After taking the normal H arrays as common, every remaining
                        # variable in a summand belongs to a single wall.
                        ty,I,*other = key
                        sides = set()
                        if I[0]!=i:
                            sides.add(I[1][i])
                        if ty in ('H','F') and other[0][0]!=i:
                            sides.add(other[0][1][i])
                        if ty in ('D','F'):
                            sh=other[-1]
                            sides.add(sh[0][i])
                            if sh[1]==i:
                                assert sh[2]==1-2*sh[0][i]
                        assert len(sides)==1 or (ty=='A' and I[0]==i)
                        terms += 1
    # Every H slot occurs at a single corner, and every hidden F address at most once.
    n=(3,3,3,3)
    used=set()
    for v in product(range(3),repeat=4):
        for i,j in combinations(axes,2):
            for e,f in product((0,1),repeat=2):
                I=(i,move(v,j,n) if f else v)
                J=(j,move(v,i,n) if e else v)
                assert (I,J) not in used and (J,I) not in used
                used.update([(I,J),(J,I)])
    print("EB12-14", count,"signed cell symmetries,",terms,"layer incidences,",len(used),"unique H slots")


def relabel(t):
    d={}
    return tuple(d.setdefault(a,len(d)) for a in t)


def matching(a,b,n,r):
    if relabel(a)!=relabel(b):
        return F(0)
    k=len(set(a))
    return F((n*r)**len(a)*math.perm(n//r,k),math.perm(n,k)**2)


def moments():
    n,r=8,2
    dom=range(n)
    # Count all size-four partial injections rather than sampling their entries.
    first=np.arange(4)
    counts=np.zeros((4,4),dtype=np.int64)
    factors=0
    for d in combinations(dom,4):
        for w in permutations(dom,4):
            z=dict(zip(d,w))
            success=True
            for i in first:
                success=success and z.get(i)==i
                counts[i,i]+=success
            factors+=1
    for k in range(1,5):
        assert F(int(counts[k-1,k-1]), factors)*(n*r)**k==matching(first[:k],first[:k],n,r)
    s=F(1)+F(4*r,n)
    a=F(10**5)
    choices=[(1+a,(s-1)/(a*a+s-1)),(1-(s-1)/a,a*a/(a*a+s-1))]
    mom=[sum(p*x**j for x,p in choices) for j in range(5)]
    assert mom[:3]==[1,1,s]
    lam=F(99,100)
    memo={}
    def term(l,t):
        sig=(relabel(l),relabel(t))
        if sig in memo:
            return memo[sig]
        val=F(0)
        for k in range(len(l)+1):
            for idx in combinations(range(len(l)),k):
                val+=(1-lam)**(len(l)-k)*lam**k*mom[k]*matching(
                    tuple(l[i] for i in idx),tuple(t[i] for i in idx),n,r)
        memo[sig]=val
        return val
    def sub(l,t,idx):
        return term(tuple(l[i] for i in idx),tuple(t[i] for i in idx))
    def pair(l,t,p):
        return sub(l,t,p[0])*sub(l,t,p[1])
    rows=((0,1),(2,3))
    cols=((0,2),(1,3))
    parts=sorted(set(relabel(w) for w in product(range(4),repeat=4)))
    assert len(parts)==15
    delta=[[term(l,t)-pair(l,t,rows)-pair(l,t,cols)+1 for t in parts] for l in parts]
    assert all(delta[i][j]==delta[j][i] for i in range(15) for j in range(15))
    for i,line in enumerate(delta):
        assert 2*line[i]>sum(abs(x) for x in line)
    # Exact 2 by 2 test on label relations; the same test fails without the extra multiplier.
    d=np.array([[term(l,t)-1 for t in [(0,0),(0,1)]]
                             for l in [(0,0),(0,1)]],dtype=object)
    assert d[0,0]>0 and d[0,0]*d[1,1]>d[0,1]**2
    raw=np.array([[matching(l,t,n,r)-1 for t in [(0,0),(0,1)]]
                             for l in [(0,0),(0,1)]],dtype=object)
    assert raw[0,0]*raw[1,1]<raw[0,1]**2
    ct=0
    for l,t in product(parts,repeat=2):
        row=pair(l,t,rows)
        col=pair(l,t,cols)
        for L1,L2,B1,B2 in product((0,1),repeat=4):
            # Direct grouping by the four real table indices.
            cls={}
            for j,(sg,rho) in enumerate(product((0,1),repeat=2)):
                key=(sg*(1-B1),sg*(1-B2),rho*(1-L1),rho*(1-L2))
                cls.setdefault(key,[]).append(j)
            x=math.prod(sub(l,t,ids) for ids in cls.values())
            y=1+L1*L2*(row-1)+B1*B2*(col-1+L1*L2*(term(l,t)-row-col+1))
            assert x==y
            ct+=1
    print("EB15-19",factors,"partial injections,",ct,"address/pair identities,",
          len(delta),"positive fourth-moment rows and one failed uncorrected minor")


def cycles():
    ct=words=0
    for n,r,p in [(8,2,2),(12,3,2),(16,2,3),(48,6,3)]:
        s=F(1)+F(4*r,n)
        q=F(n-r,n-1)
        h=s*r
        main=h*h/p
        a=np.array([[h,0],[0,s*q]],dtype=object)
        j=np.array([[F(1,n),F(n-1,n)],[F(1,n),F(n-1,n)]],dtype=object)
        # Full cyclic summation over agreement words of the two u labels and both address paths.
        for k in range(3,10):
            z=F(0)
            for mask in product((0,1),repeat=k):
                kernel=np.eye(2,dtype=object)
                for i in range(k):
                    kernel=kernel@(a if mask[i-1]==mask[i]==1 else j)
                miss=k-sum(mask)
                tr=kernel.trace()
                if miss:
                    assert tr<=h**(k-miss)
                else:
                    assert tr==h**k*(1+(q/r)**k)
                z+=tr**2*F((p-1)**miss,p**k)
                words+=1
            assert main**k<=z<=main**k*(1+p/(h*h))**k*(1+(q/r)**k)**2
            ct+=1
    # Non-commuting top-root and thermal limits are kept separate even in finite tests.
    for u in range(1,8):
        spec=np.array([1.,.75,.5,.1,0.])*u
        for t in range(1,7):
            for k in range(1,8):
                x=(spec**(t*k)).sum()
                assert (spec**(t*(k+1))).sum()/x<=u**t*(1+1.e-12)
                assert x**(1/k)>=u**t*(1-1.e-12)
    print("EB20-24",words,"periodic u words,",ct,"partition bounds, 294 top-root squeezes")


def openings():
    ct=0
    for n,r in ((4,2),(6,2),(6,3),(8,4)):
        m=n//r
        trans=[]
        for l in combinations(range(n),m):
            for t in permutations(range(n),m):
                trans.append(dict(zip(l,t)))
        count=len(trans)
        state=Counter({tuple(range(n)):1})
        for k in range(1,8):
            ns=Counter()
            for a,j in state.items():
                for p in trans:
                    ns[tuple(sorted(p[c] for c in a if c in p))]+=j
                    ct+=1
            state=ns
            assert sum(state.values())==count**k
            den=F(r**k,n)
            for exp in (1,2):
                x=sum(v*(den*len(s))**exp for s,v in state.items())/(count**k)
                assert x==(1 if exp==1 else F(r**k,n)+F(n-1,n)*F(n-r,n-1)**k)
    mix=0
    for m in range(2,9):
        a=list(permutations(range(m),2))
        overlap=F(sum(bool(set(l)&set(t)) for l,t in product(a,repeat=2)),len(a)**2)
        for k in range(1,20):
            assert 1-(1-overlap)**(k+1)<=F(4*(k+1),m)
            mix+=1
    print("EB25-26",ct,"open-word transitions,",mix,"address collision bounds")


def masked_cells():
    # A proper t-slice, two endpoint walls, and all normal x-edges across the hole.
    # Verify no D or F slot is reused, and there is an unobserved H for every partly seen face.
    n=(4,4,3,3)
    vertices=list(product(*(range(w) for w in n)))
    total=checks=0
    for t,x in permutations(axes,2):
        yz=[j for j in axes if j not in (t,x)]
        def corner(s,i,j):
            for e,f in product((0,1),repeat=2):
                I=(i,move(s,j,n) if f else s)
                J=(j,move(s,i,n) if e else s)
                yield I,J
        for k in range(2,n[x]):
            seen=set()
            for s in vertices:
                if s[t]==0 and s[x]<=k:
                    seen.update((j,s) for j in yz)
                    if s[x]<k:
                        seen.add((x,s))
            slots=set()
            for i,s in seen:
                u=('D',s,i,(i,s))
                assert u not in slots
                slots.add(u)
            for s in vertices:
                for i,j in combinations(axes,2):
                    faces=list(corner(s,i,j))
                    if all(I in seen and J in seen for I,J in faces):
                        assert t not in (i,j) and s[t]==0
                        I,J=faces[0]
                        u=('F',s,i,j,I,J)
                        assert u not in slots
                        slots.add(u)
                    else:
                        assert any(I not in seen or J not in seen for I,J in faces)
                    total+=1
            for s in vertices:
                if s[x]<k:
                    assert 0<s[x]<k or 0<move(s,x,n)[x]<k
                    for i in axes:
                        if i!=x:
                            assert any(0<J[1][x]<k for _,J in corner(s,x,i))
                            checks+=1
    print("EB27-28, section 9",total,"slice faces,",checks,"gap masking tests")


def projected_tables():
    # One selected sign.  Three steps, two possible private addresses at each internal
    # vertex, N=R=2, p=1.  The opposite sign already owns a third, distinct address.
    # 2 + 4 + 2 independently and uniformly chosen one-pair tables, on the PUBLIC edge arrays.
    # This exact finite test only concerns EB29-32, not the N>=4R fourth moment.
    fields=((np.arange(4**8,dtype=np.uint32)[:,None]>>(2*np.arange(8)))&3)
    left=fields[:,:2,None]
    mid=fields[:,2:6].reshape(-1,2,2)
    right=fields[:,None,6:]
    paths=atoms=0
    pass_ref=pass_real=pass_false=positive=0.
    ig=0.
    for a,b in product((0,1),repeat=2):
        good=((left//2)==a)&((left%2)==(mid//2))&((mid%2)==(right//2))&((right%2)==b)
        y=16.*good
        f=y.mean(axis=(1,2),keepdims=True)
        l=y.mean(axis=2,keepdims=True)
        r=y.mean(axis=1,keepdims=True)
        q=np.divide(l*r,f,out=np.zeros_like(y),where=f>0)
        close(q.mean(axis=2,keepdims=True),l)
        close(q.mean(axis=1,keepdims=True),r)
        score=np.log(np.divide(y,q,out=np.ones_like(y),where=y>0))
        for v in (-1.,0.,.5,1.,4.):
            assert np.mean((score<=v)*y)<=math.exp(v)*np.mean(good*q)+1.e-12
        assert np.mean(abs(l-1))<=(2*2)**2/math.sqrt(2)
        pass_ref+=good.mean()/4
        pass_real+=np.mean(good*y)/4
        pass_false+=np.mean(good*q)/4
        positive+=np.mean((score>0)*y)/4
        ig+=np.mean(score*y)/4
        paths+=good.size
        atoms+=len(good)
    close(pass_ref,1./16)
    close(pass_real,1.)
    assert 0<pass_false<1 and ig>0 and positive>0
    # Independent check of the missing-address L1 estimate, including the exact product
    # of the two true marginals when several entries of the density are set to zero.
    tests=0
    rng=np.random.default_rng(8214)
    for _ in range(200):
        pi=rng.dirichlet(np.ones(3))[:,None,None]*rng.dirichlet(np.ones(4),3)[:,:,None]*(
            rng.dirichlet(np.ones(5),3)[:,None,:])
        p=pi*rng.uniform(.1,2,size=pi.shape)*(rng.uniform(size=pi.shape)>.2)
        p/=p.sum()
        f=p.sum(axis=(1,2),keepdims=True)
        l,r=p.sum(axis=2,keepdims=True),p.sum(axis=1,keepdims=True)
        q=np.divide(l*r,f,out=np.zeros_like(p),where=f>0)
        for cap,delta in product((.5,1.,2.,5.),(.005,.1,.3)):
            eps=max(np.maximum(0,l-cap*pi.sum(axis=2,keepdims=True)).sum(),
                    np.maximum(0,r-cap*pi.sum(axis=1,keepdims=True)).sum())
            # Worst possible event for each fixed linear coefficient.
            assert np.maximum(0,q-cap**2*pi/delta).sum()<=2*eps+delta+1.e-11
            tests+=1
    print("EB29-32",atoms,"public table samples,",paths,"address pairs,",
          tests,"envelope tests; (independent,true,conditional fake) =",
          (pass_ref,pass_real,pass_false))
    # Reveal the first internal address, retain just the first bond in the
    # comparison measure, and integrate the far endpoint. True densities below
    # are relative to the base of both private values and the complete public tables.
    first=left[:,0,0,None,None]
    tail=(first%2==mid[:,0,None,:]//2)&(mid[:,0,None,:]%2==right//2)
    entry=first//2==np.array([0,1])[None,:,None]
    ok=tail&entry
    y=8.*ok
    pi=np.broadcast_to(2.*entry,y.shape)
    close(y.mean(),1.)
    close(pi.mean(),1.)
    close(np.mean(pi*ok),1/4)
    f=y.mean(axis=(1,2),keepdims=True)
    l=y.mean(axis=2,keepdims=True)
    r=y.mean(axis=1,keepdims=True)
    q=np.divide(l*r,f,out=np.zeros_like(y),where=f>0)
    close(q.mean(),1.)
    # Both marginals in EB36 can be compared to the prefix law in L1.
    eps=max(np.abs(l-pi.mean(axis=2,keepdims=True)).mean(),
            np.abs(r-pi.mean(axis=1,keepdims=True)).mean())
    assert np.mean(np.maximum(0,q-2*pi))<=2*eps+.5
    count=0
    for L in range(2,13):
        # Logarithms are integer-valued in this schedule. No giant tables created.
        logp=L**3
        logR=L**4*(1+logp)
        logN=L**5*(1+logp+logR)
        logM=L**6*(1+logR+logN)
        for k in range(2,L**2+1):
            assert 4*k*(logN+logR)+4*(k+1)*logN<logM
            assert 2*k*logR+(k+1)*logp-logN < -L
            for j in range(1,k):
                assert (k+1)*logp-(k-j+1)*logR < -L
                count+=1
    print("EB34-36",ok.size,"one-turn reports,",count,"width/address limits")
    anchored=0
    for a in (0,1):
        # Same two private addresses, only the left endpoint letter becomes public.
        # Comparator retains the first test, so its second address is independent.
        good=((left//2)==a)&((left%2)==(mid//2))&((mid%2)==(right//2))
        y=8.*good
        pi=np.broadcast_to(2.*((left//2)==a),y.shape)
        close(pi.mean(),1.)
        close(y.mean(),1.)
        close(np.mean(pi*good),1/4)
        f=y.mean(axis=(1,2),keepdims=True)
        l=y.mean(axis=2,keepdims=True)
        r=y.mean(axis=1,keepdims=True)
        q=np.divide(l*r,f,out=np.zeros_like(y),where=f>0)
        close(q.mean(),1.)
        assert np.mean(q*good)<1.
        # Removing the first address here deletes just one prefix test.
        close(pi.mean(axis=1),np.broadcast_to(
            ((left//2)==a).sum(axis=1),pi.mean(axis=1).shape))
        anchored+=y.size
    print("EB36a",anchored,"public-anchor address pairs")


def wilson_turns(rng):
    def unit(n):
        x=rng.normal(size=(n,4))
        return x/np.linalg.norm(x,axis=1)[:,None]
    def twist(a,b,c,d):
        return np.array([[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]])
    def volume(r):
        theta=2*math.asin(min(1,r/2))
        return (theta-.5*math.sin(2*theta))/math.pi
    turns=caps=0
    # Positive Gram factors on the other faces.  No approximation of the 4D field.
    for n in (5,11,17,29):
        x=unit(n)
        z=unit(n)
        w=rng.uniform(.1,1.,size=n)
        mu=np.exp(2*(z@z.T-1))*np.outer(w,w)
        mu/=mu.sum()
        cost=1-x@x.T
        for beta in (1.,2.,4.,10.,30.,100.,400.,1500.):
            normal=(mu*np.exp(-beta*cost)).sum()
            for a in unit(50):
                m=twist(*a)
                close(m.T@m,np.eye(4))
                assert (mu*np.exp(beta*(x@m.T@x.T-1))).sum()<=normal+1.e-10
                turns+=1
            rho=beta**(-.5)
            for j in range(1,12):
                assert mu[2*cost<=(rho*j)**2].sum()<=(
                    np.sqrt(np.e)*normal*volume((j+1)*rho)/volume(rho)+1.e-10)
                caps+=1
    theta=np.pi*(np.arange(16384)+.5)/16384
    for a in (0.,1.,2.,4.,10.,100.,1.e3,1.e4,1.e5,1.e6):
        z=np.mean(2.*np.sin(theta)**2*np.exp(a*(np.cos(theta)-1)))
        assert .3 < z*(1.+a)**1.5 < 2.
    # Four conditional laws with the same trial, including all true denominators.
    atoms=0
    for _ in range(50):
        p=rng.uniform(.01,1.,(3,5,4,7))
        p/=p.sum()
        q=rng.uniform(.01,1.,(1,1,4,7))
        q/=q.sum(axis=3,keepdims=True)
        def part(y,axes):
            return y.sum(axis=axes,keepdims=True)
        def score(y):
            return np.log(y*part(y,(0,1))/(part(y,0)*part(y,1)))
        def odds_at(y):
            return np.log(y/part(y,3)/q)
        f=[odds_at(y) for y in (p,part(p,(0,1)),part(p,0),part(p,1))]
        delta=score(p)-score(part(p,3))
        close(delta,f[0]+f[1]-f[2]-f[3])
        for w in f:
            close((p*np.exp(-w)).sum(),1.)
        atoms+=p.size
    print("EB36b-d",turns,"SU(2) twists,",caps,"cap bounds,",atoms,
          "four-score identities")
    projections=shells=edges=0
    for _ in range(200):
        p=rng.exponential(size=(8,7))
        q=rng.exponential(size=(8,7))
        p/=p.sum()
        q/=q.sum()
        for z in (1.,1.1,1.5,2.,4.,7.):
            mask=p.sum(axis=1)>z*z*q.sum(axis=1)
            assert p[mask].sum()<=p[p>z*q].sum()+1/z+1.e-12
            projections+=1
    for dims in product(range(1,6),repeat=3):
        outer=set(product(*(range(-1,d+1) for d in dims)))
        inner=set(product(*(range(d) for d in dims)))
        shell=outer-inner
        def neighbors(v):
            for i,sign in product(range(3),(-1,1)):
                w=list(v)
                w[i]+=sign
                yield tuple(w)
        for group in (inner,shell):
            queue=[min(group)]
            reached=set(queue)
            for s in queue:
                for t in neighbors(s):
                    if t in group and t not in reached:
                        reached.add(t)
                        queue.append(t)
            assert reached==group
        for v in inner:
            for w in neighbors(v):
                assert w in outer
                edges+=1
        shells+=1
    print("EB36e",projections,"projected tails,",shells,"box and shell pairs,",
          edges,"internal edge incidences")


def retained_spectra(rng):
    def block(n):
        u=rng.uniform(.05,1.,(n,n))
        m=u@u.T
        return m/np.linalg.eigvalsh(m)[-1]
    def op(x):
        return np.linalg.svd(x,compute_uv=False)[0]
    tests=cases=0
    for i in range(25):
        a,b,c=block(4),block(6),block(5)
        c*=rng.uniform(.05,.85)
        y=np.zeros((15,15))
        y[:4,:4],y[4:10,4:10],y[10:,10:]=a,b,c
        x=np.zeros((15,2))
        x[:4,0]=np.abs(np.linalg.eigh(a)[1][:,-1])
        x[4:10,1]=np.abs(np.linalg.eigh(b)[1][:,-1])
        p=x@x.T
        v=np.linalg.svd(y[:10,:10],compute_uv=False)
        w=np.linalg.svd(c,compute_uv=False)
        for eps in (0.,1.e-6,.003,.02):
            s=y+eps*block(15)
            s/=op(s)
            mask=rng.uniform(size=(15,15))
            if i==0:
                mask[10:,10:]=1
            mask[:10,:]*=eps
            mask[:,:10]*=eps
            d=mask*s
            n=s-d
            h=np.zeros(15)
            h[:10]=1.
            hh=h[:,None]+h[None,:]
            cost_mark=(hh*d*s).sum()
            assert np.linalg.norm(d*(hh>0))**2<=cost_mark+1.e-12
            close((s*s*(2*mask-mask**2)).sum()+(n*n).sum(),(s*s).sum())
            if eps==0.:
                close(cost_mark,0.)
            for z in x.T:
                for m in (d,d.T):
                    assert np.linalg.norm(m@z)**2 <= z@d@z+np.linalg.norm(
                        m@z)*np.linalg.norm(s@z-z)+1.e-10
            cost=math.sqrt(op(p))*np.linalg.norm(d.T@x)
            assert op(d)**2<=op(d)*op(s-p)+cost+1.e-10
            vn=np.linalg.svd(n,compute_uv=False)
            vd=np.linalg.svd(d,compute_uv=False)
            vs=np.linalg.svd(s,compute_uv=False)
            for k in range(1,11):
                assert (vn**(2*k)+vd**(2*k)).sum()<=(vs**(2*k)).sum()+1.e-9
                if eps==0.:
                    assert np.min(vn[:10]-v)>=-1.e-10
                    assert (vd**(2*k)).sum()<=(w**(2*k)).sum()+1.e-10
                    assert (vn**(2*k)).sum()>=(v**(2*k)).sum()-1.e-10
                    assert op(d)<=w[0]+1.e-10
                    if i==0:
                        close(op(d),w[0])
                        close((vn**(2*k)).sum(),(v**(2*k)).sum())
                        close((vd**(2*k)).sum(),(w**(2*k)).sum())
                tests+=1
            cases+=1
    print("EB37-41b",cases,"dominated kernels and marked cuts,",tests,"trace powers")


def collinear():
    # Densities for all address projections, including the two outer observed runs.
    # The underlying public table arrays remain common to the two missing-address averages.
    count=slopes=hits=0
    for a,b,u,v,f in product(range(5),range(5),range(2,7),range(2,7),range(1,6)):
        total=a+u+f+v+b
        full=set(range(total+1))
        left=set(range(a+1,a+u))
        right=set(range(a+u+f+1,a+u+f+v))
        def segments(visible):
            word=[]
            prev=-2
            for x in sorted(visible):
                if x>prev+1:
                    word.append([x])
                else:
                    word[-1].append(x)
                prev=x
            return [tuple(t) for t in word if len(t)>=2]
        l=Counter(segments(full))
        l.update(segments(full-left-right))
        l.subtract(segments(full-left))
        l.subtract(segments(full-right))
        r=Counter({tuple(range(total+1)):1,tuple(range(a+u,a+u+f+1)):1,
                   tuple(range(a+u+f+1)):-1,tuple(range(a+u,total+1)):-1})
        assert l==r
        count+=1
        for c in range(total+3):
            rate=sum(k*max(0,len(t)-1-c) for t,k in l.items())
            assert rate==max(0,min(c-f,total-c,a+u,b+v))
            slopes+=1
            hits+=int(rate>0)
    # Direct exact missing-tag collision counts, with negative tags excluded separately.
    pairs=0
    for m in (3,4,5):
        for k in range(2,6):
            for missing in combinations(range(1,k),min(3,k-1)):
                masks=[]
                for zz in product(range(m-1),repeat=len(missing)):
                    z=[0]*(k+1)
                    for i,u in zip(missing,zz):
                        z[i]=u
                    masks.append({(i,z[i],z[i+1]) for i in range(k)
                                  if i in missing or i+1 in missing})
                freq=sum(int(bool(x&y)) for x,y in product(masks,repeat=2))
                assert F(freq,len(masks)**2)<=F(k,m-1)
                pairs+=len(masks)**2
    print("EB42-45",count,"four-marginal runs,",slopes,"slopes,",hits,
          "strictly positive,",pairs,"two-fill checks")


def main():
    assert __debug__
    odds()
    gaussian()
    finite_periodic(np.random.default_rng(2026214))
    incidence()
    moments()
    cycles()
    openings()
    masked_cells()
    projected_tables()
    wilson_turns(np.random.default_rng(36214))
    retained_spectra(np.random.default_rng(77214))
    collinear()
    if "--lean" in sys.argv:
        lean()


if __name__=="__main__":
    main()

