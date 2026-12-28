"""Finite, offline checks for CTZ. No Wilson sampling or continuum inference."""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations, permutations
from math import prod
from pathlib import Path
import os
import random
import re
import subprocess
import sys

def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Centers248\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Centers248\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 56
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



def compose(a, b):
    return tuple(a[x] for x in b)


def fixed(a):
    return sum(i == j for i,j in enumerate(a))


def orbits():
    """Two generators suffice to exercise the orbit, stabilizer and weight formulas."""
    seen = moved = hidden = 0
    for r in range(1,7):
        identity = tuple(range(r))
        inv = [p for p in permutations(identity) if compose(p,p)==identity]
        comm = {p:{q for q in inv if compose(p,q)==compose(q,p)} for p in inv}
        for a in inv:
            for b in comm[a]:
                H = [identity, a, b, compose(a,b)]
                o = [frozenset(g[i] for g in H) for i in identity]
                for s in comm[a] & comm[b]:
                    seen += 1
                    marked = [i for i in identity if s[i] not in o[i]]
                    in_motion = set(o[i] for i in marked)
                    hidden += int(any(s[i] != i and i not in marked for i in identity))
                    moved += bool(marked)
                    n = len(in_motion)//2
                    assert all(o[s[i]]==frozenset(s[j] for j in o[i]) for i in identity)
                    signed = [0 if s[i] in o[i] else
                              1 if min(o[i])<min(o[s[i]]) else -1 for i in identity]
                    assert all(signed[i]==signed[g[i]]==-signed[s[i]]
                               for g in H for i in identity)
                    assert sum(x*x for x in signed)==len(marked)
                    assert 8*n == sum(fixed(g)-fixed(compose(s,g)) for g in H)
                    assert len(in_motion)==2*n and 2*n<=len(marked)<=8*n
                    # Two internal states. Ground and other thermal weights 1 and 1/3.
                    # First H generator and reflection flip the internal coordinate.
                    shifts = [0,1,0,1]
                    heat8 = sum((3+(-1)**f)*fixed(g) -
                                (3-(-1)**f)*fixed(compose(s,g)) for g,f in zip(H,shifts))
                    assert 24*n <= heat8 <= 24*n+8*r
                    assert marked == [i for i in identity if max(
                        (3-(-1)**f)*(g[s[i]]==i) for g,f in zip(H,shifts))==0]
    assert hidden and moved
    return seen,moved,hidden


def quaternion_group():
    # Numerators of unit quaternions with denominator 2.
    T = tuple(tuple(j*(i==k) for i in range(4))
              for k in range(4) for j in (-2,2)) + tuple(product((-1,1), repeat=4))
    def mul(a,b):
        r,x,y,z=a
        s,u,v,w=b
        q=(r*s-x*u-y*v-z*w, r*u+x*s+y*w-z*v,
           r*v+y*s+z*u-x*w, r*w+z*s+x*v-y*u)
        assert all(t%2==0 for t in q)
        return tuple(t//2 for t in q)
    def op(a):
        return (a[0],-a[1],-a[2],-a[3])
    def neg(a):
        return tuple(-x for x in a)
    def probe(a,b,c):
        x,y,z=a[1:]
        u,v,w=b[1:]
        l,m,n=c[1:]
        return a[0]*(u*l+v*m+w*n)*(x*(v*n-w*m)+y*(w*l-u*n)+z*(u*m-v*l))
    G={(a,b):mul(a,b) for a,b in product(T,repeat=2)}
    assert set(G.values()) == set(T)
    w={a:2**(a[0]+2) for a in T}  # Wilson at beta=2 log 2, up to a common factor.
    lam=F(sum(w[a]*(a[0]**2-1) for a in T),3*sum(w.values()))
    assert 0 < lam < 1
    P={(a,b,c):probe(a,b,c) for a,b,c in product(T,repeat=3)}
    nonzero = count = 0
    assert F(sum(x*x for x in P.values()),64**2*24**3)==F(5,2304)
    for (a,b,c),v in P.items():
        assert v==2*a[0]*(G[b,op(c)][0]-G[b,c][0])*(G[G[a,c],b][0]-G[G[a,b],c][0])
        assert v==-P[op(a),b,c]==P[a,op(b),c]==P[a,b,op(c)]
        assert v==P[neg(a),b,c]==P[a,neg(b),c]==P[a,b,neg(c)]
        nonzero += v!=0
        for i in range(3):
            row = [(a,b,c)[:i]+(G[(a,b,c)[i],g],)+(a,b,c)[i+1:] for g in T]
            assert F(sum(w[g]*P[t] for g,t in zip(T,row)),sum(w.values()))==v*lam
            count += 1
    assert nonzero
    return len(P),nonzero,count,lam


def cycles(parts):
    c=0
    out=[]
    for j in parts:
        out.append(tuple(range(c,c+j)))
        c+=j
    return out


def rotate(cycles):
    p=list(range(10))
    for group in cycles:
        for i,j in zip(group,group[1:]+group[:1]):
            p[i]=j
    return tuple(p)


def parity(p):
    return sum(a>b for a,b in combinations(p,2))%2


def partitions(n, minimum=1):
    if not n:
        yield ()
    for j in range(minimum,n+1):
        for rest in partitions(n-j,j):
            yield (j,)+rest


def alternating():
    types=0
    for part in partitions(10):
        cs=cycles(part)
        p=rotate(cs)
        if parity(p): continue
        r=tuple(t for c in cs for t in c[::-1])
        if parity(r):
            even=[c for c in cs if len(c)%2==0]
            if even:
                z=rotate(even[:1])
            else:
                u,v=next((a,b) for a,b in combinations(cs,2) if len(a)==len(b))
                z=rotate([pair for pair in zip(u,v)])
            assert parity(z) and compose(p,z)==compose(z,p)
            r=compose(r,z)
        assert not parity(r)
        assert compose(compose(p,r),p)==r
        types+=1
    cs=cycles((3,3,3,1))
    g=[rotate(cs),rotate(cs[2:3]),rotate(cs[1:2])]
    assert all(compose(a,b)==compose(b,a) for a,b in combinations(g,2))
    # y and z individually specify two 3-point supports, also when inverted.
    found=Counter()
    for h in product(*(list(permutations(c)) for c in cs)):
        p=sum(h,())
        code=[]
        for a in g:
            b=compose(p,a)
            if compose(a,p)==b: code.append(1)
            elif compose(a,b)==p: code.append(-1)
            else: break
        if len(code)==3:
            found[tuple(code),parity(p)]+=1
    assert found=={((1,1,1),0):27,((-1,-1,-1),1):27}
    return types,6**3,dict(found)


def z2_mesh(nt,ny,nz,closed):
    """Nullity of cellular coboundary on edges. Pinned t boundaries for an arm."""
    axes=(nt if closed else nt+1,ny,nz)
    vertices=list(product(*(range(n) for n in axes)))
    def nxt(v,i):
        return v[:i]+((v[i]+1)%axes[i],)+v[i+1:]
    def pinned(v):
        return not closed and v[0] in {0,nt}
    edges={}
    for v in vertices:
        for i in range(3):
            if not closed and ((i==0 and v[0]==nt) or (i and pinned(v))): continue
            edges[v,i]=1<<len(edges)
    rows=[]
    for v in vertices:
        for i,j in combinations(range(3),2):
            if not closed and i==0 and v[0]==nt: continue
            rows.append(edges.get((v,i),0)^edges.get((nxt(v,i),j),0)^
                        edges.get((nxt(v,j),i),0)^edges.get((v,j),0))
    def rank(rows):
        span={}
        for m in rows:
            while m:
                h=m.bit_length()
                if h not in span:
                    span[h]=m
                    break
                m^=span[h]
        return len(span)
    gauge=[sum(b for (v,i),b in edges.items() if v==u or nxt(v,i)==u)
           for u in vertices if not pinned(u)]
    cuts=[sum(b for (v,i),b in edges.items() if i==j and v[j]==0)
          for j in range(3 if closed else 1)]
    assert all((b&m).bit_count()%2==0 for m in rows for b in gauge+cuts)
    n=len(edges)-rank(rows)
    assert rank(gauge+cuts)==n and n-rank(gauge)==len(cuts)
    return len(rows)


def graph_checks():
    # All subgraphs of a complete graph on five vertices, with and without an anchor.
    pairs=list(combinations(range(5),2))
    tested=0
    for mask in range(2**len(pairs)):
        full={p for j,p in enumerate(pairs) if mask>>j & 1}
        for pin in (set(),{0},{0,1},{0,1,2}):
            def conv(v):
                return -1 if v in pin else v
            edges=[(conv(a),conv(b)) for a,b in full if {a,b}-pin]
            vertices=set(sum(edges,()))
            parts={v:{v} for v in vertices}
            b=0
            for u,v in edges:
                if parts[u]==parts[v]:
                    b+=1
                else:
                    merged=parts[u]|parts[v]
                    for w in merged:
                        parts[w]=merged
            remaining=set(range(len(edges)))
            def incid():
                where={}
                for i in remaining:
                    for v in edges[i]:
                        where.setdefault(v,[]).append(i)
                return where
            while True:
                where=incid()
                leaves={lst[0] for u,lst in where.items() if u!=-1 and len(lst)==1}
                if not leaves: break
                remaining-=leaves
            special={v for v,lst in where.items() if len(lst)!=2 or v==-1}
            chains=0
            while remaining:
                i=min(remaining)
                u,v=edges[i]
                for start in (u,v):
                    cur=start
                    while cur not in special:
                        nxt=[j for j in where[cur] if j in remaining and j!=i]
                        if not nxt: break
                        j=nxt[0]
                        remaining.remove(j)
                        cur=sum(edges[j])-cur
                remaining.remove(i)
                chains+=1
            assert chains<=3*b
            tested+=1
    # Cofacial conflict graph, 4-dimensional periodic lattice.
    shape=(3,4,3,4)
    def step(v,d):
        return v[:d]+((v[d]+1)%shape[d],)+v[d+1:]
    adj={}
    for v in product(*(range(d) for d in shape)):
        for i,j in combinations(range(4),2):
            face={(v,i),(v,j),(step(v,i),j),(step(v,j),i)}
            for e in face:
                adj.setdefault(e,set()).update(face-{e})
    assert all(len(adj[e])==18 for e in adj)
    rng=random.Random(248)
    for _ in range(512):
        items=set(rng.sample(list(adj),rng.randint(1,len(adj))))
        n=len(items)
        selected=[]
        while items:
            edge=items.pop()
            assert not set(selected)&adj[edge]
            selected.append(edge)
            items-=adj[edge]
        assert 19*len(selected)>=n
    return tested,len(adj)


def twins():
    """All skew {-1,0,1} tables of sizes 2--5 with zero diagonal."""
    count=0
    tight=0
    for n in range(2,6):
        ij=list(combinations(range(n),2))
        for signs in product((-1,0,1),repeat=len(ij)):
            row=[[0]*n for _ in range(n)]
            for (i,j),f in zip(ij,signs):
                row[i][j]=f
                row[j][i]=-f
            edge=[]
            for i,j in ij:
                if row[i][j] and all(row[i][k]==row[j][k] for k in range(n) if k not in (i,j)):
                    edge.append((i,j) if row[i][j]>0 else (j,i))
            assert len({i for i,j in edge})==len(edge)
            assert all(row[i].count(1)==1+row[j].count(1) for i,j in edge)
            assert len(edge)<=n-1
            tight+=len(edge)==n-1
            if set(signs)=={1}: assert len(edge)==n-1
            count+=1
    return count,tight


def codes():
    """Finite arm tables with a tunable identity part and unequal class sizes."""
    checked=0
    for n in range(2,8):
        for weights in ([1]*n, list(range(1,n+1))):
            p=[F(v,sum(weights)) for v in weights]
            for m in range(1,4):
                for flat in range(1,n+1):
                    # s is the sign of the difference of class labels.
                    def s(i,j):
                        x=(i//flat)-(j//flat)
                        return int(x>0)-int(x<0)
                    ids=list(range(n))
                    d=sum(p[i]*p[j] for i,j in product(ids,repeat=2) if s(i,j))
                    coll=0
                    for refs in product(ids,repeat=m):
                        mass=Counter()
                        for i in ids:
                            mass[tuple(s(i,j) for j in refs)]+=p[i]
                        coll+=prod(p[j] for j in refs)*sum(v*v for v in mass.values())
                    assert coll <= 1-d+F(2,m+2)
                    for q in (2,3,5,11):
                        assert coll+(1-coll)/q <= 1-(1-F(1,q))*(d-F(2,m+2))
                    for rho in (F(0),F(1,2),F(8,9),F(999,1000)):
                        # Singular spectrum of rho I + (1-rho) Pi is 1, rho,...,rho.
                        joints=[(i,j,p[i]*(rho*(i==j)+(1-rho)*p[j]))
                                for i,j in product(ids,repeat=2)]
                        err=sum(a*b for i,j,a in joints for k,l,b in joints if s(i,k)!=s(j,l))
                        for delta in (F(1,100),F(1,3),F(3,4)):
                            rank=n if rho>1-delta else 1
                            assert F(1,rank)<=coll+2*m*err/delta
                            checked+=1
    return checked


def estimates():
    # The signed test on two disconnected copies plus a fixed component.
    cases=0
    for t in (F(1,3),F(3,5),F(4,5)):
        rs=[]
        for x,y,z in product([F(-1),F(-1,2),F(0),F(1,2),F(1)],repeat=3):
            f=[(x,y),(-y,-x),(z,-z)]
            m=sum(F((a+b)**2,4) for a,b in f)/3
            q=sum(F(a*a+b*b,2) for a,b in f)/3
            for u in (t,F(0),t/2):
                cross=m+u*(q-m)
                rs.append((cross-t*q)/(1-t))
                cases+=1
        assert max(rs)==F(2,3)
    gains=0
    for i,j,h,l in product(range(5),repeat=4):
        x,y,a,b=map(lambda t:F(t,4),(i,j,h,l))
        for m in range(max(0,i+h-4),1+min(i,h)):
            for n in range(max(0,j+l-4),1+min(j,l)):
                assert F(m+n,4)-(a+b)/2 <= min(x,y)+abs(a-b)/2
                assert min(x,y)**2<=x*y
                gains+=1
    # A rank-one approximation is tested by swapping the second endpoint.
    swap=0
    for w in product(range(1,5),repeat=4):
        p=[F(a,sum(w)) for a in w]
        tv=F(0)
        for i,j,k,l in product((0,1),repeat=4):
            z=p[2*i+j]*p[2*k+l]
            zswap=p[2*i+l]*p[2*k+j]
            tv+=z*max(0,1-zswap/z)
        q=p[0]+p[1]
        rowerror=min(q,1-q)
        assert rowerror<=p[1]+p[2]+tv
        swap+=1
    return cases,gains,swap


def polar():
    """Finite arm kernels. H/2 is orthogonal, so all checks can use integer matrices."""
    indices=range(4)
    ij=list(product(indices,repeat=2))
    def tr(a):
        return tuple(zip(*a))
    def mul(a,b):
        bt=tr(b)
        return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in bt) for r in a)
    def inner(a,b):
        return sum(a[i][j]*b[i][j] for i,j in ij)
    def norm2(a):
        return inner(a,a)
    def diff(a,b):
        return tuple(tuple(a[i][j]-b[i][j] for j in indices) for i in indices)
    def matrix(f):
        return tuple(tuple(f(i,j) for j in indices) for i in indices)
    def basis(turn):
        signs=(1,1,1,1) if not turn else (1,-1,1,1)
        h=matrix(lambda i,j: signs[i]*(-1)**((i&j).bit_count()))
        assert mul(h,tr(h))==matrix(lambda i,j: 4*(i==j))
        jh=matrix(lambda i,j: h[i][j^1]*(-1)**(j+turn*(j//2)))
        return h,jh
    def spectral(m,n,w):
        return mul(matrix(lambda i,j:m[i][j]*w[j]),tr(n))
    tables=[]
    phases=0
    for t,w in product(range(2),((1,1,1,1),(1,1,3,3),(2,2,5,5))):
        h,jh=basis(t)
        p=spectral(h,h,w)
        f=spectral(h,jh,w)
        assert f==matrix(lambda i,j:-f[j][i])
        assert p==tr(p) and mul(p,p)==mul(tr(f),f)
        assert mul(f,p)==mul(p,f)
        # Schur square of P+iF, evaluated using real integer pairs.
        real=matrix(lambda i,j:p[i][j]**2-f[i][j]**2)
        imag=matrix(lambda i,j:2*p[i][j]*f[i][j])
        def schur(x,y):
            return sum(real[i][j]*(x[i]*x[j]+y[i]*y[j])
                       +imag[i][j]*(y[i]*x[j]-x[i]*y[j]) for i,j in ij)
        witness=[h[i][2]*jh[i][2] for i in indices]
        assert schur(witness,[0]*4)>=(8*max(w))**2
        upper=4*sum(abs(real[i][j]) for i,j in ij)
        for v in product(((1,0),(-1,0),(0,1),(0,-1)),repeat=4):
            assert 0<=schur(*zip(*v))<=upper
            phases+=1
        tables.append((h,jh,w,p,f))
    count=0
    for turn,a,b in product(range(16),tables,tables):
        h,jh,w,p,f=a
        g,jg,u,q,r=b
        k=matrix(lambda i,j: 2+(3*i+j+i*j+turn*(i+1))%11)
        kf=matrix(lambda i,j: k[i][j]//(1+(turn+i+2*j)%3))
        x=mul(mul(tr(h),k),g)
        y=mul(mul(tr(jh),k),jg)
        xf=mul(mul(tr(h),kf),g)
        def test(a,b,c):
            return inner(a,mul(mul(c,b),tr(k)))
        delta=test(p,q,k)-test(f,r,k)
        assert 2*delta==sum(w[i]*u[j]*(x[i][j]-y[i][j])**2 for i,j in ij)
        gain=test(p,q,kf)-test(f,r,kf)
        assert gain==sum(w[i]*u[j]*xf[i][j]*(x[i][j]-y[i][j]) for i,j in ij)
        both=inner(p,mul(mul(kf,q),tr(kf)))
        assert gain**2<=2*delta*both
        count+=1
    fourth=0
    for entries in product((-1,0,1),repeat=6):
        d=dict(zip(combinations(indices,2),entries))
        f=matrix(lambda i,j:d.get((i,j),0)-d.get((j,i),0))
        l=matrix(lambda i,j:abs(f[i][j])+f[i][j])
        a,b=mul(l,tr(l)),mul(tr(l),l)
        assert 2*norm2(a)==2*norm2(mul(l,l))+norm2(diff(a,b))
        assert norm2(mul(f,tr(f)))<=norm2(a)
        fourth+=1
    return count,fourth,phases


def replicas():
    """Endpoint tables with private central signs, two exterior fields and a return tilt."""
    cases=0
    for n in range(1,5):
        configs=list(product((0,1),repeat=n))
        label={x:(2*x[0]-1 if n==1 else x[0]-x[-1]) for x in configs}
        raw={}
        tilted={}
        kernels={}
        for y in range(2):
            for i,a,b,s,t in product(range(n),range(2),range(2),range(2),range(2)):
                k=1+(5+i+3*y)*(a==b)
                weight=lambda s,t: k*(1+2*(s==t))
                assert weight(s,t)==weight(1-s,1-t)
                assert weight(s,t)+weight(s,1-t)==4*k
                kernels[y,i,a,b]=2*k
            # The endpoint weights need not factor over the holes.
            edge={x:1+(2+y)*sum(a==b for a,b in zip(x,x[1:])) for x in configs}
            for x,z in product(configs,repeat=2):
                raw[y,x,z]=edge[x]*edge[z]*prod(kernels[y,i,a,b]
                    for i,(a,b) in enumerate(zip(x,z)))
                tilted[y,x,z]=raw[y,x,z]*(2+y+3*(x[0]==z[-1])+x[-1]+z[0])
        total=sum(raw.values())
        other=sum(tilted.values())
        ratio={j:F(raw[j]*other,tilted[j]*total) for j in raw}
        tv=sum(abs(F(raw[j],total)-F(tilted[j],other)) for j in raw)/2
        tv2=F(0)
        for y in range(2):
            m=sum(v for (c,_,_),v in raw.items() if c==y)
            p=sum(v for (c,_,_),v in tilted.items() if c==y)
            bar=F(m*other,p*total)
            e=sum(raw[y,x,z] for x,z in product(configs,repeat=2) if label[x]!=label[z])
            active=sum(raw[y,x,z] for x,z in product(configs,repeat=2) if label[x])
            assert sum(raw[y,x,z]*label[x] for x,z in product(configs,repeat=2))==0
            distinct=0
            escape=0
            diff=0
            for x,z,u,v in product(configs,repeat=4):
                a=raw[y,x,z]*raw[y,u,v]
                b=raw[y,x,v]*raw[y,u,z]
                c=tilted[y,x,z]*tilted[y,u,v]
                # The likelihood of a conditional square divides by one exterior density.
                assert F(a,total*m)*bar==F(c,other*p)*ratio[y,x,z]*ratio[y,u,v]
                diff+=abs(a*other*p-c*total*m)
                num=den=1
                high=False
                for i in range(n):
                    g=kernels[y,i,x[i],z[i]]*kernels[y,i,u[i],v[i]]
                    l=kernels[y,i,x[i],v[i]]*kernels[y,i,u[i],z[i]]
                    num*=g
                    den*=l
                    high|=g>2*l
                assert a*den==b*num
                if high:
                    escape+=a
                else:
                    assert a<=2**n*b
                if label[x]!=label[u]:
                    distinct+=a
                    if label[x]==label[z] and label[u]==label[v]:
                        assert label[x]!=label[v] and label[u]!=label[z]
                cases+=1
            assert 2*distinct>=active*m
            assert distinct<=escape+2*(1+2**n)*e*m
            tv2+=F(diff,2*other*p*total*m)
        assert tv2*(1+tv)<=tv*(3-tv)
    return cases


if __name__ == "__main__":
    assert sys.flags.optimize==0
    print("H and R actions, moved orbits, center or other internal swaps:",orbits())
    print("2T triples, nonzero, convolutions, adjoint ratio:",quaternion_group())
    print("A10 types, candidate maps, normalizer:",alternating())
    print("Cellular rows:",sum(z2_mesh(n,y,z,c) for n,y,z,c in
                               product((2,3,5),(2,4),(2,3),(True,False))))
    print("Anchored graphs, cofacial lattice bonds:",graph_checks())
    print("Oriented tables, saturated bounds:",twins())
    print("Arm spectral comparisons:",codes())
    print("Penalties, prediction tests, swaps:",estimates())
    print("Conditional endpoint quadruples:",replicas())
    print("Polar comparisons, skew fourth powers, Schur phases:",polar())
    if "--lean" in sys.argv:
        lean()

