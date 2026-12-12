"""Cross-checks using real sphere monomials and sparse elimination over a field."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product, permutations
from math import factorial, prod
from fractions import Fraction as F
from walks import E, REF, V, kernel, signmask, geometry, degrees


def quaternion_mul(x,y):
    a,b,c,d=x
    s,t,u,v=y
    return (a*s-b*t-c*u-d*v,a*t+b*s+c*v-d*u,a*u-b*v+c*s+d*t,a*v+b*u-c*t+d*s)


def adj(x):
    return (x[0],-x[1],-x[2],-x[3])


def matrix(x):
    a,b,c,d=x
    return ((a+b*1j,-c-d*1j),(c-d*1j,a-b*1j))


def sphere(exps):
    if any(j%2 for j in exps):
        return F(0)
    return F(prod(prod(range(1,j,2)) for j in exps),prod(range(4,sum(exps)+3,2)))


def polynomial_product(p,q):
    result=Counter()
    for i,a in p.items():
        for j,b in q.items():
            result[tuple(u+v for u,v in zip(i,j))]+=a*b
    return {k:v for k,v in result.items() if v}


def direct(x,y,labels):
    # x, y are twice unit quaternions.  Scale chi_n by 4^n.
    one={(0,)*8:1}
    P=one
    basis=[tuple(int(i==j) for i in range(4)) for j in range(4)]
    for u,v,n in zip(x,y,labels):
        L={}
        for s,t in product(basis,repeat=2):
            val=2*quaternion_mul(quaternion_mul(adj(s),u),quaternion_mul(t,adj(v)))[0]
            if val:
                L[s+t]=val
        P0,P1={},one
        for _ in range(n):
            nxt=Counter(polynomial_product(L,P1))
            nxt.subtract({i:16*a for i,a in P0.items()})
            P0,P1=P1,{i:a for i,a in nxt.items() if a}
        P=polynomial_product(P,P1)
    return sum(a*sphere(ex[:4])*sphere(ex[4:]) for ex,a in P.items())


def pairings(indices,edges):
    if not indices:
        yield ()
        return
    a=indices[0]
    for k,b in enumerate(indices[1:],1):
        if edges[a]!=edges[b]:
            for rem in pairings(indices[1:k]+indices[k+1:],edges):
                yield ((a,b),)+rem


def assignments(pairs):
    for bits in product((0,1),repeat=len(pairs)):
        s=[0]*(2*len(pairs))
        for i,(a,b) in enumerate(pairs):
            s[a]=bits[i]
            s[b]=1-bits[i]
        yield s,(-1)**sum(bits)


def fundamental(edge_values,p,r,perm,edges):
    mats=list(map(matrix,edge_values))
    # Gaussian integer entries are exactly representable in these small tests.
    a=sum(u*v*prod(mats[e][i[perm[k]]][j[k]] for k,e in enumerate(edges))
          for i,u in assignments(p) for j,v in assignments(r))
    assert a.imag==0 and a.real==int(a.real) and abs(a)<2**20
    return int(a.real)


def loops(edge_values,p,r,edges):
    ps={a:b for i,j in p for a,b in ((i,j),(j,i))}
    rs={a:b for i,j in r for a,b in ((i,j),(j,i))}
    unseen=set(range(len(edges)))
    result=1
    while unseen:
        k=min(unseen)
        z=(1,0,0,0)
        while k in unseen:
            unseen.remove(k)
            z=quaternion_mul(z,edge_values[edges[k]])
            k=rs[k]
            unseen.remove(k)
            z=quaternion_mul(z,adj(edge_values[edges[k]]))
            k=ps[k]
        result*=2*z[0]
    return result


def mixed_entries():
    # Check (255) with arbitrary orientations by integration of z,w monomials.
    def link(a,b):
        if a[0]!=b[0]:
            return int(a[1:]==b[1:])
        return (b[1]-a[1])*(b[2]-a[2])
    entries=list(product((0,1),repeat=3))
    for m in (1,2,3,4):
        plans=list(pairings(tuple(range(2*m)),list(range(2*m))))
        for row in combinations_with_replacement(entries,2*m):
            # s=((z,-wbar),(w,zbar)), and the first bit marks conjugation.
            counts=Counter((i^j,c^j) for c,i,j in row)
            sign=(-1)**sum(i==0 and j==1 for c,i,j in row)
            true=sign*factorial(counts[0,0])*factorial(counts[1,0])
            if any(counts[k,0]!=counts[k,1] for k in range(2)):
                true=0
            paired=sum(prod(link(row[i],row[j]) for i,j in plan) for plan in plans)
            assert paired==true


def theta():
    examples=[((2,0,0,0),)*3,
              ((2,0,0,0),(1,1,1,1),(0,2,0,0)),
              ((1,1,1,1),(1,1,-1,1),(1,-1,1,1))]
    strict=False
    for labels in ((1,1,0),(2,1,1),(2,2,2),(3,2,1)):
        n=sum(labels)
        edges=[d for d,m in enumerate(labels) for _ in range(m)]
        groups=[list(permutations(k for k,d in enumerate(edges) if d==j)) for j in range(3)]
        perms=[sum(parts,()) for parts in product(*groups)]
        pairs=list(pairings(tuple(range(n)),edges))
        grams=Counter()
        for p,r in product(pairs,repeat=2):
            vals=[[fundamental(x,p,r,u,edges) for u in perms] for x in examples]
            for i,j in product(range(len(examples)),repeat=2):
                av=F(sum(vals[i])*sum(vals[j]),len(perms)**2)
                common=F(sum(x*y for x,y in zip(vals[i],vals[j])),len(perms))
                same=vals[i][0]*vals[j][0]
                grams[i,j,'projection']+=av
                grams[i,j,'common']+=common
                grams[i,j,'identity']+=same
                if i==j:
                    assert av<=common and same==loops(examples[i],p,r,edges)**2
                    strict=strict or av<common
        for i,j in product(range(len(examples)),repeat=2):
            assert grams[i,j,'common']==grams[i,j,'identity']
            expected=direct(examples[i],examples[j],labels)
            assert grams[i,j,'projection']==expected*factorial(1+n//2)**2
    assert strict


def cycles():
    near=[[] for _ in V]
    for e,(i,j,d) in enumerate(E):
        near[i].append((j,e))
        near[j].append((i,e))
    loops4=set()
    for i in range(len(V)):
        for j,a in near[i]:
            for k,b in near[j]:
                for l,c in near[k]:
                    for m,d in near[l]:
                        if m==i and len({i,j,k,l})==4:
                            loops4.add(frozenset((a,b,c,d)))
    assert len(loops4)==240
    assert max(len(a&b) for a,b in combinations(loops4,2))==1
    adj=geometry()
    faces=[v for v in loops4 if all(f in adj[e] for e,f in combinations(v,2))]
    assert len(faces)==192
    assert all(any(f not in adj[e] for e in a-b for f in b-a) for a,b in combinations(faces,2))
    for nu in range(8):
        signs=signmask(nu)
        short,m=degrees(nu)
        assert short[4]==sum(4*prod(signs[e] for e in c) for c in loops4)
        for e in REF:
            assert m[e][4]==sum(4*prod(signs[k] for k in c) for c in loops4 if e in c)


def reduction(a,p):
    return a.numerator*pow(a.denominator,-1,p)%p


def directed(t,nu,prime=1000003):
    # No signed-vertex reduction.  Sparse elimination on all 384 oriented arcs.
    arcs=[(x,y,s) for (i,j,d),s in zip(E,signmask(nu)) for x,y in ((i,j),(j,i))]
    u=reduction(t,prime)
    N=len(arcs)
    rows=[{i:1} for i in range(N)]
    for i,(x,y,s) in enumerate(arcs):
        rows[i].update({j:-u*w%prime for j,(z,a,w) in enumerate(arcs) if y==z and x!=a})
        if i<6:
            rows[i][N+i]=1
    det=1
    for i,r in enumerate(rows):
        det=det*r[i]%prime
        k=pow(r[i],-1,prime)
        r.pop(i)
        r={j:(v*k)%prime for j,v in r.items() if v}
        rows[i]=r
        for j in range(i+1,N):
            d=rows[j].pop(i,0)
            if d:
                row=rows[j]
                for col,a in r.items():
                    row[col]=(row.get(col,0)-a*d)%prime
    G=[[0]*6 for _ in arcs]
    for i in reversed(range(N)):
        for j,a in rows[i].items():
            if j<N:
                for r in range(6):
                    G[i][r]-=a*G[j][r]
            else:
                G[i][j-N]+=a
        G[i]=[k%prime for k in G[i]]
    z,d1,d2=kernel(t,nu)
    assert det**2*reduction(z,prime)%prime==1
    L=[2*(G[2*i][2*i]+G[2*i+1][2*i+1]-2) for i in REF]
    triple=0
    for i in REF:
        # Single-edge rank-two determinant, read from the directly inverted arcs.
        x,y=2*i,2*i+1
        a=G[x][x]+G[y][y]-2
        d=(G[x][x]-1)*(G[y][y]-1)-G[x][y]*G[y][x]
        assert (2*(3*a*a-2*d)-det**2*reduction(d2[i,i],prime))%prime==0
        triple+=64*(4*a**3-6*a*d)
        assert (L[i]-det**2*reduction(d1[i],prime))%prime==0
        for j in range(len(E)):
            if i==j:
                continue
            val=L[i]*L[j%3]+2*sum(G[e][f]*G[e^1][f^1]*arcs[e][2]*arcs[f][2]
                for e in (2*j,2*j+1) for f in (2*i,2*i+1))
            assert (val-det**2*reduction(d2[i,j],prime))%prime==0


    from matching import triples
    assert (triple-det**2*reduction(triples(t)[nu],prime))%prime==0


if __name__=='__main__':
    mixed_entries()
    theta()
    cycles()
    for nu in range(8):
        directed(F(7,41),nu)
    print('theta diagrams, torus geometry and sparse 384-arc inverses passed')
