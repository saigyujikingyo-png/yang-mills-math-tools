"""Rational checks for common-layer moments and the 18-loop budgets."""
from fractions import Fraction as F
from functools import lru_cache
import itertools
from budget import bessel

bessel_bounds=lru_cache(None)(bessel)


@lru_cache(None)
def ratio(n,b):
    assert n>=1
    a,d=bessel_bounds(n,b)
    c,e=bessel_bounds(1,b)
    return a/e,d/c


def m(k,b):
    a,d=bessel_bounds(k+2,b)
    c,e=bessel_bounds(k+1,b)
    return k/b+a/e,k/b+d/c


def mag(k,b):
    a,d=m(k,b)
    qlo=1-3*(d-k/b)/b+k*(k-1)/b**2
    qhi=1-3*(a-k/b)/b+k*(k-1)/b**2
    return (qlo+5*a*a)/6,(qhi+5*d*d)/6


def prove_alpha(b,slope,alpha):
    r,rhi=m(0,b)
    v0,vhi=mag(0,b)
    N=16
    tail=F(0)
    for k in range(1,N):
        w=(k+1)**2*ratio(k+1,b)[1]*ratio(k+1,5*b)[1]**4
        # Round to a common denominator only after the expression is positive.
        w*=max(0,mag(k,b)[1]-v0-slope*(m(k,b)[0]-rhi))
        tail+=(w*10**24).__ceil__()*F(1,10**24)
    # For k>=N, mu_k<=k/b+1<=k, expression bounded by 2 k^2.
    e=2*N**2*(N+1)**2*ratio(N+1,b)[1]*ratio(N+1,5*b)[1]**4
    rt=F((N+2)**2,N**2)*(b/(2*(N+2)))*(5*b/(2*(N+2)))**4
    assert b>=2 and b<3 and rt<1
    tail+=e/(1-rt)
    # (p^2 - alpha*(a*p+c)) has a strictly positive minimum over all p.
    a=slope+1/(2*b)
    c=vhi-slope*r+tail
    assert 4*(-c)>alpha*a*a, (float(-4*c/a**2),float(alpha))
    assert tail<F('.020780' if b<F(5,2) else '.018098')
    print('slope, character tail, minimum, alpha',float(slope),float(tail),float(-4*c/a**2),float(alpha))


def density_tail(b,k,power):
    # First term outside the finite sum is indexed by dimension N.
    b=6*b
    N=22
    coeff=power*k
    z=F(0)
    for n in range(2,N):
        val=ratio(n,b)[1]
        y=(val*10**24).__ceil__()*F(1,10**24)
        z+=n*n*y**coeff
    s=F((N+1)**2,N*N)*(b/(2*(N+1)))**coeff
    assert s<1
    val=ratio(N,b)[1]
    return z+N*N*val**coeff/(1-s)


def thresholds():
    for b,l,a in [(F('2.299188'),F('1.5717'),F('.5979')),(F('2.510363'),F('1.6620'),F('.6307'))]:
        prove_alpha(b,l,a)
        assert 3*a**7/2>F('.0409')
        assert a**5/2>F('.033')
        k=48
        eps=density_tail(b,k,1)
        price=density_tail(b,k,2)
        vmax=ratio(2,6*b)[1]**(2*k)
        # At most six cycles averaged over 18 rows.
        low=36*(1-eps)/(1+eps)*(a**13-vmax)
        i=int(b>F(5,2))
        assert 3*a**7/2>F(['.04097','.05954'][i])
        assert eps<F(['.017876','.028612'][i])
        assert low>F(['.04265','.08320'][i])
        assert 18*price<F(['.001438','.003680'][i])
        print('beta, three m=3, sup, average m<=6 total, joint total',
              *map(float,(b,3*a**7/2,eps,low,18*price)))


# x,y,z coordinates. Every directed edge here uses its positive base point.
def head(e):
    i,*x=e
    x[i]=(x[i]+1)%12
    return tuple(x)


def cross(e,t):
    i,*x=e
    x[t]=(x[t]+1)%12
    return (i,*x)


def cycle(y,z):
    order=[(0,0),(1,0),(1,1),(1,2),(1,3),(0,3),(0,2),(0,1)]
    linklist=[]
    x=0
    for j,(a,b) in enumerate(order):
        for _ in range(11-j%2):
            linklist.append((0,x,y+a,z+b))
            x=(x+1)%12
        c,d=order[(j+1)%8]
        assert abs(c-a)+abs(d-b)==1
        linklist.append((1 if a!=c else 2,x,y+min(a,c),z+min(b,d)))
    assert x==0 and len(linklist)==92
    private=set()
    for x in range(12):
        rails=[e for e in linklist if e[0]==0 and e[1]==x]
        assert len(rails)==7
        chosen=max(([e for e in rails if (e[2]+e[3])%2==p] for p in (0,1)),key=len)
        assert len(chosen)==4
        private.update(chosen)
    assert len(private)==48
    cut=linklist.index(min(private))
    # The final thermal letter is itself one of the 48 independent raw edges.
    return linklist[cut+1:]+linklist[:cut+1],private


def turns(z,p):
    # Two 72-cycles partition each xy torus.  Every pair of rails on
    # one cycle is at least two rows apart.
    edges=[]
    for y in range(p,12,2):
        x=(y-1)%12
        for _ in range(10):
            x=(x-1)%12
            edges.append((0,x,y,z))
        assert x==(y+1)%12
        edges.extend([(1,x,y,z),(1,x,(y+1)%12,z)])
    private={e for e in edges if e[0]==0}
    assert len(private)==60 and len(edges)==72
    cut=edges.index(min(private))
    return edges[cut+1:]+edges[:cut+1],private


def geometry(old=True):
    vertices=list(itertools.product(range(12),repeat=3))
    parent={v:v for v in vertices}
    def root(v):
        while parent[v]!=v:
            parent[v]=parent[parent[v]]
            v=parent[v]
        return v
    tree=set()
    adj={v:[] for v in vertices}
    def add(e):
        u=e[1:];v=head(e)
        a,b=root(u),root(v)
        if a==b:return False
        parent[a]=b
        tree.add(e)
        adj[u].append((v,e));adj[v].append((u,e))
        return True
    tubes=[]
    plan=([cycle(y,z) for y in range(0,12,2) for z in range(0,12,4)]
          if old else [turns(z,p) for z in range(12) for p in (0,1)])
    used=set()
    for edges,priv in plan:
        loop=set(x for e in edges for x in (e[1:],head(e)))
        assert len(loop)==len(edges) and loop.isdisjoint(used)
        used.update(loop)
        for e in edges[:-1]:
            assert add(e)
        assert not add(edges[-1])
        tubes.append((edges,priv))
    if not old:assert len(used)==1728
    all_edges=[(i,*v) for v in vertices for i in range(3)]
    for e in all_edges:
        add(e)
    assert len(tree)==1727
    # In the contracted tree, enter each tube from the parent side.
    paths={(0,0,0):[]}
    queue=[(0,0,0)]
    for x in queue:
        for y,e in adj[x]:
            if y not in paths:
                paths[y]=paths[x]+[e];queue.append(y)
    assert len(paths)==1728
    faces=[]
    for x in vertices:
        for i,j in itertools.combinations(range(3),2):
            e=(i,*x);f=(j,*x)
            faces.append({e,f,cross(e,j),cross(f,i)})
    touched=set()
    for edges,priv in sorted(tubes,key=lambda pair:min(len(paths[e[1:]]) for e in pair[0])):
        z=edges[-1]
        walk=paths[z[1:]]+[z]+paths[head(z)][::-1]
        assert priv.isdisjoint(touched) and all(walk.count(e)==1 for e in priv)
        assert set(edges)=={e for e in walk if walk.count(e)==1}
        assert all(len(face & priv)<=1 for face in faces)
        assert z not in tree and z in priv
        touched.update(walk)
    left=3*12**3-len(tree)-len(tubes)
    assert left==(3439 if old else 3433)
    print('prefix',len(tubes),'private',len(priv),'tree',len(tree),'faces',len(faces),'remaining',left)


if __name__=='__main__':
    geometry()
    geometry(False)
    thresholds()
