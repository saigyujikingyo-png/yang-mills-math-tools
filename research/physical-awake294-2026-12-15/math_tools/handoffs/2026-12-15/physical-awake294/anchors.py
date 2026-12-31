"""Finite exact checks for AnchorCheck294. Run with python3 -IB check.py."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random

def shift(v, j, step):
    return v[:j] + (v[j]+step,) + v[j+1:]

def unit(v, w):
    return tuple(y-x for x,y in zip(v,w))

def neighbors(v, b):
    for j in range(3):
        for step in [-1,1]:
            w=shift(v,j,step)
            if abs(w[j]) <= b:
                yield w

def orbit(v):
    return (v[0],) + tuple(sorted([abs(v[1]),abs(v[2])]))

def exact_potential(b):
    verts=list(product(range(-b,b+1),repeat=3))
    root=(0,0,0)
    src=F(1,(2*b+1)**2)
    reps=sorted({orbit(v) for v in verts} - {root})
    n=len(reps)
    index={v:i for i,v in enumerate(reps)}
    a=[[F(0)]*(n+1) for _ in reps]
    for v in reps:
        row=a[index[v]]
        for w in neighbors(v,b):
            row[index[v]]+=1
            if w != root:
                row[index[orbit(w)]]-=1
        if v[0]==b:
            row[-1]=-src
    for i in range(n):
        s=a[i][i]
        assert s
        for j in range(i,n+1):
            a[i][j]/=s
        for k in range(i+1,n):
            if a[k][i]:
                v=a[k][i]
                for j in range(i,n+1):
                    a[k][j]-=v*a[i][j]
    psi={root:F(0)}
    for i in range(n-1,-1,-1):
        psi[reps[i]]=a[i][-1]-sum(a[i][j]*psi[reps[j]] for j in range(i+1,n))
    res={v:psi[orbit(v)] for v in verts}
    for v in verts:
        assert sum(res[v]-res[w] for w in neighbors(v,b)) == int(v==root)-src*int(v[0]==b)
    return res

def split_flow(b):
    psi=exact_potential(b)
    root=(0,0,0)
    src=F(1,(2*b+1)**2)
    inflow=defaultdict(list)
    inflow[root].append([(root,),F(1)])
    paths=[]
    current={}
    local_bend=F(0)
    for v in sorted(psi,key=psi.get,reverse=True):
        cap={w:psi[v]-psi[w] for w in neighbors(v,b) if psi[v]>psi[w]}
        for w,t in cap.items():
            current[v,w]=t
        alive=inflow[v]
        observed=F(0)
        for exact in (True,False):
            for item in alive:
                route,t=item
                for w in cap:
                    if not t or not cap[w]:
                        continue
                    same=len(route)>1 and unit(route[-2],v)==unit(v,w)
                    if exact != same:
                        continue
                    u=min(t,cap[w])
                    cap[w]-=u
                    t-=u
                    inflow[w].append([route+(w,),u])
                    if len(route)>1 and not same:
                        observed+=u
                item[1]=t
        assert not any(cap.values())
        assert sum(t for _,t in alive)==src*int(v[0]==b)
        paths.extend((route,t) for route,t in alive if t)
        bend_bound=sum(abs(2*psi[v]-psi.get(shift(v,j,1),psi[v])
                           -psi.get(shift(v,j,-1),psi[v])) for j in range(3))
        assert observed<=bend_bound
        local_bend+=observed
    assert sum(t for _,t in paths)==1
    count=defaultdict(F)
    bends=F(0)
    energy=sum(t*t for t in current.values())
    union=F(0)
    for path,t in paths:
        assert len(path)-1<=5*b
        edges=list(zip(path,path[1:]))
        assert len(set(path))==len(path)
        assert sum(current[e] for e in edges)==psi[root]-psi[path[-1]]
        assert path[-1][0]==b
        for a,c in edges:
            assert abs(a[1])<=abs(c[1]) and abs(a[2])<=abs(c[2])
            count[a,c]+=t
        directions=[unit(a,c) for a,c in edges]
        moves=[v[0] for v in directions if v[0]]
        assert moves==sorted(moves)
        bends+=t*sum(x!=y for x,y in zip(directions,directions[1:]))
        union+=t*(psi[root]-psi[path[-1]])
    assert dict(count)==current and union==energy and bends==local_bend
    # Two noisy derivative indices have simultaneous hit probability p_ef.
    joint=defaultdict(F)
    for route,t in paths:
        edges=list(zip(route,route[1:]))
        for e,f in product(edges,repeat=2):
            joint[e,f]+=t
    sq=defaultdict(F)
    for (e,f),u in joint.items():
        assert 0<u<=min(current[e],current[f])
        sq[e]+=u*u
    for e in current:
        assert sq[e]<=5*b*current[e]**2
    print("flow",b,len(current),len(paths),len(joint),f"{float(energy):.9f}",f"{float(bends):.9f}")

def conj(a):
    return (a[0],-a[1],-a[2],-a[3])

def mul(a,b):
    w,x,y,z=a
    s,t,u,v=b
    return (w*s-x*t-y*u-z*v,w*t+x*s+y*v-z*u,w*u-x*v+y*s+z*t,w*v+x*u-y*t+z*s)

def scale(s,a):
    return tuple(s*x for x in a)

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def norm(a):
    return dot(a,a)

def rot(a,b):
    return mul(mul(a,b),conj(a))

def quat_checks():
    ran=Random(78163)
    group=[tuple(F(u,2) for u in v) for v in product([-1,1],repeat=4)]
    for j in range(4):
        for s in (-1,1):
            group.append(tuple(F(int(i==j)*s) for i in range(4)))
    rand=lambda:ran.choice(group)
    radius=lambda:F(ran.randrange(6),5)
    vector=lambda:scale(radius(),rand())
    zero=(F(0),)*4
    e1=(F(0),F(1),F(0),F(0))
    strict=0
    for _ in range(500):
        a,b=vector(),vector()
        x,y=rand(),rand()
        L=radius()
        w=L*radius()
        z=mul(mul(x,b),conj(y))
        D=L*(norm(a)+norm(b))/2-w*dot(a,z)
        assert D==w*norm(sub(a,z))/2+(L-w)*(norm(a)+norm(b))/2
        assert D>=L*norm(sub(a,z))/4
        p=radius()
        v=rot(x,e1)
        k=sub(scale(p/2,add(v,rot(y,e1))),scale(p,e1))
        f=vector()
        fe=scale(p,vector())
        E=add(mul(e1,fe),mul(k,f))
        lhs=norm(E)-norm(fe)
        diagonal=(norm(add(scale(p,e1),k))-p**2)*norm(f)
        err=2*dot(mul(e1,sub(fe,scale(p,f))),mul(k,f))
        assert lhs==diagonal+err and diagonal<=0
        strict+=int(diagonal<0)
        # The second derivative keeps its cross term even for nonunit frames.
        left=rot(vector(),e1)
        right=rot(vector(),e1)
        V=rand()
        d2=add(add(mul(mul(left,left),V),mul(V,mul(right,right))),
                  scale(-2,mul(mul(left,V),right)))
        aligned=mul(d2,conj(V))
        assert aligned[0]==-norm(sub(left,rot(V,right)))
        assert norm((0,)+aligned[1:])<=4*norm(sub(left,rot(V,right)))
        assert mul(a,zero)==zero
    assert strict>200
    print("quaternion identities",500,"strict diagonal",strict)

def frame_identity():
    # D=[-1,1]^3, phi is fixed by the center. Solve four orbits explicitly.
    u=F(1,1)/(6-F(8,6-2*F(3,6)))
    v=2*u/(6-2*F(3,6))
    w=v/2
    coeff=[F(1),u,v,w]
    ran=Random(617)
    def sample():
        return tuple(F(ran.choice([-1,1]),2) for _ in range(4))
    root=(0,0,0)
    box=list(product(range(-1,2),repeat=3))
    phi={x:coeff[sum(abs(z) for z in x)] for x in box}
    L={x:6*phi[x]-sum(phi[y] for y in neighbors(x,1)) for x in box}
    assert all(z==0 or x==root for x,z in L.items())
    for _ in range(32):
        e=(F(0),F(1),F(0),F(0))
        a={x:rot(scale(F(ran.randrange(5),4),sample()),e) for x in box}
        a[root]=e
        left=F(0)
        right=L[root]
        for x in box:
            linked=list(neighbors(x,1))
            left+=(6-len(linked))*norm(scale(phi[x],a[x]))
            for y in linked:
                if x<y:
                    A=rot(sample(),a[y])
                    left+=norm(sub(scale(phi[x],a[x]),scale(phi[y],A)))
                    right+=phi[x]*phi[y]*norm(sub(a[x],A))
        assert left==right
    print("nonunit F1",32,"capacity",L[root])

def line(v,w,j):
    assert all(v[k]==w[k] for k in range(4) if k!=j)
    for val in range(min(v[j],w[j]),max(v[j],w[j])):
        yield (j,v[:j]+(val,)+v[j+1:])

def stencil(edge):
    # Four-dimensional transverse cube with half-width one.
    j,v=edge
    for d in product([-1,0,1],repeat=3):
        y=tuple(s+t for s,t in zip(v,d[:j]+(0,)+d[j:]))
        yield (j,y)

def readset(edge):
    # All active keys plus the exact support of their conditional kernel.
    for j,y in stencil(edge):
        yield (j,y)
        for k in range(4):
            if k==j:
                continue
            for s in (-1,1):
                z=shift(y,k,s)
                yield (j,z)
                low=y if s==1 else z
                yield (k,low)
                yield (k,shift(low,j,1))

def stage_check():
    q=26
    choices=[0,8,16,24]
    cut=[5,13,21]
    paths=list(product(choices,choices,choices,choices,cut))
    def segments(g):
        y,z,Y,Z,c=g
        points=[(0,y,z,0),(c,y,z,0),(c,Y,z,0),(c,Y,Z,0),(q,Y,Z,0)]
        return tuple(tuple(line(a,b,j)) for a,b,j in zip(points,points[1:],(0,1,2,0)))
    table=[segments(g) for g in paths]
    unique={seg for row in table for seg in row}
    support={s:set.union(set(),*(set(readset(e)) for e in s)) for s in unique}
    activities={s:set.union(set(),*(set(stencil(e)) for e in s[4:-4])) for s in unique}
    unsafe={s:set.union(set(),*(set(stencil(e)) for e in s)) for s in unique}
    segmasks=defaultdict(int)
    for i,row in enumerate(table):
        for seg in row:
            segmasks[seg] |= 1<<i
    masks=defaultdict(int)
    active=set().union(*activities.values())
    for seg,mask in segmasks.items():
        for e in support[seg].intersection(active):
            masks[e] |= mask
    contacts={}
    for s,edges in activities.items():
        hits=0
        for e in edges:
            hits |= masks[e]
        contacts[s]=hits
    counts=[0]*4
    bad=0
    full=0
    for row,g in zip(table,paths):
        y,z,Y,Z,c=g
        for i,seg in enumerate(row):
            other=[support[s] for j,s in enumerate(row) if i!=j]
            assert all(activities[seg].isdisjoint(S) for S in other)
            bad+=int(any(not unsafe[seg].isdisjoint(S) for S in other))
            if not activities[seg]:
                continue
            contact=contacts[seg]
            possible=0
            for j,(a,b,A,B,k) in enumerate(paths):
                if i==0:
                    hit=y in (a,A) or z in (b,B)
                elif i==1:
                    hit=z in (b,B) or c==k
                elif i==2:
                    hit=Y in (a,A) or c==k
                else:
                    hit=Y in (a,A) or Z in (b,B)
                if hit:
                    possible |= 1<<j
            assert contact & ~possible==0
            counts[i]+=contact.bit_count()
            full+=len(paths)
    assert min(counts)>0 and bad>0 and sum(counts)<full
    print("P8",len(paths),"paths",full,"ordered comparisons",counts,"untrimmed conflicts",bad)

if __name__=="__main__":
    for b in (1,2,3,4):
        split_flow(b)
    quat_checks()
    frame_identity()
    stage_check()

