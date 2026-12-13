"""Exact incidence, Hodge, angular frame and noncommutative Q8 cylinder tests."""
from itertools import product, combinations
from collections import Counter,defaultdict
from math import comb
import json

AX=range(4)
PAIRS=tuple(combinations(AX,2))

def step(x,i,d=1):
    y=list(x)
    y[i]+=d
    return tuple(y)

def inside(x,R):
    return all(0<t<R for t in x)

class Box:
    def __init__(self,R):
        self.R=R
        self.v=list(product(range(R+1),repeat=4))
        self.ov=sorted(self.v,key=sum)
        self.root=self.v[0]
        self.interior=set(x for x in self.v if inside(x,R))
        self.parent={}
        for x in self.ov[1:]:
            i=max(i for i in AX if x[i])
            self.parent[x]=(step(x,i,-1),i)
        self.e=[(x,i) for x in self.v for i in AX if x[i]<R]
        self.active=set((x,i) for x,i in self.e
                        if x in self.interior or step(x,i) in self.interior)
        self.f={(x,i,j):[(1,(x,i)),(1,(step(x,i),j)),
                        (-1,(step(x,j),i)),(-1,(x,j))]
                for x in self.v for i,j in PAIRS if max(x[i],x[j])<R}

def hodge(b):
    D=defaultdict(Counter)
    occ=defaultdict(list)
    slices=[0]*4
    for edge in sorted(b.active):
        x,i=edge
        if x in b.interior:
            occ[x].append((-1,edge))
        if step(x,i) in b.interior:
            occ[step(x,i)].append((1,edge))
        slices[i]+=1
    assert slices==[b.R*(b.R-1)**3]*4
    for row in list(occ.values())+list(b.f.values()):
        for a,u in row:
            for c,v in row:
                if u in b.active and v in b.active:
                    D[u][v]+=a*c
    for edge in sorted(b.active):
        x,i=edge
        model=Counter()
        for j in AX:
            for sign in (-1,1):
                y=step(x,j,sign)
                if (y,i) in b.active:
                    model[y,i]-=1
                if j!=i or (y,i) in b.active:
                    model[edge]+=1
        assert D[edge]==model
    nc=0
    for x in b.v:
        for dims in combinations(AX,3):
            if max(x[i] for i in dims)>=b.R:
                continue
            e=Counter()
            for j,i in enumerate(dims):
                a,c=sorted(set(dims)-{i})
                for y,t in ((x,-1),(step(x,i),1)):
                    for sign,edge in b.f[y,a,c]:
                        e[edge]+=(-1)**j*sign*t
            assert all(v==0 for v in e.values())
            nc+=1
    return [len(b.v),len(b.active),len(b.f),nc]

# Elements are +/-1, +/-2, +/-3, +/-4 i.e. 1,i,j,k and their negatives.
def mul(u,v):
    table=((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    return (1 if u*v>0 else -1)*table[abs(u)-1][abs(v)-1]

def inverse(u):
    return u if abs(u)==1 else -u

def conjugate(g,x):
    return mul(mul(g,x),inverse(g))

def values(k):
    return (1,-1,2,-2,3,-3,4,-4)[k%8]

def frames(b,u):
    G={b.root:1}
    for v in b.ov[1:]:
        e=b.parent[v]
        G[v]=mul(G[e[0]],u[e])
    return G

def shift(b,u,z):
    G=frames(b,u)
    return {e:mul(conjugate(inverse(G[e[0]]),z.get(e,1)),a) for e,a in u.items()}

def recover(b,v,z):
    G={b.root:1}
    u={}
    def solve(e):
        delta=conjugate(inverse(G[e[0]]),z.get(e,1))
        u[e]=mul(inverse(delta),v[e])
    for x in b.ov[1:]:
        e=b.parent[x]
        solve(e)
        G[x]=mul(G[e[0]],u[e])
    for e in b.e:
        if e not in u:
            solve(e)
    return u

def holonomy(row,u):
    a=1
    for s,e in row:
        a=mul(a,(u[e] if s>0 else inverse(u[e])))
    return a

def check_box(b):
    n=0
    for k in range(6):
        z={e:values(i*i+(k+1)*i+3*k) for i,e in enumerate(sorted(b.active))}
        u={e:values(i**3+i//3+5*k) for i,e in enumerate(b.e)}
        v=shift(b,u,z)
        assert recover(b,v,z)==u
        G=frames(b,u)
        for e in b.e:
            x,i=e
            y=step(x,i)
            a=mul(mul(G[x],u[e]),inverse(G[y]))
            c=mul(mul(G[x],v[e]),inverse(G[y]))
            assert c==mul(z.get(e,1),a)
            if e not in b.active:
                assert u[e]==v[e]
            if e==b.parent[y]:
                assert a==1
        H={x:values(j*j+k) for j,x in enumerate(b.v)}
        w={e:mul(mul(H[e[0]],u[e]),inverse(H[step(*e)])) for e in b.e}
        for (x,i,j),row in b.f.items():
            assert holonomy(row,w)==conjugate(H[x],holonomy(row,u))
            n+=1
    return n

def main():
    if not __debug__:
        raise RuntimeError("run with assertions")
    rows=[]
    for R in range(2,7):
        b=Box(R)
        rows.append(dict(R=R,hodge=hodge(b),frame_tests=check_box(b)))
    print(json.dumps(rows,indent=2))

if __name__=="__main__":
    main()
