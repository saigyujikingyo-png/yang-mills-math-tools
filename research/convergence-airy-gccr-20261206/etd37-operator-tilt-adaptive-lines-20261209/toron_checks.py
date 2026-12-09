"""Exact central-twist flat background construction for every static 3D SU2 label."""
from itertools import product, combinations
import json
I=(1,0,0,0);i=(0,1,0,0);j=(0,0,1,0)

def mul(a,b):
    w,x,y,z=a;v,p,q,r=b
    return (w*v-x*p-y*q-z*r,w*p+x*v+y*r-z*q,w*q-x*r+y*v+z*p,w*r+x*q-y*p+z*v)
def inv(a):return(a[0],-a[1],-a[2],-a[3])
def sym(a,b):return (a[0]*b[1]+a[1]*b[0])%2
def rep(a):return mul(i if a[0] else I,j if a[1] else I)
pairs=list(combinations(range(3),2));checks=cases=trees=0
for bits in product(range(2),repeat=3):
    k=dict(zip(pairs,bits))
    k.update({(b,a):k[a,b] for a,b in pairs})
    if not any(bits): a=[(0,0)]*3
    else:
        u,v=next(p for p in pairs if k[p]);a=[None]*3;a[u]=(1,0);a[v]=(0,1)
        w=next(d for d in range(3) if d not in (u,v));a[w]=(k[v,w],k[u,w])
    assert all(sym(a[u],a[v])==k[u,v] for u,v in pairs)
    q=[rep(x) for x in a]+[I]
    for N in [(4,4,4,4),(3,5,4,6),(5,6,7,4)]:
        V=list(product(*(range(n) for n in N)))
        def step(x,d):y=list(x);y[d]=(y[d]+1)%N[d];return tuple(y)
        def U(x,d):return q[d] if x[d]==N[d]-1 else I
        for x in V:
            if any(x):
                d=max(d for d in range(4) if x[d]);y=list(x);y[d]-=1
                assert U(tuple(y),d)==I;trees+=1
            for d,e in combinations(range(4),2):
                W=mul(mul(mul(U(x,d),U(step(x,d),e)),inv(U(step(x,e),d))),inv(U(x,e)))
                sign=(-1)**(k.get((d,e),0)*int(x[d]==N[d]-1)*int(x[e]==N[e]-1))
                assert W==(sign,0,0,0);checks+=1
        cases+=1
print(json.dumps({'status':'PASS','static_labels':8,'geometries':cases,'exact_plaquettes':checks,'tree_edges':trees},indent=2))
