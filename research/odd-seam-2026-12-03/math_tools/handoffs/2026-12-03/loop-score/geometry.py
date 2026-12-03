"""Local exact checks. The cyclic pair across the chosen root has a different Hessian."""
from fractions import Fraction as Q
from itertools import permutations,product
from collections import Counter
from functools import reduce
from pathlib import Path
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'cut-arm-average'))
from radial import mul, inv, dot
one=(Q(1),Q(0),Q(0),Q(0))
axes=[tuple(Q(int(i==j)) for i in range(4)) for j in (1,2,3)]
units=[tuple(Q(i,3) for i in z) for z in [(2,1,0,-2),(1,-2,-2,0),(0,1,2,2),(2,-2,1,0)]]
def step(x,v,L):
    return tuple((n+(1 if v>0 else -1)*(i==abs(v)-1))%L[i] for i,n in enumerate(x))
def walk(x,ds,L):
    edges=[]
    for i in ds:
        y=step(x,i,L)
        edges.append((x if i>0 else y,abs(i)))
        x=y
    return edges
def check_geometry():
    totals=Counter()
    for L in ((4,4,4,4),(4,6,8,10)):
        for perm in permutations(range(1,5)):
            for signs in product((-1,1),repeat=3):
                i,j,k=[a*b for a,b in zip(perm,signs)]
                for ds in [(i,j,-i,-j),(j,k,-j,-i,-k,i)]:
                    edges=walk((0,)*4,ds,L)
                    assert len(set(edges))==len(edges)
                    inc={}
                    for h,(x,v) in enumerate(edges):
                        for l in range(1,5):
                            if v==l:continue
                            for sign in (1,-1):
                                face=frozenset(walk(x,(v,l*sign,-v,-l*sign),L))
                                inc.setdefault(face,[]).append(h)
                    multi=sorted(tuple(z) for z in inc.values() if len(z)>1)
                    if len(ds)==4:assert multi==[(0,1,2,3)] and len(inc)==21
                    else:
                        assert multi==[(0,1,2),(0,5),(2,3),(3,4,5)] and len(inc)==30
                    totals[len(ds)]+=1
    return dict(totals)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(a,x):return tuple(a*b for b in x)
def w(z):return reduce(mul,z,one)
def jet(z,d,dd):
    y=w(z);a=scale(0,y);b=a
    for i in range(len(z)):
        t=z[:];t[i]=d[i]
        a=add(a,w(t));t[i]=dd[i];b=add(b,w(t))
        for j in range(i):
            t=z[:];t[i]=d[i];t[j]=d[j]
            b=add(b,scale(2,w(t)))
    return y,a,b
def tests():
    different=0;count=0
    for m in [4,6]:
        for r in range(16):
            z=[units[(r+2*i+i*i+r//(1+i))%4] for i in range(m)]
            p=Q(3,4)
            a=10*p/(60*p+4);b=Q(1,2)-2*a
            weights=[Q(1,4)]*4 if m==4 else [a,b,a,a,b,a]
            assert sum(weights)==1
            for axis in axes:
                x=one;d=[];dd=[]
                for v,t in zip(z,weights):
                    d.append(scale(t,mul(mul(mul(inv(x),axis),x),v)))
                    dd.append(scale(-t*t,v));x=mul(x,v)
                y,u,h=jet(z,d,dd)
                assert u==mul(axis,y) and h==scale(-1,y)
                if m==6:
                    for i,j in [(0,3),(2,4),(3,6)]:
                        v,du,ddu=jet(z[i:j],d[i:j],dd[i:j])
                        assert ddu==scale(-sum(weights[i:j])**2,v)
                    v,du,ddu=jet([z[-1],z[0]],[d[-1],d[0]],[dd[-1],dd[0]])
                    assert dot(ddu,ddu)<=(2*a)**4
                    different+=int(ddu!=scale(-(2*a)**2,v))
                count+=1
    assert different
    return dict(geometries=check_geometry(),transport_jets=count,cyclic_pair_failures_if_collapsed=different)
if __name__=='__main__':print(json.dumps(tests(),indent=2))
