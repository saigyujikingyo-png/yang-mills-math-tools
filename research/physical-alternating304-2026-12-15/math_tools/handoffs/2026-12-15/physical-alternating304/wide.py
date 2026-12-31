"""Finite audits of the planar and mixed-axis formula. Integer comparisons."""
from functools import lru_cache
from itertools import product
from fractions import Fraction as F
import runpy
from pathlib import Path
from math import comb

m = runpy.run_path(str(Path(__file__).with_name("moments.py")))
r,g,d = m["build"](52)
two=m["two"]
n=len(g)
h = m["reduce"](r,[two(i) for i in range(n+1)])
eps = sum(h[i]*two(i) for i in range(n+1))//2+1
assert 10**6*eps<d

@lru_cache(None)
def segment(i,j):
    return m['reduce'](g,[two(a,i,j) for a in range(n)])

@lru_cache(None)
def kernel(q):
    a,b,c,e=sorted(map(abs,q))
    v=segment(a,b)
    return sum(v[j]*two(j,c,e) for j in range(n))

def flow(i,a):
    # longitudinal edge at 0 and at a e_i, return horizontal line.
    real=lambda x,t: tuple([x]+[t if h==i else 0 for h in range(1,4)])
    w=[(0,real(0,0),-1),(0,real(0,a),1)]
    for t in range(min(0,a),max(0,a)):
        sign=1 if a>0 else -1
        w.extend([(i,real(0,t),sign),(i,real(1,t),-sign)])
    return w

@lru_cache(None)
def entry(i,a,j,b,l):
    return sum(s*t*kernel(tuple([u[0]-v[0]-l]+[x-y for x,y in zip(u[1:],v[1:])]))
               for di,u,s in flow(i,a) for dj,v,t in flow(j,b) if di==dj)

def face(l,j):
    return 4*kernel((l,j,0,0))-sum(kernel((l+s,j+t,0,0))
                                  for s,t in ((1,0),(-1,0),(0,1),(0,-1)))

def det(u,v,l):
    i,h,k=u
    j,x,y=v
    def pair(a,b):
        return entry(i,a,j,b,l)
    return pair(-h,-x)*pair(k,y)-pair(k,-x)*pair(-h,y)

a0=(1,1,1)
def direct():
    cnt=0
    for a,b,l in product((-3,-2,-1,1,2,3),(-3,-2,-1,1,2,3),range(7)):
        c=sum(face(l,j-k) for j in range(min(0,a),max(0,a))
              for k in range(min(0,b),max(0,b)))
        assert entry(1,a,1,b,l)==(c if a*b>0 else -c)
        cnt+=1
    print("link vs plaquette",cnt)
    grid=list(product(range(1,4),repeat=3))
    nz=0
    for u,v,l in product(grid,grid,range(1,6)):
        a=det(u,v,l)
        b=det(u,u,l)
        c=det(v,v,l)
        assert b>0 and c>0
        # The finite polynomial need not have reflection positivity.
        assert a*a<=b*c
        if u[0]!=v[0]:
            if u[1:]==(1,1) or v[1:]==(1,1):
                assert a==0
            nz+=int(a!=0)
    assert nz>0
    print("mixed Fourier bounds",len(grid)**2*5,"nonzero mixed axis",nz)
    for x,y in product(range(1,100), repeat=2):
        if x*y==1:
            continue
        assert 8*x*y+8*x+8*y-33>=7*(x*y-1)
    return grid

def tables(grid):
    # Exhaust length three, and sample length eleven on three axes.
    from random import Random
    rand=Random(304)
    cost=F(8306379,10**9)
    def apply(row):
        l=len(row)
        U=sum(h*k-1 for (_,h,k),s in row)
        D=sum(x[1:]==y[1:]==(1,1) and (x[0]!=y[0] or a==b)
              for (x,a),(y,b) in zip(row,row[1:]))
        if not D+U:
            return
        score=sum(a*b*value(x,y,abs(i-j)) for i,(x,a) in enumerate(row)
                  for j,(y,b) in enumerate(row))
        want=sum((-1)**(i-j if i>=j else j-i)*value(a0,a0,abs(i-j))
                 for i in range(l) for j in range(l))
        # Relative to the segment lengths, each entry has error <= eps.
        tol=5*eps*d*((U+l)**2+l*l)
        assert F(score-want-tol,d*d)>F(7*U,144)+D*cost
    for x in grid:
        for y,z,s,t in product(grid,grid,(-1,1),(-1,1)):
            apply(((x,1),(y,s),(z,t)))
    for _ in range(1500):
        apply([(rand.choice(grid),rand.choice((-1,1))) for _ in range(11)])
    print("width, orientation and sign schedules",len(grid)**3*4+1500)

value=lru_cache(None)(det)
if __name__=="__main__":
    tables(direct())
