"""Derivative in the original edge variable, including inverse reads with a suffix."""
from fractions import Fraction as F
from itertools import product

E = ((1,0,0),(0,1,0),(0,0,1))
ZERO = (0,0,0)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def cross(a,b):
    x,y,z=a
    p,q,r=b
    return (y*r-z*q,z*p-x*r,x*q-y*p)


def rotate(a,j):
    # Ad((1+i+j+k)/2) cyclically permutes three coordinates.
    i=(-j)%3
    return a[i:]+a[:i]


def original_derivative(point,direction,short,m):
    """Compute sum_b (d_b Ad(T_point)) e_b by forward differentiation.
    All short edges carry q=(1+i+j+k)/2. Other axes carry the identity.
    """
    def project(z,d):
        return (d,*[v%m if i==short else v for i,v in enumerate(z)])
    tag = project(point,direction)
    here = [0]*4
    edges=[]
    for d,t in enumerate(point):
        inc = 1 if t>0 else -1
        for _ in range(abs(t)):
            if inc<0:
                here[d]-=1
            edges.append((inc if d==short else 0,
                          inc if project(here,d)==tag else 0))
            if inc>0:
                here[d]+=1
    assert tuple(here)==point
    reads = sum(abs(v) for _,v in edges)
    if not reads:
        return ZERO,0
    div=ZERO
    for e in E:
        # Eval product from right to left on e, with a common variable for
        # every occurrence of tag, including the inverse occurrences.
        v,dv=e,ZERO
        for j,hit in reversed(edges):
            if hit<0:
                c=cross(v,e)
                dv=add(dv,add(c,c))
            v=rotate(v,j)
            dv=rotate(dv,j)
            if hit>0:
                c=cross(e,v)
                dv=add(dv,add(c,c))
        div=add(div,dv)
    assert max(map(abs,div))<=6*reads
    return div,reads


def check():
    # The y^{-1} step ceases to be terminal after a full spectator circuit.
    assert original_derivative((0,-1,2,0),1,2,2)==((2,2,2),1)
    assert original_derivative((0,-1,0,0),1,2,2)==(ZERO,1)
    assert original_derivative((0,3,0,0),1,1,2)==((-2,-2,-2),1)
    assert original_derivative((0,7,0,0),1,1,2)[1]==3
    cases=nonzero=0
    for m,short in product((2,3,5,7),(1,2,3)):
        mass = {t:0 for t in (1,2,4,8)}
        for point in product(range(-5,6), repeat=4):
            r=1+max(map(abs,point))
            t=1<<(r.bit_length()-1)
            for d in (0,1):
                cases+=1
                D,k=original_derivative(point,d,short,m)
                if k:
                    assert all(point[j] % m == 0 if j==short else point[j]==0
                               for j in (2,3))
                    assert k <= (1+abs(point[d])//m if d==short else 1)
                if D!=ZERO:
                    nonzero+=1
                    assert r>m
                    mass[t]+=max(map(abs,D))
        for t,s in mass.items():
            assert m*s<=1000*t**3
    print('derivative cases',cases,'nonzero',nonzero)


def time_average():
    tests=0
    for m,t in product((2,3,7,13),(1,2,4,8,16,32,64,128,256)):
        # Positive untruncated upper envelope for a lifted horizontal sum.
        B=0
        for x in range(0,2*t+1):
            B+=(1+(1+F(t,m))/(1+x)**2)*(2 if x else 1)
        assert B<=16*t
        tests+=1
    assert 1+(1+F(256,2))>100
    print('time averages',tests)


if __name__=='__main__':
    check()
    time_average()
