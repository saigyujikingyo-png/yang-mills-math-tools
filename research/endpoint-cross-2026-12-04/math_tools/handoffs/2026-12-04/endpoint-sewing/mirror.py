"""Check rooted clover signs and integer reflection support without sampling assumptions."""
from fractions import Fraction as Q
from itertools import product
from random import Random

def times(a,b):
    w,x,y,z=a
    h,i,j,k=b
    return (w*h-x*i-y*j-z*k,w*i+x*h+y*k-z*j,w*j-x*k+y*h+z*i,w*k+x*j-y*i+z*h)

def inv(g):
    return (g[0],-g[1],-g[2],-g[3])

def shift(x,axis,offset,L):
    y=list(x)
    y[axis]=(y[axis]+offset)%L
    return tuple(y)

def clover(link,x,i,j,L):
    vectors=[]
    for a,b in ((i+1,j+1),(j+1,-i-1),(-i-1,-j-1),(-j-1,i+1)):
        g=(1,0,0,0)
        y=x
        for step in (a,b,-a,-b):
            ax=abs(step)-1
            z=shift(y,ax,1 if step>0 else -1,L)
            g=times(g,link(y,ax) if step>0 else inv(link(z,ax)))
            y=z
        assert y==x
        vectors.append(g[1:])
    return tuple(sum(v[c] for v in vectors)*Q(1,4) for c in range(3))

def obs(link,x,L):
    def dot(i,j,k,l):
        return sum(a*b for a,b in zip(clover(link,x,i,j,L),clover(link,x,k,l,L)))
    return dot(1,3,2,3),dot(0,1,2,3)+dot(0,2,3,1)+dot(0,3,1,2)

def verify():
    rng=Random(45127)
    options=[tuple(Q(s,2) for s in signs) for signs in product((-1,1),repeat=4)]
    for L in (4,6,8):
        for r in range(2,L,2):
            near={(i%L) for i in (-1,0,1)}
            half={(i%L) for i in range(r//2-L//2,r//2+1)}
            assert near<=half
        field={(x,j):rng.choice(options) for x in product(range(L),repeat=4) for j in range(4)}
        def link(x,j):
            return field[x,j]
        for x in [(0,0,0,0),(1,0,2,1)]:
            shear,charge=obs(link,x,L)
            for i in range(4):
                def reflect(y):
                    a=list(y)
                    a[i]=(2*x[i]-a[i])%L
                    return tuple(a)
                def reflected(y,j):
                    z=reflect(y)
                    return link(z,j) if j!=i else inv(link(shift(z,j,-1,L),j))
                assert obs(reflected,x,L)==((-1 if i in (1,2) else 1)*shear,-charge)
    print('site-reflection supports and rooted clover signs checked on 4, 6, 8')

if __name__=='__main__':
    verify()

