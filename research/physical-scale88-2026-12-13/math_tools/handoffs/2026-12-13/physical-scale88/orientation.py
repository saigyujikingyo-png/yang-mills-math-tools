"""A 3D Z/2 Wilson check with an unshifted spectator, in integer units."""
from itertools import product
from math import comb
import numpy as np


def partition(t,x,y,shift):
    # A plaquette of weight (2,1) has transform (3/2,1/2). Paired surfaces
    # are flat dual signs mod the 3 cycle signs. Set one dual spin to +1.
    def site(i,j,k):
        a,i=divmod(i,t)
        b,j=divmod(j-a*shift,x)
        c,k=divmod(k,y)
        return (i*x+j)*y+k, (a&1)+2*(b&1)+4*(c&1)

    sites=t*x*y
    assert 0<sites<=18
    path=[]
    for i,j,k in product(range(t),range(x),range(y)):
        root=site(i,j,k)[0]
        nbr=(site(i+1,j,k),site(i,j+1,k),site(i,j,k+1))
        path.extend((root,other,cycle) for other,cycle in nbr)
    bits=np.arange(2**(sites-1),dtype=np.int64)
    total=0
    for neg in range(8):
        cnt=np.zeros_like(bits)
        for a,b,k in path:
            cnt+=1-(((bits>>a)^(bits>>b)^((neg&k).bit_count()))&1)
        total+=sum(int(count)*3**p for p,count in enumerate(np.bincount(cnt)))
    return total


def check():
    for t,x,y in ((1,4,2),(2,2,2),(3,2,2),(1,6,2),(2,4,2),(2,2,3)):
        c=partition(t,x,y,x//2)
        assert c==partition(x//2,2*t,y,t)
        assert c<=min(partition(t,x,y,0),partition(x//2,2*t,y,0))
    a=partition(2,4,2,2)
    b=partition(4,2,2,1)
    c=partition(2,4,2,0)
    assert a<b<c
    print("six half-shift identities. Genuine, extra exchange, ordinary:",a,b,c)
    # With t=1,x=2 and the shift fixed, y has a positive transverse spectrum.
    yy=[partition(1,2,y,1) for y in range(1,9)]
    for order in range(1,7):
        n0=16**(2*3) # crude, exceeds the transfer spectral radius
        for start in range(1,9-order):
            assert sum((-1)**j*comb(order,j)*n0**(order-j)*yy[start+j-1]
                       for j in range(order+1))>=0
    assert all(x*y>=z*z for x,z,y in zip(yy,yy[1:],yy[2:]))


if __name__=="__main__":
    check()
