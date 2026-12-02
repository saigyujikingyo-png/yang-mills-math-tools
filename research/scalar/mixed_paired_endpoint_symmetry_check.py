"""Exact finite positive transfer check of the two directions of the symmetry bounds."""
from fractions import Fraction as F
from itertools import product


def multiply(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def power(a,n):
    p=[[F(i==j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n): p=multiply(p,a)
    return p


def trace(a): return sum(row[i] for i,row in enumerate(a))


def run():
    # Positive definite circulant transfer (two visible Z2 coordinates and one other).
    # The 8 strictly positive Walsh eigenvalues are the Fourier coefficients below.
    dims=8
    spectrum=[F(n,20) for n in [20,12,10,7,8,5,4,3]]
    def char(k,g): return (-1)**((k&g).bit_count())
    t=[[sum(spectrum[k]*char(k,x^y) for k in range(dims))/dims for y in range(dims)] for x in range(dims)]
    assert min(x for row in t for x in row)>0
    m=6; H=m//2
    ks=[power(t,j) for j in range(m+1)]
    Z=trace(ks[m])
    p=sum(n**(2*m) for n in spectrum)/Z**2
    pur_sector=sum((spectrum[k]**m+spectrum[k+4]**m)**2 for k in range(4))/Z**2
    A=[]; numerical=[]; lower=[]
    for g in range(4):
        a=sum(ks[m][x][x^g] for x in range(dims))/Z
        affinity=sum(ks[H][x][y]*ks[H][x][y^g] for x,y in product(range(dims),repeat=2))/Z
        assert a==affinity
        A.append(a)
        # Only the two visible coordinates are read. Freeze the optimal coarse odd discriminator.
        h=[sum(ks[H][x][y]**2 for x,y in product(range(dims),repeat=2) if ((x^y)&3)==r)/Z
           for r in range(4)]
        v=[(z-h[r^g])/(z+h[r^g]) for r,z in enumerate(h)]
        upper=1-sum(z*(2*w-w*w) for z,w in zip(h,v))
        assert a*a<=upper
        numerical.append(upper)
        b=[]
        for j in range(1,H+1):
            z=F(0)
            for x,y in product(range(dims),repeat=2):
                direct,flipped=ks[j][x][y],ks[j][x][y^g]
                z+=direct*ks[m-j][x][y]/Z*(2*flipped/(direct+flipped))
            b.append(z)
        assert b[0]<=b[1]<=b[2]==a
        lower.append(b)
    assert p<=pur_sector==sum(a*a for a in A)/4<=sum(numerical)/4
    for g,b in enumerate(lower):
        print("element",g,"prefix lower",*[f"{float(v):.9f}" for v in b])
    print("full purity, sector collision, observable upper",*[f"{float(v):.9f}" for v in [p,pur_sector,sum(numerical)/4]])


if __name__=="__main__": run()
