"""Power-of-two ledgers for a two-column relative error. No huge arrays required."""
from fractions import Fraction as F
from itertools import product
from math import factorial
import json

def geometry():
    e=[(1,0,0),(0,1,0),(0,0,1)]
    O=(0,0,0)
    def add(x,y,s=1):return tuple(i+s*j for i,j in zip(x,y))
    def face(o,i,j):
        return {(o,i),(o,j),(add(o,e[i]),j),(add(o,e[j]),i)}
    xz=face(O,0,2)
    yz=face(O,1,2)
    def grow(edges):
        return set.union(*[face(add(o,e[j],-r),i,j)
                           for o,i in edges for r in (0,1) for j in range(3) if j!=i])
    f=xz|yz
    assert len(f)==7 and (e[2],1) not in grow({(O,0)})
    f1=grow(f)
    f2=grow(f1)
    assert len(f1)<=91
    for i,X in enumerate([f,f1,f2]):
        assert all(all(-i<=y<=i+1 for y in o) for o,k in X)
    def cube(r):
        C=set(product(range(-r,r+2),repeat=3))
        return {(o,i) for o in C for i in range(3) if add(o,e[i]) in C}
    a,b,c=cube(0),cube(1),cube(2)
    assert f<=a and grow(a)<=b and grow(b)<=c
    assert [len(a),len(b)]==[12,144]
    for B in (a,b):
        seen=set()
        for o,i in B:
            for j in range(3):
                if i==j:continue
                for r in (0,1):
                    pl=frozenset(face(add(o,e[j],-r),i,j))
                    assert len(pl&B) in (1,4)
                    if len(pl&B)==1:seen.add(pl)
        if B==a:assert len(seen)==24
    for L in range(2,13):
        count=0
        for i,j in [(0,1),(0,2),(1,2)]:
            for p in product(range(-1,L),repeat=3):
                locations={x for x,k in face(p,i,j)}
                inside=[all(0<=v<L for v in x) for x in locations]
                count+=any(inside) and not all(inside)
        assert count<=12*L**2
    return dict(patch=[len(f),len(f1),len(f2)],complete=[len(a),len(b),len(c)],halo=[-2,3],anchor_colors=6**3)

def ex(x,n=16):
    t=sum(x**k/factorial(k) for k in range(n))
    return t,t+x**n/factorial(n)/(1-x/(n+1))

def sign():
    lo,hi=ex(F(1))
    assert lo>F(27,10) and hi**2<8 and ex(F(9,8))[1]<4
    assert F(1,2)*F(2,3)*F(1,16)**1/F(4)==F(1,192)
    assert F(2*768,4096)<F(1,2)
    assert F(1,2**28*81)>F(1,2**35)
    assert lo**4>2**5
    n=1024
    m=2*n-1
    ch=sum(F(1,2**(2*i)*factorial(2*i)) for i in range(10))+F(2,2**20*factorial(20))
    sh=sum(F(1,32**(2*i+1)*factorial(2*i+1)) for i in range(8))+F(2,32**17*factorial(17))
    assert 36*ch<41 and 4*(1+ch**2)**2<25
    assert (36*sh)**2< F(3,2)
    assert F(m,32)>63 and F(m,2)>1000
    # Keep the SAME angular average for both vertical contour pieces.
    assert 6*40**4 < 2**24 and 2**28 < 2047**4 and 36*50 < 2047
    assert F(1,36)-F(1,6*36**3)>F(1,40)
    assert 63**8 > 2**8*factorial(8)*(1+63**4)
    assert F(16*25,12)/lo**30 < F(1,4)
    assert 25*64*2049 < lo**950
    assert F(1,16*2049*2**54)>F(1,2**70)
    assert 50/lo**950<F(1,2**200)
    assert F(1,2**107)-F(1,2**200)>F(1,2**108)
    degree=4*m
    coeff=1+10*m
    assert degree<8192 and coeff<20500
    assert 10*2049+1<20500 and 4*2049<=8196 and 8196//2<2**13
    wick=2*20500+(2+13)*8196
    gram=2*(216+wick+1)
    assert gram<330000
    assert F(1,2**35)*(F(1,2**36)-F(1,2**37))==F(1,2**72)
    return dict(angular=n,harmonic=m,degree=degree,coeff_bits=coeff,
                wick_square_upper_bits=wick,direct_gram_loss_bits=gram,common_gram_loss_bits=330000)

def stage(scale,edges,ln):
    n=2**ln
    M=18*edges
    # Twelve interior edges have 24 exterior magnetic terms and 24 time links.
    ext=144 if edges==12 else M
    cut=ln-(3*ext).bit_length()
    assert (3*ext)*2**cut<=n and cut>0
    err=scale+2*edges*(ln+1)+5*M-cut*n
    growth=2*edges*(ln+1)+5*M+2*edges*(ln+2)+(2*n+2)*(ln+2)
    return dict(start=scale,edges=edges,degree_scale=n,tail_power=cut,error_bits=err,output_bits=scale+growth)

def ledger():
    a=stage(0,12,16)
    b=stage(a["output_bits"],144,19)
    # For j=1 the same 144-edge seam also applies directly.
    c=stage(0,144,19)
    assert all(t["error_bits"] < -450000 for t in (a,b,c))
    assert 6*6**3*8*(12*F(9,2)+6)<2**20
    # n >= L and even, so 2*(2n+1)/n <= 4.2 and 2*L/n <=2.
    assert 6*6**3*8*(12*F(21,5)+12)<2**20
    logL=50_000_000
    defect=b["output_bits"]+12-logL//2
    assert defect < -450000
    # Two projections + two reconstructions per law, two laws, one interface charge.
    assert 9<2**4
    assert 450000-4>440000
    assert 6*36*3<2**10
    assert (440000-330000)//2>40000
    return dict(stages=[a,b,c],log2_L_scale=logL,seam_charge_bits=defect,projection_error_square_bits=-440000,
                relative_norm_bits=-40000,polynomial_per_link_power=8)

if __name__=='__main__':
    print(json.dumps(dict(bits_unit='max(1,beta/3)',geometry=geometry(),jump=sign(),budget=ledger()),indent=2))
