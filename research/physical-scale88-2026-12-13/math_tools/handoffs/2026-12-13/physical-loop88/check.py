"""Finite tests of the two cuts. Q8 and cyclic 2D models only."""
from fractions import Fraction as F
from itertools import product
import numpy as np


def q8_table():
    # sign bit, j bit and i bit for (-1)^s i^a j^b
    def mul(g,h):
        a,b = g&1,(g>>1)&1
        c,d = h&1,(h>>1)&1
        return (g^h)^(4*((a*c+b*d+b*c)%2))
    m=np.array([[mul(g,h) for h in range(8)] for g in range(8)])
    inv=np.array([list(m[g]).index(0) for g in range(8)])
    ch=np.array([[1 if ((r&1)*(g&1)+((r>>1)&1)*((g>>1)&1))%2==0 else -1
                  for g in range(8)] for r in range(4)]+[[2,0,0,0,-2,0,0,0]])
    assert np.array_equal(ch@ch.T,8*np.eye(5))
    assert np.array_equal(ch[4]*ch[4],np.sum(ch[:4],axis=0))
    for x,y,z in product(range(8), repeat=3):
        assert m[m[x,y],z]==m[x,m[y,z]]
    return m, inv, ch


def original(X,Y):
    # A spanning tree removes all time links except at the last cut, and
    # the first X-1 spatial links on layer zero. Integrate every remaining link.
    m,inv,ch=q8_table()
    w=np.array([8,1,2,3,3])@ch
    assert min(w)>0 and max(w)**(X*Y)*4*8**(X*Y+1)<2**63
    n=X*Y+1
    assert n==7
    totals=np.zeros((2,3),dtype=np.int64)
    area=X*Y
    for left in range(8):
        base=np.arange(8**(n-1),dtype=np.int64)
        vals=[left]+[(base>>(3*k))&7 for k in range(n-1)]
        x=[[0]*(X-1)+[left]]
        x+=[vals[1+X*l:1+X*(l+1)] for l in range(Y-1)]
        u=vals[-X:]
        ordinary=1
        for y,i in product(range(Y),range(X)):
            b=(i+1)%X
            p=m[x[y][i],u[b] if y==Y-1 else 0]
            p=m[p, inv[x[(y+1)%Y][i]]]
            if y==Y-1:
                p=m[p,inv[u[i]]]
            if (y,i)==(Y-1,X-1):
                outside=p
            else:
                ordinary=ordinary*w[p]
            if (y,i)==(0,0):
                inside=p
        for h in range(2):
            weights=ordinary*w[outside^(4*h)]
            totals[h]+=[weights.sum(),(weights*ch[4,inside]).sum(),
                        (weights*ch[4,u[0]]*ch[4,u[1]]).sum()]
    lam=list(map(F,[1,F(1,8),F(2,8),F(3,8),F(3,16)]))
    for e in range(2):
        sector=range(4) if e==0 else (4,)
        dual=(4,) if e==0 else range(4)
        vals=[F(int(totals[0,j]+(-1)**e*totals[1,j]),2*8**(area+n))
              for j in range(3)]
        tr=sum(lam[i]**area for i in sector)
        wilson=sum(lam[i]**(area-1)*lam[j]*(2 if j==4 else F(1,2))
                   for i,j in product(sector,dual))
        pair=sum(lam[i]**(area-Y)*lam[j]**Y for i,j in product(sector,dual))
        assert vals==[tr,wilson,pair],(X,Y,e,vals,(tr,wilson,pair))
    print("direct Q8 integral",X,Y,8**n,"tree-fixed fields, both Fourier components")


def q8_bounds():
    # The matrix insertion has d=2. Its two color indices close separately.
    # Use both divisible and nondivisible lengths.
    count=0
    for j in (1,2,3,5):
        lam=[1.,.125,.25,.375,j/16]
        for X,Y in product(range(4,13),repeat=2):
            for v,u in product(range(1,X),range(1,Y//2+1)):
                Yp=2*(Y//(2*u))*u
                for e in range(2):
                    ext=range(4) if e==0 else (4,)
                    inn=(4,) if e==0 else range(4)
                    def val(ids,t):
                        return sum(lam[i]**(X*t) for i in ids)
                    pair=sum(lam[i]**((X-v)*Yp)*lam[k]**(v*Yp)
                             for i,k in product(ext,inn))
                    wilson=sum(lam[i]**(X*Y-u*v)*lam[k]**(u*v)*(1. if k==4 else .25)
                               for i,k in product(ext,inn))
                    a=4*val(ext,Yp)**(1-v/X)*val(inn,Yp)**(v/X)
                    assert pair<=a*(1+1e-11)
                    assert wilson<=val(ext,Y)**(1-u/Y)*pair**(u/Yp)*(1+1e-11)
                    count+=1
    print("Q8 matrix and length tests (floating)",count)


def cyclic():
    ctr=0
    for c in range(2,9):
        lam=[F(1)]+[F(1,2*c+min(i,c-i)) for i in range(1,c)]
        for X,Y in product(range(4,8), repeat=2):
            for i,k in product(range(c), range(1,c)):
                # One-step vertical sides. For this normalization the
                # two-stage Hölder inequality is exact on each Fourier term.
                v=X//2
                u=1
                inside=(i+k)%c
                Yp=2*(Y//2)
                w=lam[i]**(X*Y-u*v)*lam[inside]**(u*v)
                two=lam[i]**((X-v)*Yp)*lam[inside]**(v*Yp)
                assert w==lam[i]**(X*(Y-u))*lam[i]**(X-v)*lam[inside]**v
                assert w**Yp==(lam[i]**(X*(Y-u)))**Yp*two
                ctr+=1
    print("cyclic exact orientation tests",ctr)


def amplify():
    # Exact check of the recursion bookkeeping in (L5), arbitrary units.
    C=2**30
    eps=F(1,2**11)
    assert 2*C*eps**3<=1
    for j in range(6):
        s=4*2**j
        b=F(1,2)**(7*s*s)
        u=eps*F(1,2)**(s*s)
        assert C*(u**4+b)<=eps*F(1,2)**((2*s)**2)
    for k in range(1,50):
        for jj in range(129,513):
            y=F(jj,16)
            n=-(-(2*k*(y-4))//4)
            step=(y-4)/n
            assert 2*k<n<=14*k and 4+2*k*step<=8
    print("geometric transport steps and grid witnesses",6,49*384)


if __name__=="__main__":
    original(2,3)
    original(3,2)
    q8_bounds()
    cyclic()
    amplify()
