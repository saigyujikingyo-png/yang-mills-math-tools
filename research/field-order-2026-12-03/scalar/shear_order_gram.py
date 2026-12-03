"""Twelve even moments give a common matrix ceiling on the field-weighted high orders."""
from fractions import Fraction as Q
from itertools import product
import json


def mul(p,q):
    v=[Q(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):v[i+j]+=a*b
    return v


def integral(p,W):
    assert len(p)<=len(W)
    return sum(t*v for t,v in zip(p,W))


def form(W,y):
    """Exact W_0,W_2,...,W_22 and a certified P top y, on v. Basis f=P z2,g=P³v."""
    W=list(map(Q,W))
    y=Q(y)
    assert len(W)==12 and 0<y<=1
    den=W[0]-2*W[2]+W[4]
    assert den>0
    u=(W[4]-W[6])/den
    z=[-u,Q(0),u,Q(0),Q(1)]
    N=integral(mul(z,z),W)
    assert N==W[8]-u*(W[4]-W[6]) and N>=0
    f,g=z,[Q(0),Q(1)]
    A=[Q(0),Q(1),Q(-1)]
    ell=(1-1/(1+y)**2)/y**2
    U=mul(A,[Q(1),-ell])
    def row(H):
        return [integral(mul(mul(a,b),H),W) for a,b in ((f,f),(f,g),(g,g))]
    return N,u,row(A),row(U)


def psd(r):
    return min(r[0],r[2])>=0 and r[0]*r[2]>=r[1]**2


def check():
    count=0
    for y in (Q(1),Q('.803728741'),Q('.698840310')):
        for size in range(2,9):
            nodes=[y*i/(size-1) for i in range(size)]
            for a,b in product((1,2,4),repeat=2):
                mass=[Q((j+1)**a,b+j+1) for j in range(size)]
                W=[sum(m*x**(2*i) for x,m in zip(nodes,mass)) for i in range(12)]
                N,u,A,U=form(W,y)
                C=[Q(0)]*3
                for t,m in zip(nodes,mass):
                    f=t*(t**8-u*(1-t**4))
                    g=t**3
                    for j,h in enumerate((f*f,f*g,g*g)):
                        C[j]+=m*h*(1-t)/(1+t)
                assert N>0 and psd(C)
                assert psd([c-a/(1+y)**2 for a,c in zip(A,C)])
                assert psd([u-c for u,c in zip(U,C)])
                assert psd([a-u for a,u in zip(A,U)])
                count+=1
    return count


def examples():
    out={}
    for side,W,y,slow in [(4,'.056336','.803728741','.76'),(6,'.056290','.698840310','.68')]:
        moments=[Q(W)*(99*Q(1,10)**(2*j)+Q(slow)**(2*j))/100 for j in range(12)]
        n,u,a,b=form(moments,y)
        assert n>0 and a[0]>b[0]>0
        out[side]={'N':float(n),'u':float(u),'A_ff_fg_gg':list(map(float,a)),
                   'U_ff_fg_gg':list(map(float,b)),'Uff_over_Aff':float(b[0]/a[0])}
    return out


if __name__=='__main__':
    print(json.dumps(dict(matrix_checks=check(),abstract_examples=examples()),indent=2))
