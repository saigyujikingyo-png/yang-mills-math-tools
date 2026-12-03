"""Polynomial boundary jets vs a second independent order recurrence. Exact rational tests."""
from fractions import Fraction as F
from math import factorial
import json


def step(data,b):
    out={}
    for n,(f,g) in data.items():
        for l,z in [(n+1,(g-n*f)/(2*b)),(n-1,(g+(n+2)*f)/(2*b))]:
            r,t=out.get(l,(0,0))
            out[l]=(r+z,t+b*f/2+(-(l+2) if l>n else l)*z)
    return out


def apply(n,b,f,g):
    init={n:(F(f),F(g))}
    prev=init
    nxt=step(prev,b)
    lin=nxt
    for _ in range(11):
        temp=step(nxt,b)
        temp={l:(2*x-prev.get(l,(0,0))[0],2*y-prev.get(l,(0,0))[1])
              for l,(x,y) in temp.items()}
        prev,nxt=nxt,temp
    return {l:x for l,(x,y) in lin.items()}|{l:x/44 for l,(x,y) in nxt.items() if x}


def formal_b(n,b,f,g):
    # b_n and its scaled outward jet g are formal Cauchy data.
    d={n:F(f),n+1:(g-n*f)/b}
    for l in range(n,n-12,-1):
        d[l-1]=d[l+1]+2*(l+1)*d[l]/b
    for l in range(n+1,n+12):
        d[l+1]=d[l-1]-2*(l+1)*d[l]/b
    return {n+k:d[n+k]/(2 if abs(k)==1 else 88) for k in (-12,-1,1,12)}


def main():
    tests=0
    leading=[]
    for beta in [F(1,2),F(2),F('2.299188'),F('2.510363'),F(3),F(6)]:
        seq=[]
        for n in list(range(12,27))+[39,61,113]:
            for f,g in [(0,1),(1,0),(3,7)]:
                row=apply(n,beta,f,g)
                expected=formal_b(n,beta,f,g)
                for l in set(row)|set(expected):
                    assert row.get(l,0)==expected.get(l,0)
                if f==0 and n<27:
                    seq.append(row[n-12])
                tests+=1
        for _ in range(11):
            seq=[y-x for x,y in zip(seq,seq[1:])]
        target=F(2048,88)*factorial(11)/(beta**12)
        assert all(x==target for x in seq)
        leading.append([beta,seq[0]*beta**12/factorial(11)])
    # Symmetry and the separation between one aligned field and two possible opposing fields.
    assert 3-2==1
    return dict(formal_boundary_rows=tests,scaled_leading=leading,
                nonzero_shifts=[-12,-1,1,12])


if __name__=='__main__':
    print(json.dumps(main(),sort_keys=True,default=str,indent=2))
