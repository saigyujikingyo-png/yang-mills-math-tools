"""Integer certificates for endpoint tests across h fully integrated steps."""
from fractions import Fraction as Q
from math import ceil
import json
def move(x,k,a):
    return tuple(v+(a if j==k else 0) for j,v in enumerate(x))
def face(x,i,j):
    return frozenset([(x,i),(x,j),(move(x,i,1),j),(move(x,j,1),i)])
def incident(edges):
    return {face(move(x,j,r),i,j) for x,i in edges for j in range(3) if i!=j for r in (0,-1)}
def lg(n):
    assert n>=1
    return (n-1).bit_length()
def cut(a,b):
    # Find a sufficient factorial degree by exact comparison to a power of two.
    cand=min(max((3*a<<k), (b+k-1)//k) for k in range(1,lg(b+2)+2))
    div=cand//(3*a)
    assert div>=2 and cand*(div.bit_length()-1)>=b
    return cand
def build(h,beta):
    assert h>=1 and beta>=2
    D=face((0,0,0),0,1)
    deg,logB=4,7
    rows=[]
    for j in range(h-1,0,-1):
        faces=incident(D)
        a=ceil(2*beta*len(faces))
        order=cut(a,logB+lg(8*h))
        D=frozenset().union(*faces)
        deg+=4*(order-1)
        logB+=2*a+2*len(D)+deg*(3+lg(deg))
        rows.append([j,len(faces),len(D),order,deg,logB])
    faces=incident(D)
    a0=ceil(2*beta*(len(faces)+len(D)))
    logB+=2*a0
    # The distance between vertex boxes is at least 3 even across the wrap.
    assert all(-h+1<=v<=h for x,i in D for v in x+move(x,i,1))
    denom=2*logB+7+ceil(24*beta)+4
    return dict(h=h,beta=str(beta),vertices_side=2*h,spacing=2*h+2,
                rows=rows,initial_edges=len(D),A0=a0,log2_budget=logB,area_exponent_loss=denom)
def main():
    return [build(h,Q('2.299188')) for h in (1,2,3,4,8)]
if __name__=='__main__':
    for v in main():print(v)
