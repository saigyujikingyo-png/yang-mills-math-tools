"""A reversible 8-state path with a visible exterior and two hidden slices."""
from fractions import Fraction as F
from itertools import product
from math import ceil,factorial
import argparse
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from row import solve,one


def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mv(a,x):return [dot(r,x) for r in a]
def mul(a,b):return [x*y for x,y in zip(a,b)]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def norm(w,x):return dot(w,mul(x,x))
def powers(a,n):return [[F(x**j) for x in a] for j in range(n)]


def project(h,weight,X):
    g=solve([[dot(mul(weight,v),u) for u in X] for v in X],[dot(mul(weight,v),h) for v in X])
    return [dot(g,col) for col in zip(*X)]


def check():
    I=range(8)
    Q=range(4)
    u=[F(t) for t in (2,9,7,3,4,8,11,1)]
    K=[[F(3**(2-(x^y).bit_count())) for y in Q] for x in Q]
    A=[[K[i%4][j%4]*(2 if i//4==j//4 else 1) for j in I] for i in I]
    z=mv(A,u)
    pi=[a*b/dot(u,z) for a,b in zip(u,z)]
    P=[[t*b/c for t,b in zip(r,u)] for r,c in zip(A,z)]
    assert all(pi[i]*P[i][j]==pi[j]*P[j][i] for i,j in product(I,I))
    v=[F(-1 if x%4<2 else 1) for x in I]
    cols=[v]
    for _ in range(30):cols.append(mv(P,cols[-1]))
    C=lambda j:dot(mul(pi,v),cols[j])
    proj=[F(2),F(1),F(1),F(2)]
    tests=0
    details=[]
    for degree in range(4):
        G={}
        leak=F(0)
        for i,s0 in product(I,range(2)):
            xx=[x+4*s0 for x in Q]
            a=[A[i][x]*u[x]/z[x] for x in xx]
            h=mul(v[:4],mv(K,a))
            yproj=project(h,proj,powers([-3,-1,1,3],degree+1))
            for x,b,t in zip(xx,solve(K,yproj),a):G[i,x]=b/t
            for s1,l in product(range(2),I):
                yy=[y+4*s1 for y in Q]
                b=[A[y][l]*u[y]/z[y] for y in yy]
                w=dot(mv(K,a),b)
                e=dot(sub(yproj,h),b)/w
                # Independent path calculation with true Markov transitions.
                den=sum(P[i][x]*P[x][y]*P[y][l] for x,y in product(xx,yy))
                actual=sum(P[i][x]*P[x][y]*P[y][l]*(G[i,x]-v[y])
                           for x,y in product(xx,yy))/den
                assert e==actual
                leak=max(leak,abs(e))
                tests+=1
        assert (leak==0)==(degree==3)
        for n,r,d,k in [(2,0,1,1),(2,2,1,1),(4,2,2,2),(7,7,1,3)]:
            p,N,J,_=one(C,n,r,d,k)
            J*=(-1)**k
            def apply(j):return [sum(c*cols[j+d*a][i] for a,c in enumerate(p)) for i in I]
            m=apply(n)
            T2=norm(pi,apply(n-2))
            assert norm(pi,m)==N
            V=Vp=term=local=g2=F(0)
            for i,s in product(I,range(2)):
                X=[4*s+x for x in Q]
                weights=[pi[i]*P[i][x] for x in X]
                mm=[m[x] for x in X]
                mean=dot(weights,mm)/sum(weights)
                for x,w in zip(X,weights):
                    a=[y for y in X if v[y]==v[x]]
                    ms=sum(P[i][y]*m[y] for y in a)/sum(P[i][y] for y in a)
                    V+=w*(m[x]-mean)**2
                    Vp+=w*(m[x]-ms)**2
                    term+=w*(G[i,x]-cols[1][x])*(m[x]-mean)
                    local+=w*(G[i,x]-v[i])*m[x]
                    g2+=w*G[i,x]**2
            assert 0<Vp<=V<=N<=T2
            assert (term-J)**2<=leak**2*(T2-N+V)
            assert (local-J)**2<=leak**2*T2
            assert term**2<=(2*g2+2)*V and local**2<=(2*g2+2)*N
            if n==2 and r==0:
                details.append(dict(degree=degree,leak=str(leak),V_N=str(V/N),Vplus_N=str(Vp/N),
                                    local_exact=local==J))
    # Exact inverse and conditional projection are different operations.
    assert details[0]['local_exact'] is False and details[3]['local_exact'] is True
    # Conditional diagnostic. With b(y) equal to the internal weight and
    # p_-(x) constant, the degree-zero projected A integrates exactly to
    # the same value, but a sign depending on hidden y detects the error.
    a0=mul(v[:4],mv(K,[F(1)]*4))
    r0=sub(project(a0,proj,powers([-3,-1,1,3],1)),a0)
    assert dot(proj,r0)==0 and dot(mul(proj,v[:4]),r0)!=0
    return dict(exteriors=tests,cost_checks=16,hidden_sign_error=str(dot(mul(proj,v[:4]),r0)),
                diagnostic=details)


def schedule(beta,price):
    if beta<2 or not 0<price<=1:raise ValueError('beta >= 2 and 0 < price <= 1 required')
    # price is |J|/sqrt(T2). The lower is uniform for (2) and (3).
    err=F(3)**ceil(122*beta)
    R=-1
    while 2*err>price:
        R+=1
        err*=25*beta/(R+1)
    size=3**ceil(97*beta)*factorial(2*R+1)
    b=size.bit_length()
    assert size+1+err<2**(b+1)
    power=2*(b+2)+2*(price.denominator.bit_length()-price.numerator.bit_length()+1)
    assert F(1,2**power)<=((price-err)/(size+1+err))**2
    if R:
        assert 2*err*(R+1)/(25*beta)>price
    return dict(beta=str(beta),price=str(price),R=R,degree=2*R,relative_min_2_to_minus=power)


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--beta',type=F,default=F('2.299188'))
    a.add_argument('--price',type=F)
    args=a.parse_args()
    if args.price is None:
        z=check()
        z['schedules']=[schedule(F(b),F(1,2**p)) for b in ('2.299188','2.510363') for p in (4,128,512)]
    else:z=schedule(args.beta,args.price)
    print(json.dumps(z,indent=2))


if __name__=='__main__':main()
