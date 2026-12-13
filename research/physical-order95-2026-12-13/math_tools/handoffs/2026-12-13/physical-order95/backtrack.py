"""No diagonalisation. Check row moments and an explicit path bijection."""
from fractions import Fraction as F
from itertools import product
from random import Random
import json
from circle import powers,mass


def row(K,i,j,x):
    a,b=K(i)[x],K(i+2)[x]
    return sum(u*u*F(u,v)**j for u,v in zip(a,b))


def run():
    r=Random(562897)
    count=0
    for n in range(2,7):
        for _ in range(5):
            M=[[r.randrange(1,26) for i in range(n)] for j in range(n)]
            A=[[M[i][j]+M[j][i] for j in range(n)] for i in range(n)]
            K=powers(A)
            for x in range(n):
                for i in range(1,10):
                    for p in range(1,i+1):
                        a=row(K,i+1,p,x)
                        b=row(K,i,p-1,x)
                        assert a<=b<=K(2*(i+1-p))[x][x]
                        count+=1
    return count


def symmetric_circle():
    # symmetric, doubly stochastic, strict positive spectrum
    count=0
    for n in (2,3,4):
        for a in (1,3,8):
            A=[[F(a+int(i==j)*(13+a),n*a+13+a) for i in range(n)] for j in range(n)]
            K=powers(A)
            for m,k in ((4,2),(6,2),(8,4),(12,5),(16,7)):
                L=2*m
                d=2*k
                X=mass(K,2)
                Y=mass(K,L)
                assert Y>=1
                P=[[K(d)[i][j]*K(L-d)[i][j]/Y for j in range(n)] for i in range(n)]
                R=[[K(d)[i][j]/K(d+2)[i][j] for j in range(n)] for i in range(n)]
                def ev(f):
                    return sum(P[i][j]*f(R[i][j]) for i,j in product(range(n),repeat=2))
                assert ev(lambda r:1/r)==mass(K,L+2)/Y
                for j in range(1,k):
                    assert ev(lambda r:r**j)**2*Y**2<=mass(K,2*d-4*j)*mass(K,2*(L-d))
                for lam in (1,m,m*m):
                    t=ev(lambda r:lam/(lam+X*r))
                    assert t<=lam/(lam+X)
                    assert (lam*(1-t)/(X*t))**(2*k-1)<=X
                    count+=1
    return count


def splice():
    # one physical positive path x0,...,xd and an independent 2-step circle (u,v).
    # append u,v immediately before xd in the return path
    A=[[F(5,6),F(1,6)],[F(1,6),F(5,6)]]
    K=powers(A)
    X=mass(K,2)
    out=[]
    for d in (2,4,6,8):
        L=2*d
        Z=mass(K,L)
        for lam in (1,4,19):
            norm=0; real=0; ideal=0; cost=0
            for config in product(range(2),repeat=d+3):
                path=config[:d+1]
                x,y=path[0],path[-1]
                u,v=config[-2:]
                wt=K(L-d)[x][y]
                for i in range(d):
                    wt*=A[path[i]][path[i+1]]
                p=wt*A[u][v]**2/(X*Z)
                Xlocal=A[path[-2]][u]*A[v][y]/(A[path[-2]][y]*A[v][u])
                w=K(d+2)[x][y]/(X*K(d)[x][y])
                norm+=p
                real+=p*lam*Xlocal/(1+lam*Xlocal)
                ideal+=p*lam*w/(1+lam*w)
                cost+=p*lam**2*(Xlocal-w)**2/((1+lam*w)**2*(1+lam*Xlocal))
            assert norm==1 and real+cost==ideal and cost>0
            out.append([d,lam,int(real*10**9),int(ideal*10**9)])
    return out


if __name__=='__main__':
    print(json.dumps(dict(row=run(),rate=symmetric_circle(),splice=splice()),sort_keys=True))
