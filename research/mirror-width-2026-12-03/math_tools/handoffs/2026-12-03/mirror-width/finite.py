"""Check the local inverse including both end variables. Retain a four-step sign counterexample."""
from fractions import Fraction as Q
from itertools import product
import json
import numpy as np
from scipy.linalg import eigh


def counter():
    # Above the constant, a positive definite block on three pair-odd coordinates.
    I=np.eye(6,dtype=int)
    Z=np.array([[int(i//2==j)*(-1)**(i%2) for j in range(3)] for i in range(6)],dtype=int)
    J=np.ones((6,6),dtype=int)
    A=np.array([[3,-2,-1],[-2,3,0],[-1,0,2]],dtype=int)
    assert [round(np.linalg.det(A[:i,:i])) for i in (1,2,3)]==[3,5,7]
    P=12*J+3*Z@A@Z.T+(6*I-3*Z@Z.T-J)
    assert np.array_equal(P@Z,6*Z@A) and min(P.flat)>0 and (P.sum(1)==72).all()
    B=2*I.copy();B[4:,4:]=1
    assert np.array_equal(B@B,2*B)
    v=Z@np.array([-1,-2,0])
    def c(k):
        X=np.linalg.matrix_power(P.astype(object),k)
        Y=np.linalg.matrix_power((B@P@B).astype(object),k)
        return Q(int(v@X@v),int(v@v)*72**k)-Q(int(v@Y@v),int(v@v)*288**k)
    assert c(2)==Q(1,5*12**2) and c(4)==Q(-20,5*12**4)
    return dict(matrix_over_72=P.tolist(),source=v.tolist(),delta2=str(c(2)),delta4=str(c(4)))


def inverse():
    # Exact electric product convolution on binary variables. The exterior field
    # may couple the selected spins. F(x,y) uses both time coordinates.
    rng=np.random.default_rng(1918)
    checked=0
    for s in (1,2,3):
        X=np.array(list(product((-1,1),repeat=s)),dtype=int)
        n=len(X)
        for z in (2,3,5):
            K=np.array([[z**int(np.sum(x==y)) for y in X] for x in X],dtype=object)
            inv=np.array([[Q(z**int(np.sum(x==y))*(-1)**int(np.sum(x!=y)),(z*z-1)**s)
                           for y in X] for x in X],dtype=object)
            assert np.array_equal(K@inv,np.eye(n,dtype=int))
            for _ in range(20):
                a=rng.integers(1,23,size=n).astype(object)
                F=rng.integers(-10,11,size=(n,n)).astype(object)
                Z=K.T@a
                direct=(K*F).T@a
                f=(inv@direct)/a
                got=K.T@(a*f)
                assert all(Q(int(d),int(b))==r/int(b) for d,b,r in zip(direct,Z,got))
                checked+=n
    return checked


def compress():
    # Ambient reversible positive kernels and actual projected Markov restarts.
    rng=np.random.default_rng(191872)
    cases=0
    for n,h in product([6,9,12],[2,3,4]):
        if n%h:continue
        R=np.eye(n//h)[np.arange(n)//h]
        for j in range(25):
            Z=rng.uniform(.03,2,(n,n))
            W=Z@Z.T
            p=W.sum(1);p/=p.sum()
            P=W/W.sum(1)[:,None]
            B=R@np.diag(1/(R.T@p))@R.T@np.diag(p)
            K=B@P@B
            v=B@rng.normal(size=n);v-=p@v;v/=np.sqrt(p@(v*v))
            G=np.array([P@v,P@P@v]).T
            D=G.T@(p[:,None]*G)
            Y=G-B@G
            E=Y.T@(p[:,None]*Y)
            d=[p@(v*(np.linalg.matrix_power(P,k)@v-np.linalg.matrix_power(K,k)@v)) for k in (2,4)]
            assert abs(d[0]-E[0,0])<1e-12
            assert E[1,1] <= abs(d[1])+2*np.sqrt(max(0,d[0]))+1e-13
            # Both columns and all cross terms must be tested in one metric.
            a=eigh(E,D,eigvals_only=True)[-1]
            assert -1e-12<=a<=1+1e-10
            X=R.T@(p[:,None]*G)
            cost=R.T@(p[:,None]*R)
            assert np.max(abs(D-X.T@np.linalg.solve(cost,X)-E))<1e-12
            cases+=1
    return cases


if __name__=='__main__':
    print(json.dumps(dict(inverse= inverse(),compressions=compress(),opposite=counter()),indent=2))
