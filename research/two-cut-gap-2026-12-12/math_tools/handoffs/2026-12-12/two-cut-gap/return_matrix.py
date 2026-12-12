"""Exact finite-circle check of both-cut identities on an asymmetric source.

Each link goes through a strictly positive rational latent kernel M and M^t.
The joint latent variance cost is the analogue of the full Hermite cost.
There is no Wilson or continuum inference from this finite test.
"""
from fractions import Fraction as Q
import sympy as sp
from itertools import product
import json


def check():
    M=sp.Matrix([[9,1,2],[2,8,2],[1,3,8]])/12
    P=M*M.T
    assert P.is_positive_definite and P*sp.ones(3,1)==sp.ones(3,1)
    T=20
    K=[P**j for j in range(T+1)]
    Z=sp.trace(K[T])
    def had(x,y):
        return x.multiply_elementwise(y)
    def div(x,y):
        return had(x,y.applyfunc(lambda z:1/z))
    def dot(x,y):
        return sum(had(x,y))
    # Two independent observables of two consecutive states, shifted by one.
    words=[sp.Matrix([[2,1,-1],[-1,4,0],[3,0,-3]]),
           sp.Matrix([[1,0,3],[5,-3,-1],[0,1,0]])]
    lams=[had(P,W) for W in words]
    def block(l,r,F):
        return K[1-l]*F*K[r-2]-K[2-l]*F*K[r-3]
    def gram(l):
        B=[block(l,l+T//2,F) for F in lams]
        return sp.Matrix(2,2,lambda i,j:dot(B[i],B[j])/Z)
    Q0,Q4=gram(0),gram(-2)
    assert Q0.is_positive_definite and Q4.is_positive_definite
    # Endpoints -2,8. Reproduce Q4 by the reflected covariance and by a
    # direct product of four transfer pieces around the circle.
    table=[block(-2,8,F) for F in lams]
    z=[div(u,K[10]) for u in table]
    final=had(K[10],K[10])/Z
    assert Q4==sp.Matrix(2,2,lambda i,j:dot(had(z[i],z[j]),final))
    for i,j in product(range(2),repeat=2):
        total=0
        for b,c in product(range(2),repeat=2):
            t=1+b
            a=-6-c
            total+=(-1)**(b+c)*sp.trace(lams[j]*K[a+T-t-1]*lams[i].T*K[t-a-1])
        assert total/Z==Q4[i,j]
    pairs=list(product(range(3),repeat=2))
    weights=[sp.Matrix([[1,0],[0,0]])/4+sp.Matrix([[0,1],[0,1]])/16]
    weights.append(sp.eye(2)-weights[0])
    assert sum(weights,sp.zeros(2))==sp.eye(2)
    H0=sp.zeros(2); energies=[]; slack=[]; cmatrix=[]
    factors=[sp.zeros(2) for _ in range(3)]
    # mu(X,Y) includes both arcs. f(X) looks inward, b(Y) outward.
    for j in (0,1):
        l,r=-j,6+j
        n=r-l
        xlaw=had(K[n],K[T-n])/Z
        ylaw=had(K[n+2],K[T-n-2])/Z
        f=[div(block(l,r,F),K[n]) for F in lams]
        yleft=1-j
        b=[div(K[yleft]*had(ch,K[10])*K[yleft],K[T-n-2]) for ch in z]
        a=[div(K[yleft+1]*had(ch,K[10])*K[yleft+1],K[T-n]) for ch in z]
        for col in (0,1):
            assert dot(f[col],xlaw)==0 and dot(a[col],xlaw)==0
            assert dot(b[col],ylaw)==0
        go=sp.zeros(81,9)
        law=[]; valin=[]; valsrc=[]; valout=[]
        for U,V in product(pairs,repeat=2):
            i,k=U; i1,k1=V
            phase=K[n][U]*K[T-n-2][V]*P[i,i1]*P[k,k1]/Z
            ind=len(law)
            for v,(r0,r1) in enumerate(pairs):
                go[ind,v]=M[i,r0]*M[i1,r0]*M[k,r1]*M[k1,r1]/(P[i,i1]*P[k,k1])
            law.append(phase)
            valin.append([aa[U] for aa in a])
            valout.append([bb[V] for bb in b])
            valsrc.append([ff[U] for ff in f])
        assert sum(law)==1 and go*sp.ones(9,1)==sp.ones(81,1)
        W=sp.diag(*law)
        V=sp.diag(*(go.T*sp.Matrix(law)))
        A,B,F=map(sp.Matrix,(valin,valout,valsrc))
        latent=V.inv()*go.T*W*B
        h=go*latent
        D=V-go.T*W*go
        assert D*sp.ones(9,1)==sp.zeros(9,1) and D[:8,:8].is_positive_definite
        assert F.T*W*h==Q4
        E=latent.T*D*latent
        R=2*h-A-B
        L=R.T*W*R
        assert 4*E+L==B.T*W*B-A.T*W*A
        if j==0:
            factors[0]=A.T*W*A
        else:
            assert factors[j]==A.T*W*A
        factors[j+1]=B.T*W*B
        energies.append(E); slack.append(L)
        cross=weights[j].T*F.T*W*go
        assert cross*sp.ones(9,1)==sp.zeros(2,1)
        H0+=cross*latent
        cmatrix.append(cross[:,:8]*D[:8,:8].inv()*cross[:,:8].T)
    cost=sum(cmatrix,sp.zeros(2))/4
    assert H0==Q4==factors[2]
    assert (cost-Q4).is_positive_definite
    assert 4*sum(energies,sp.zeros(2))+sum(slack,sp.zeros(2))+factors[0]==Q4
    p=None
    for u in (sp.Rational(1,1000),sp.Rational(1,100),sp.Rational(1,10),sp.Rational(1,2),sp.Rational(9,10)):
        if (u*Q0-cost).is_positive_definite:
            p=u
            break
    assert p is not None
    for num in range(1,100):
        r=Q(num,100)
        assert 4*r/(1+r)**2+((1-r)/(1+r))**2==1
    return dict(period=T,source_dimension=2,latent_pairs=9,crossing_case="asymmetric",
                split="nonscalar",alpha=str(p),tests=["direct OS","S1","S2","S4","S6a"],
                Q0_trace=float(sp.trace(Q0)),Q4_trace=float(sp.trace(Q4)),
                cost_trace=float(sp.trace(cost)))


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
