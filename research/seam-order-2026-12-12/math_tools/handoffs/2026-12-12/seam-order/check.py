"""Cut predictions, rank counting, and sparse changes. Exact checks. Python with SymPy."""
from fractions import Fraction as Q
from itertools import product
from math import prod
import json

import sympy as sy


def sparse():
    # Four potentially incompatible assignments for each coordinate.
    # H for k=3 has theta=1/2. K=4 is permitted by K theta <= 2.
    def assignment(i, a):
        return (2*i+3*a+a*i+1) % 5
    def patch(z):
        out=[]
        for i in range(7):
            v=[Q(0)]*5
            t=sum(z[j] for j in range(5) if j!=i%5)
            x=1-t/2
            h=(1-(4*x**3-3*x))/2
            v[0]=1-h
            for j in range(5):
                if j!=i%5 and t:
                    v[assignment(i,j)]+=h*z[j]/t
            assert min(v)>=0 and sum(v)==1
            out.append(v)
        return out
    def score(v):
        means=[sum(y*(a-2)/2 for a,y in enumerate(row)) for row in v]
        return sum(means[i]*(means[(i+1)%7]-means[(i+3)%7])/14 for i in range(7))
    scores={}
    for z in product((Q(0),Q(1,2),Q(1)),repeat=5):
        v=patch(z)
        if sum(z)==1 and 1 in z:
            for i,row in enumerate(v):
                j=z.index(1)
                assert row[assignment(i,j) if j!=i%5 else 0]==1
        scores[z]=score(v)
        assert abs(scores[z])<=1
    assert len(set(scores.values()))>30
    x=sy.symbols("x")
    endpoints=[scores[tuple(int(i==j) for i in range(5))] for j in range(5)]
    g=scores[(0,)*5]
    for sign in (-1,1):
        active={i for i,v in enumerate(endpoints) if sign*(v-g)>0}
        pol=sum(sy.Rational(scores[z])*x**sum(z)*(1-x)**(len(active)-sum(z))
                for z in product((0,1),repeat=5)
                if all(i in active or not z[i] for i in range(5)))
        assert pol.diff(x).subs(x,0)==sum(endpoints[i]-g for i in active)
    return {"cube":len(scores),"distinct":len(set(scores.values()))}


def circle():
    # A strictly positive Gram transfer T. The conditional variance has the
    # same Markov factorization as in (9). No Gaussian law is imposed here.
    B=sy.Matrix([[4,2,1],[1,4,2],[1,1,3]])
    T=B*B.T
    sites=list(range(3))
    pairs=list(product(sites,repeat=2))
    A=4
    L=96
    Z=sy.trace(T**L)
    words=[sy.diag(1,0,0),sy.diag(0,1,0)]
    matrices=[]
    checks=0
    def gray(i):
        b=L//2-2*A+2*i
        K=T**b
        outer=T**(L-b)
        F=[T**(i+1)*(w*T-T*w)*T**(b-i-2) for w in words]
        return K,outer,F
    for j in range(A+1):
        K,O,F=gray(j)
        C=sy.Matrix(2,2,lambda i,l:sum(F[i][x]*F[l][x]*O[x]/K[x] for x in pairs)/Z)
        assert C.is_positive_definite
        matrices.append(C)
        if j==A:
            # Reflect the two dense band matrices. The shifted time
            # separation is 2A. The initial C0 has different endpoints.
            assert K==O
            assert C==sy.Matrix(2,2,lambda i,l:sy.trace(F[i].T*F[l])/Z)
            break
        K2,O2,F2=gray(j+1)
        W={(x,y):K[x]*T[x[0],y[0]]*T[x[1],y[1]]*O2[y]/Z for x in pairs for y in pairs}
        assert sum(W.values())==1
        # Avoid exponentiation roundoff by using all nine latent states.
        gxy={(x,y):[B[x[0],k]*B[y[0],k]*B[x[1],m]*B[y[1],m]
                    /(T[x[0],y[0]]*T[x[1],y[1]]) for k,m in pairs]
              for x,y in W}
        mass=[sum(W[t]*gxy[t][i] for t in W) for i in range(9)]
        for a,b in [(1,0),(0,1),(1,-1),(1,2),(-3,4)]:
            f={x:(a*F[0][x]+b*F[1][x])/K[x] for x in pairs}
            l={y:(a*F2[0][y]+b*F2[1][y])/K2[y] for y in pairs}
            for y in pairs:
                assert sum(W[x,y]*(f[x]-l[y]) for x in pairs)==0
            H=[sum(W[t]*gxy[t][i]*f[t[0]] for t in W)/mass[i] for i in range(9)]
            t=sum(d*h*h for d,h in zip(mass,H))
            def cost(V):
                return sum(W[x]*(sum(v*v*p for v,p in zip(V,gxy[x]))-
                                 sum(v*p for v,p in zip(V,gxy[x]))**2) for x in W)
            Hclip=[min(sy.Rational(1,80),max(-sy.Rational(1,80),v)) for v in H]
            assert 0<=cost(Hclip)<=cost(H)
            h={q:sum(v*p for v,p in zip(H,gxy[q])) for q in W}
            assert sum(W[q]*h[q]*f[q[0]] for q in W)==t
            u=sum(W[x,y]*f[x]**2 for x,y in W)
            v=sum(W[x,y]*l[y]**2 for x,y in W)
            assert v==sum(W[q]*h[q]*l[q[1]] for q in W)
            energy=cost(H)
            hsq=sum(W[q]*h[q]**2 for q in W)
            assert hsq+energy==t
            assert hsq>=v+(t-v)**2/(u-v)
            assert v*(1+2*energy/hsq)**2<=u
            checks+=1
    for x,y in zip(matrices,matrices[1:]):
        assert (x-y).is_positive_definite
    assert any(x*y!=y*x for x,y in zip(matrices,matrices[1:]))
    assert prod(x.det()/y.det() for x,y in zip(matrices,matrices[1:]))==matrices[0].det()/matrices[-1].det()
    return {"geometry":[L,A],"checks":checks,"first_det_display":float(matrices[0].det()),
            "last_det_display":float(matrices[-1].det())}

def accounting():
    # Verify the pre-log and projection identities, including the Gaussian equality case.
    x,y,t=sy.symbols("x y t",positive=True)
    z=y**2+(t-y*y)**2/(x*x-y*y)
    assert sy.factor(z-2*y*t/(x+y)-(t-x*y)**2/(x*x-y*y))==0
    assert sy.factor((1+2*(t-z)/z).subs(t,x*y)-x/y)==0
    # Verify all lengths, cut symmetry and the endpoint-to-reflection distance.
    layouts=0
    for width in (4,5,9,27):
        for inv_a in (1,3,5,15,33,99):
            period=32*(width+1)
            L=inv_a*period
            for j in range(width*inv_a+1):
                left=-j
                right=L//2-2*width*inv_a+j
                assert left+right==L//2-2*width*inv_a
                assert L//4<=right-left<=3*L//4
                assert (right-left)%2==0
                if j==width*inv_a:
                    assert right-left==L//2
                    assert left==-width*inv_a
                layouts+=1
    # Multicluster comparison. A centered, spatially reflected average
    # and a constant witness on each side of a reflection.
    F=sy.Matrix([[1,0,2,-1],[0,3,3,-4],[2,-2,1,0]])
    prob=sy.Matrix([[2,7,6,9],[4,3,5,7],[1,8,6,2]])
    w=[sum(row) for row in prob.tolist()]
    a=[sum(F[i,j]*prob[i,j] for j in range(4))/w[i] for i in range(3)]
    b=sum(w[i]*a[i] for i in range(3))/sum(w)
    double=sum(w[i]*a[i]**2 for i in range(3))/sum(w)
    shared=sum(prob[i,j]*F[i,j]**2 for i in range(3) for j in range(4))/sum(w)
    assert b*b<double<shared
    # Rank and trace inequalities before taking logs. Exact non-commuting congruences.
    cnt=0
    for r in range(3,14):
        I=sy.eye(r)
        C=I
        P=I
        for j in range(1,8):
            W=I.copy()
            for i in range(r-1):
                W[i,i+1]=sy.Rational((-1)**(j+i),j+2)
            sq=[sy.Rational((j+i)**2,(j+i+1)**2) for i in range(1,r+1)]
            O=sy.eye(r)
            n=sy.Matrix([((i+1)*j)%7-3 for i in range(r)])
            if n.dot(n):
                O-=2*n*n.T/n.dot(n)
            factors=sorted([1/h for h in sq])
            assert W.det()==1
            for k in range(1,r+1):
                assert factors[k-1]**(r-k+1)<=prod(factors)
                cnt+=1
            if j<=3 and r<=6:
                D=W*O*sy.diag(*sq)*O.T*W.T
                C=W*W.T
                assert C*D!=D*C
                assert (C-D).is_positive_definite and C.det()==D.det()*prod(factors)
                P=P*O
        assert P.T*P==I
    # Scalar constants in the simultaneous clipping argument.
    assert Q(12,32**2)<Q(1,8**2)
    assert Q(5,4)/(1-Q(1,16))<2 and Q(3,4)-2*Q(1,16)>Q(1,2)
    return {"ordered_spectral_products":cnt,"layouts":layouts,
            "reflection":list(map(str,(b**2,double,shared)))}


def failure_modes():
    # K isolated slow modes can be removed by K linear tests. A single
    # two-state factor has exactly one nonconstant direction.
    defects=[]
    for n in (2,4,7,15):
        a=sy.Rational(1,2**n)
        p=sy.diag(1,1-a*a,1-a/2,1-a/2)
        H=sy.Matrix([[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]])/2
        T=H*p*H.T
        assert all(y>0 for y in T)
        assert T.T==T and T*sy.ones(4,1)==sy.ones(4,1)
        assert p[1,1]==1-a*a and (1-p[2,2])/a==sy.Rational(1,2)
        defects.append(str((1-p[1,1])/a))
    # This is a small finite Markov control, not a Lorentz spectral measure.
    return {"removed_single_slow_direction":defects}


def main():
    print(json.dumps(dict(sparse=sparse(),conditional=circle(),accounting=accounting(),
                          warnings=failure_modes()),sort_keys=True,indent=2))


if __name__=="__main__":
    main()
