"""Independent rational checks of shifted Grams, sparse traces and conditional prices."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
import json

def invdet(A):
    n=len(A)
    aug=[list(row)+[Q(i==j) for j in range(n)] for i,row in enumerate(A)]
    det=Q(1)
    for i in range(n):
        s=aug[i][i]
        assert s>0
        det*=s
        aug[i]=[x/s for x in aug[i]]
        for j in range(n):
            if j!=i:
                z=aug[j][i]
                aug[j]=[x-z*y for x,y in zip(aug[j],aug[i])]
    return [row[n:] for row in aug],det

def gram(C,J,r=0):
    return [[C(i+j+r) for j in J] for i in J]

def trace(C,J,r):
    g=gram(C,J,r)
    gi,_=invdet(g)
    return sum(gi[l][j]*C(i+k+r+1) for l,i in enumerate(J) for j,k in enumerate(J))

def traces():
    done=0
    uniform=lambda j:Q(1,j+1)
    rn=lambda j:Q(1,2**(j+1)-1)
    atoms=lambda j:sum(Q(i,10)**j for i in range(10))/10
    for C in (uniform,rn,atoms):
        for r in (0,1):
            prior=Q(1)
            hs=[]
            for n in range(1,8):
                d=invdet(gram(C,range(n),r))[1]
                hs.append(d/prior)
                prior=d
                t=trace(C,range(n),r)
                if C==rn:assert t<1
                if n>1:assert (t/(n-1))**(2*(n-1))>=hs[-1]/hs[0]
                if r==0 and C==uniform:
                    assert t==Q(n,2)
                    assert hs[-1]==Q(1,(2*n-1)*comb(2*n-2,n-1)**2)
                if n<=5:
                    for J in combinations(range(8),n):
                        assert trace(C,J,r)>=t
                        done+=1
    for n in range(1,11):
        vals=[Q(1)]
        for i in range(1,n+1):
            vals=[u-v/2**i for u,v in zip([Q(0)]+vals,vals+[Q(0)])]
        sq=sum(a*b*rn(i+j) for i,a in enumerate(vals) for j,b in enumerate(vals))
        assert 0<sq<=Q(1,2**(n*(n+1)))
    return done

def det(C,k):
    return C(k)*C(k+2)-C(k+1)**2

def lag(C,n):
    d0,d1,d2=[det(C,2*n-2+i) for i in range(3)]
    a,b=C(2*n-1)/C(2*n),C(2*n+1)/C(2*n)
    u2=C(2*n-2)-2*a*C(2*n-1)+a*a*C(2*n)
    r2=C(2*n+2)-2*b*C(2*n+1)+b*b*C(2*n)
    cross=C(2*n)-a*C(2*n+1)-b*C(2*n-1)+a*b*C(2*n)
    J=C(n)*C(2*n+1)-C(n+1)*C(2*n)
    assert u2*C(2*n)==d0 and r2*C(2*n)==d2 and cross*C(2*n)==-d1
    assert J>=n*d1
    assert (b*C(n)-C(n+1))*C(2*n)==J
    eta=cross**2/(u2*r2)
    assert eta==d1**2/(d0*d2) and 0<eta<=1
    bare=(b*C(n)-C(n+1))**2/r2
    low=det(C,1)/C(2)
    assert bare>=n*n*low**(2*n-1)
    qx=(C(2*n-1)-2*a*C(2*n)+a*a*C(2*n+1))/u2
    qy=(C(2*n+3)-2*b*C(2*n+2)+b*b*C(2*n+1))/r2
    assert (qx-qy)**2<=1-eta
    return J,eta,bare

def previous():
    tests=old=0
    for B in (Q(1),Q(3,5)):
        C=lambda j:B**j/(j+1)
        for n in list(range(1,50))+[100,500,1000]:
            J,eta,bare=lag(C,n)
            assert bare==Q(n*n*(2*n+3),(n+1)**2*(n+2)**2)
            tests+=1
    for W in product(range(1,4),repeat=3):
        points=[Q(1,7),Q(3,7),Q(6,7)]
        tab=[sum(w*x**k for x,w in zip(points,W))/sum(W) for k in range(46)]
        C=tab.__getitem__
        prod=Q(1)
        for n in range(1,14):
            J,e,bare=lag(C,n)
            prod*=e
            assert prod*det(C,0)*det(C,2*n)>=det(C,1)*det(C,2*n-1)
            # Old overlap moves all three columns. Check only genuine PSD extensions.
            for i,j,k in product((-1,1),repeat=3):
                t=J/8
                H=gram(C,[0,n,n+1])
                A=[[x-t*u*v for x,v in zip(row,(i,j,k))] for row,u in zip(H,(i,j,k))]
                if A[0][0]*A[1][1]<=A[1][0]**2:continue
                if ((A[0][0]*A[1][1]-A[0][1]**2)*(A[2][2]*A[1][1]-A[2][1]**2)
                    <(A[0][2]*A[1][1]-A[0][1]*A[2][1])**2):continue
                jp=A[0][1]*A[1][2]-A[0][2]*A[1][1]
                rp=A[2][2]-A[1][2]**2/A[1][1]
                assert jp>=J/2 and (jp/A[1][1])**2/rp>=bare/4
                old+=1
            tests+=1
    for p in (Q(1,2),Q(3,7)):
        C=lambda j:p*Q(3,4)**j+(1-p)*Q(1,4)**j
        for n in range(1,19):
            assert lag(C,n)[1]==1
            tests+=1
    assert 2**(4*1021)>12672*2**4070 and 2**(4*1001)>12672*2**3987
    return tests,old

def run():
    a,b=previous()
    return dict(sparse=traces(),adjacent=a,old_checks=b,
                uniform_n1000=str(Q(10**6*2003,(1001*1002)**2)),
                two_point_score="1",polar_nodes="2^(-j)",polar_trace_upper="1",
                old_distance_bits=[1021,1001])

if __name__=="__main__":
    print(json.dumps(run(),indent=2))
