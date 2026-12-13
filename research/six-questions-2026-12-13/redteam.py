"""Exact counterexample checks, all using normalized two-slice kernels."""
from fractions import Fraction as Q
from spectrum import require, root, product, outward, gram
from itertools import combinations
import json

def tr3(A):
    n=len(A)
    W=sum(sum(Q(x)**2 for x in row) for row in A)
    B=[[x/W for x in row] for row in gram(A)]
    u=sum(x*x for row in B for x in row)
    B2=product(B,B)
    v=sum(B2[i][j]*B[j][i] for i in range(n) for j in range(n))
    return u,v/u**2-1

def spike(n,h):
    x=Q(1,n**(h-1))
    k=n**h
    a=(1+(k-1)*x)/k
    b=(1-x)/k
    o=(k-1)*x*x
    t=(k-1)*(k-2)*x**3
    u=a*a+(k-1)*b*b
    E=(a**3+(k-1)*b**3)/u**2-1
    Mh=(a**h+(k-1)*b**h)*k**(h-1)
    z=(root(a*k,False)+(k-1)*root(b*k,False))/k
    require(E==(o+t-o**2)/(1+o)**2 and k*u==1+o,"triangle count")
    require(0<(1-z*z)/(1+z*z)<x,"signed loss")
    if h==3 and n>=100:
        require(E>Q(9,10) and o<Q(1,100),"unbounded triangle test")
    if h>3 and n>=100:
        require(1<Mh<3 and Q(9,10)<E*n**(h-3)<2,"growth exponent")
    return dict(n=n,h=h,k=k,off=o,tri=t,E=E,scaledMoment=Mh,
                posterior_loss_upper=(1-z*z)/(1+z*z))

def linegraph(j):
    n=j*(j-1)//2
    a=Q(4*(j-1),j*j)
    b=Q((j-2)**2,j*j*(j-1))
    u=a*a+(j-1)*b*b
    E=(a**3+(j-1)*b**3)/u**2-1
    chi=Q((j-2)**2,2*j*j)
    require(a+(j-1)*b==1 and E==a*(1-a)*(a-b)**2/u**2,"incidence spectrum")
    if j<=10:
        sets=list(map(set,combinations(range(j),2)))
        G=[[len(x&y) for y in sets] for x in sets]
        T=gram(G)
        require(len(G)==n and all(t==2*j for i,row in enumerate(T) for t in [row[i]]),"row norm")
        require(all(T[i][l]==(j-2)*G[i][l]+4 for i in range(n) for l in range(n)),"gram")
        require(chi==sum(Q(G[i][l]**2,2*j*n)*(1-Q(T[i][l],2*j))
                      for i in range(n) for l in range(n)),"true paired overlap")
        require((u,E)==tr3(G),"three moments")
    if j>=100000:
        require(35<E/u<37 and chi>Q(49,100),"unbounded rank barrier")
    return dict(vertices=j,letters=n,u=u,E=E,chi=chi,positive_loss_lower=chi/2)

def absolute():
    A=[[1+int(i==j) for i in range(3)] for j in range(3)]
    M=[[3*int(i==j)-1 for i in range(3)] for j in range(3)]
    b=1-sum(Q(x*x,18) for row in M for x in row if x>0)
    z=sum(Q(x*abs(x),18) for row in M for x in row)
    u,E=tr3(A)
    require(b==z==Q(1,3) and u==Q(8,9)**2+2*Q(1,18)**2,"sign")
    return dict(b=b,z=z,u=u,E=E)

def ternary(l):
    t=Q(1,l)
    a,b,c=t**4,t**2,t
    A=[[1+2*a,a,c+a],[a,1+2*a,c+a],[c+a,c+a,2*b+2*a]]
    # Projection onto the two-column span equals I - nn^*/(1+2t^2).
    g=[-c,-c,Q(1)]
    H=[[int(i==j)-g[i]*g[j]/(1+2*b) for j in range(3)] for i in range(3)]
    require(product(H,H)==H and sum(H[i][i] for i in range(3))==2,"trial")
    W=sum(x*x for row in A for x in row)
    coeff=Q()
    chi=Q()
    K=gram(A)
    for i in range(3):
        for j in range(3):
            p=A[i][j]**2/W
            q=H[i][j]**2/2
            if H[i][j]>0: coeff+=2*p*q/(p+q)
            chi+=p*(1-K[i][j]/root(K[i][i]*K[j][j],False))
    u,E=tr3(A)
    require(3<E/a<5 and 0<(1-coeff)/a<10 and chi/b>Q(1,4),"three-state orders")
    return dict(t=t,posterior_loss=1-coeff,E=E,chi_lower=chi,
                disjoint_loss_lower=chi/2)

def run():
    return outward(dict(spikes=[spike(n,h) for h in (3,4,5,8) for n in (10,100,1000)],
                overlap=[linegraph(j) for j in (4,5,6,8,100,1000,100000)],
                signs=absolute(),ternary=[ternary(l) for l in (10,100,1000,10000)]))

if __name__=="__main__": print(json.dumps(run(),indent=2,sort_keys=True))
