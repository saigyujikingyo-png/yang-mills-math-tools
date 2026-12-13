"""RACE and MEETING. Exact point-process partitions and true 3D finite Wilson examples."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product as choices
from spectrum import require, root, product, outward
from z2 import lattice, norm2, square
from meeting import predict
import json

def objective(A):
    n=len(A)
    require(n>0 and all(len(row)==n for row in A),"nonempty square")
    require(all(type(x)==int and x>=0 and x==A[j][i] for i,r in enumerate(A)
                for j,x in enumerate(r)),"symmetric nonnegative integers")
    B=square(A)
    Z=norm2(A)
    W=[B[i][i] for i in range(n)]
    require(min(W)>0,"positive marginal")
    P=[[F(x*x,m) for x in row] for row,m in zip(A,W,strict=True)]
    chi2=F(0)
    l=F(0);u=F(0)
    for i,r in enumerate(A):
        for j,x in enumerate(r):
            w=F(x*x,Z)
            a=W[i]*W[j]
            chi2+=w*(1-F(B[i][j]**2,a))
            b=F(B[i][j])
            l+=w*(1-b/root(a,False))
            u+=w*(1-b/root(a))
    return P,W,Z,max(F(0),l),max(F(0),u),chi2,F(norm2(B),Z*Z)

def labels(M):
    """Rate of every set of rows taking the same shared Poisson point."""
    rates={}
    for col in zip(*M,strict=True):
        prev=F(0)
        for h in sorted(set(col)-{F(0)}):
            key=sum(1<<i for i,r in enumerate(col) if r>=h)
            rates[key]=rates.get(key,0)+h-prev
            prev=h
    require(all(sum(h for a,h in rates.items() if a>>i&1)==1
                for i in range(len(M))),"one hit per marginal")
    return rates

def tv(p,q):
    return sum(abs(x-y) for x,y in zip(p,q,strict=True))/2

def small(A):
    P,W,Z,cl,ch,chi2,u=objective(A)
    n=len(A)
    require(n<=9,"partition budget")
    Q=product(P,P)
    rates=labels(Q)

    @lru_cache(None)
    def group(U):
        I=[i for i in range(n) if U>>i&1]
        m=sum(W[i] for i in I)
        internal=sum(A[i][j]**2 for i in I for j in I)
        source=L=F(0)
        for i in I:
            y=sum(root(W[j],False)*A[i][j] for j in I)
            source+=root(W[i],False)*y
            L+=y*y
        # ||B_i f_i||^2, Aff(p_i, pi_i²*m_i), each enclosed from below
        x=L/(Z*m)
        a=source/root(Z*m)
        return F(m-internal,Z),F(internal,Z)-x,a,x*x

    @lru_cache(None)
    def rec(unseen):
        if not unseen:return [F(0)]*5
        e=[F(0)]*5
        den=F(0)
        for hit,h in rates.items():
            G=unseen&hit
            if not G:continue
            values=(*group(G),F(1))
            r=rec(unseen^G)
            den+=h
            for j in range(5):e[j]+=h*(values[j]+r[j])
        require(den>0,"recursive hit")
        return [x/den for x in e]
    eps,v,aff,gate,count=rec((1<<n)-1)
    alt=joint_tv=F(0)
    for i,row in enumerate(A):
        for j,x in enumerate(row):
            s=tv(Q[i],Q[j])
            alt+=F(x*x,Z)*2*s/(1+s)
            joint_tv+=F(x*x,Z)*s
    require(eps==alt and joint_tv<=5*ch and eps<=10*ch,"edge flux")
    # A non-exact square root of Z*m in the affinity can spend 10^-34.
    tol=F(1,10**28)
    require(v<=4*ch+tol and 1-aff<=18*ch+tol and gate<=u,"row variance")
    require(0<=eps<=1 and 1<=count<=n and v>=0,"group losses")
    return dict(n=n,chi_hi=ch,cut=eps,variance_hi=v,aff_lo=aff,purity=u,
                projected_lo=gate,mean_labels=count,states=rec.cache_info().currsize)

def meet(A,maxstep=2):
    P,W,Z,cl,ch,chi2,u=objective(A)
    n=len(W);ms=[]
    K=square(A)
    T=P
    for j in range(1,maxstep+1):
        # t_j is TV of (X0,Xj) from two independent stationary starts.
        # y_j is the meeting probability under maximal coupling of P^j_x with pi.
        t=acc=F(0)
        for i in range(n):
            for k in range(n):
                val=F(W[i],Z)*T[i][k]
                t+=abs(val-F(W[i]*W[k],Z**2))/2
                acc+=val*F(K[i][k]**2,W[i]*W[k])
        h=1-acc
        require(0<=chi2<=h<=j*chi2 and h<=1-u,"ordered positive correlation")
        require(1-t-h<=u and 1-t-j*chi2<=u,"meeting")
        # Exact lower bound for compatible feature power, from Jensen.
        if u<1:
            cap=(1-u)*(1-(1-chi2/(1-u))**j)
            require(h<=cap,"tangent")
        x=predict(1-chi2,1-t,j)["jensen_lower"]
        require(1-t-j*chi2<=x<=u,"Jensen gate")
        ms.append(dict(j=j,meeting=1-t,cost=h,lower=1-t-h,jensen_lower=x,
                       first_step_lower=1-t-j*chi2))
        if j<maxstep:T=product(T,P)
    return dict(u=u,chi_hi=ch,chi2=chi2,rows=ms)

def run():
    systems=[
       [[4,1,1],[1,4,1],[1,1,4]],
       [[8,1,0],[1,2,1],[0,1,8]],
       [[7,7,1,0],[7,8,0,1],[1,0,12,12],[0,1,12,13]],
       [[3,0,0,0],[0,4,4,0],[0,4,4,0],[0,0,0,5]],
       [[0,1],[1,0]]]
    fixed=[small(x) for x in systems]
    # Exhaustive symmetric 3 by 3 entries 0,1,2 above diagonal and positive diagonals.
    count=0
    for a,b,c in choices((1,2),repeat=3):
        for d,e,f in choices(range(3),repeat=3):
            small([[a,d,e],[d,b,f],[e,f,c]])
            count+=1
    wilson=[]
    for y in (2,3,5,15,64):
        T,_=lattice(2,y)
        A=T
        for half in (1,2,4,8):
            v=meet(A)
            if half<8:A=square(A)
            wilson.append(dict(y=y,n=2*half,**v))
    return outward(dict(race=fixed,additional_cases=count,wilson=wilson))

if __name__=="__main__":
    print(json.dumps(run(),indent=2,sort_keys=True))
