"""Small, exactly enumerable path laws. No Wilson gap or chain inference."""
from fractions import Fraction as F
from itertools import permutations, product
from math import exp, log, sqrt, sinh, expm1
from random import Random
import json
from transport import budget, envelope, three_circle

rnd=Random(13561339)
def unit(x):return [F(a,sum(x)) for a in x]
def mm(a,b):
    return [[sum(x*y for x,y in zip(r,s)) for s in zip(*b)] for r in a]
def power(a,n):
    z=a
    for _ in range(n-1):z=mm(z,a)
    return sum(z,[])

def bridge(A,B):
    # A strictly positive nonreversible middle kernel with circulating stationary flow.
    p,q=([rnd.randint(1,17) for _ in range(3)] for k in range(2))
    w=[A*t for t in unit(p)]
    u=[B*t for t in unit(q)]
    v=[(x+y)/2 for x,y in zip(w,u)]
    f,g,s=map(unit,(w,u,v))
    e=min(s)**2/3
    flow=[[s[i]*s[j]+e*(0,1,-1)[(j-i)%3] for j in range(3)] for i in range(3)]
    assert all(sum(row)==t for row,t in zip(flow,s))
    assert all(sum(col)==t for col,t in zip(zip(*flow),s))
    d=a=b=wrong=F(0)
    p=F(B,A+B)
    for i,j in product(range(3),repeat=2):
        P=f[i]*flow[i][j]/s[i]
        Q=g[j]*flow[i][j]/s[j]
        bad=g[j]*flow[j][i]/s[j]
        r=(v[i]/w[i])*(u[j]/v[j])
        assert A*r*P==B*Q and min(P,Q)>0
        a+=P*r/(1+r)
        b+=Q/(1+r)
        wrong+=bad/(1+r)
        d+=P*Q/((1-p)*P+p*Q)
    assert 0<d<=1 and a==p*d and b==(1-p)*d
    return a,b,wrong
def circles(T,h,l):
    S,L=power(T,h),power(T,l)
    zo=sum(i*i for i in S)*sum(i*i for i in L)
    zc=sum(i*j for i,j in zip(S,L))**2
    X=F(zo,zc)
    assert X>=1
    J=delta=a=b=bad=linear=F(0)
    for x,y in product(range(len(S)),repeat=2):
        A,B=S[x]*L[y],S[y]*L[x]
        p=F(B,A+B)
        m,n=F(A*A,zo),F(A*B,zc)
        J+=m*4*p*(1-p)
        linear+=m*2*p
        delta+=n*(1-2*p)**2
        x0,x1,y1=bridge(A,B)
        a+=m*x0
        b+=n*x1
        bad+=n*y1
    assert X*J==1+delta and 1<=X*J<=2 and X*linear==1
    assert 2*a<=linear and 2*b<=1 and three_circle(a,b)==X<=three_circle(a)
    return bad!=b

def sorting():
    n=5
    for _ in range(48):
        p,q=[unit([rnd.randint(1,20) for j in range(n)]) for k in range(2)]
        s=F(rnd.randint(1,5),rnd.randint(1,5))
        opt=sum(min(s*x,y/s) for x,y in zip(sorted(p),sorted(q)))
        assert opt==max(sum(min(s*x,y/s) for x,y in zip(p,t)) for t in permutations(q))
        lower=sum(min(x,y)*min(s*x,y/s) for x in p for y in q)
        assert lower<=opt<=min(s,1/s)
        assert lower>=sum(x*y*min(s,1/s)*min(x/y,y/x) for x in p for y in q)
def sharp():
    for k in range(1,201):
        n=1+k%11
        t=[rnd.uniform(-k/10,k/7) for j in range(n)]
        q=unit([rnd.randint(1,29) for j in range(n)])
        X=sum(a*exp(x) for a,x in zip(q,t))*sum(a*exp(-x) for a,x in zip(q,t))
        R,p=envelope(log(max(1,X)))
        if R:assert abs(sinh(R)/R/sqrt(X)-1)<2.e-13
        assert sum(float(a*b)*exp(-abs(x-y)) for a,x in zip(q,t) for b,y in zip(q,t))>=exp(p)-2.e-13
    assert envelope(0)==(0.,0.)
    for x in (1.e-12,.01,1,200,1.e4):
        R,p=envelope(x)
        assert R>0 and p<0 and abs(2*(R+log(-expm1(-2*R))-log(2*R))-x)<1.e-9
def pressure():
    for i in range(1,41):
        k=1+i%19
        f=unit([rnd.randint(1,40) for _ in range(5)])
        d=[rnd.randint(-i,i) for _ in range(5)]
        def G(t):return log(sum(p*exp(t*x) for p,x in zip(f,d)))
        e=sum((G(j/k)+G((j+1)/k))/2-G((j+.5)/k) for j in range(k))
        assert -1.e-12<=e<=(max(d)-min(d))/(4*k)+1.e-12
        assert (1-F(1,2*k))**(k-1)>=F(1,2)
def tracking():
    # Kernel = .5 independent refresh + .5 invariant circulant flow.
    num=count=0
    for k in (4,6,8):
        for repeat in range(4):
            d=[-k/8,rnd.uniform(-k/8,k/8),k/8]
            init=[rnd.randint(1,8) for _ in d]
            def node(i):
                a=[v*exp(i*w/k) for v,w in zip(init,d)]
                return [x/sum(a) for x in a],log(sum(a))
            xi,f0=node(0)
            K=[]
            work=chi=sigma=err=u=0.
            for i in range(k):
                p,f=node(i)
                if i:
                    j=min(p)**2/6
                    r=[[p[b]+j*(0,1,-1)[(b-a)%3]/p[a] for b in range(3)] for a in range(3)]
                    assert all(r[a][b]>=.5*p[b] for a,b in product(range(3),repeat=2))
                    rev=[[p[a]*r[a][b]/p[b] for a in range(3)] for b in range(3)]
                    assert max(abs(sum(row)-1) for row in rev)<1.e-13
                    K.append((r,rev))
                    xi=[sum(xi[a]*r[a][b] for a in range(3)) for b in range(3)]
                    q,g=node(i-1)
                    c2=sum((v-w)**2/w for v,w in zip(q,p))
                    assert abs(c2-expm1(f+node(i-2)[1]-2*g))<2.e-13
                    chi+=c2
                a=sum(x*w for x,w in zip(xi,d))
                b=sum(x*w for x,w in zip(p,d))
                var=sum(x*(w-b)**2 for x,w in zip(p,d))
                sigma+=var/k**2
                err+=sum((v-w)**2/w for v,w in zip(xi,p))
                u+=(a-b)**2/var
                work+=a/k
            q,f1=node(k)
            assert chi<1/3 and sigma<1/3 and u<=err+1.e-12 and err<49/108
            rel=f1-f0-work
            assert 0<=rel<23/36
            kl=aff=harm=0.
            t=1/(1+exp(f0-f1))
            for path in product(range(3),repeat=k):
                P,Q=node(0)[0][path[0]],q[path[-1]]
                for a,b,(r,rev) in zip(path,path[1:],K):
                    P*=r[a][b]
                    Q*=rev[b][a]
                assert abs(log(Q/P)+f1-f0-sum(d[x] for x in path)/k)<1.e-12
                kl+=P*log(P/Q)
                aff+=sqrt(P*Q)
                harm+=P*Q/((1-t)*P+t*Q)
                count+=1
            assert abs(kl-rel)<1.e-12 and harm+1.e-12>=aff**2>=exp(-rel)-1.e-12>.5
            num+=1
    return [num,count]
def trees():
    out=[]
    for beta,L,n in [(F('2.299188'),12,209),(F('2.510363'),6,30)]:
        z=budget(beta,L)
        assert F(z['raw_factor_upper'])**z['raw_power']<F(1,10**n)
        z['raw_less_than']=f'1e-{n}'
        out.append(z)
        for axis in range(3):
            # The links start at even sites and no two are opposite sides of one face.
            V=set(product(range(L),repeat=3))
            def shift(q,i):return tuple((t+(i==j))%L for j,t in enumerate(q))
            even={x for x in V if sum(x)%2==0}
            assert 2*len(even)==L**3
            assert all(shift(q,j) not in even for q in even for j in range(3) if j!=axis)
            edges=[e for q in even for e in ((q,0),(q,1),(shift(q,1),0),(shift(q,0),1))]
            assert len(set(edges))==len(edges)==2*L**3
    return out
def main():
    tables=wrong=paths=0
    for n in (2,3):
        for h,l in ((2,2),(2,3),(2,4),(3,5)):
            for j in range(3):
                b=[[rnd.randint(1,4) for i in range(n)] for k in range(n)]
                T=mm(b,list(zip(*b)))
                for i,row in enumerate(T):row[i]+=2
                wrong+=int(circles(T,h,l))
                paths+=n**4*9
                tables+=1
    assert wrong>0
    sorting()
    pressure()
    sharp()
    return dict(transfer_tables=tables,paths=paths,wrong_reverse_failures=wrong,
        sorting_instances=48,permutations_per_instance=120,
        envelope_numerical=200,pressure_numerical=40,collars=trees(),
        tracking_cases_and_paths_numerical=tracking())
if __name__=='__main__':print(json.dumps(main(),indent=2))
