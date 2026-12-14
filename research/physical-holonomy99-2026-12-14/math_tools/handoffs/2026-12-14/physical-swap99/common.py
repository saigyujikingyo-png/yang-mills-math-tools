"""Exact checks for the common-submeasure estimates and cut threshold."""
from fractions import Fraction as F
from math import comb
from itertools import product


def threshold(k,d,h):
    ep=F(1,d**(2*k))
    a,b,c=(1+2*ep)**h,(F(1,k)+ep)**h,ep**h
    den=a*a+k*(d-1)*b*b+(d**k-1-k*(d-1))*c*c
    probs=[]
    pc=[]
    for j in range(k+1):
        base=F(comb(k,j)*(d-1)**(k-j),d**k)
        t=a+(b-c)*(d*j-k)+c*(d**k*int(j==k)-1)
        assert t>0
        p=base*t*t/den
        probs.append(p)
        pc.append(F(j,k)*min(p,base*d))
    assert sum(probs)==1
    hit=sum(pc)
    mass=F(a*a+(d-1)*b*b,den)
    if hit>F(1,k):
        gamma=hit*(k*hit-1)/(k-1)
        assert gamma<=sum(probs[2:]) and gamma**4<=a*a/den
    return hit,mass,a*a/den,probs[1]


def exact_coverage():
    checks=0
    for k in range(2,6):
        for rates in product([F(0),F(1,5),F(2,7),F(1,2),F(1)],repeat=k):
            c=sum(rates)/k
            lhs=sum(x*y for i,x in enumerate(rates) for y in rates[:i])/comb(k,2)
            assert lhs>=c*(k*c-1)/(k-1)
            checks+=1
    return checks


def product_prediction(t,n):
    # T_ij is a symmetric integer positive matrix, X and Y have two
    # equal coordinate factors. Build predictions using a single factor.
    d=n*n
    den=sum(u*u for row in t for u in row)
    rows=[sum(x*x for x in row) for row in t]
    pi=[[F(x*x,den) for x in row] for row in t]
    pred=[]
    info=[]
    for labels in ([i//n for i in range(d)],[i%n for i in range(d)]):
        groups=[[i for i in range(d) if labels[i]==u] for u in range(n)]
        mass=[sum(rows[i] for i in v) for v in groups]
        joint=[[sum(t[i][j]**2 for i in v) for j in range(d)] for v in groups]
        q=[[F(rows[i]*joint[labels[i]][j],den*mass[labels[i]]) for j in range(d)] for i in range(d)]
        assert sum(map(sum,q))==1
        pred.append(q)
        info.append(mass)
    def overlap(q):
        return sum(min(a,b) for r,s in zip(pi,q) for a,b in zip(r,s))
    c=sum(map(overlap,pred))/2
    g=sum(min(pi[i][j],pred[0][i][j])*min(pi[i][j],pred[1][i][j])/pi[i][j]
          for i in range(d) for j in range(d))
    assert g>=c*(2*c-1)
    # For this family, the common row sum is the Perron value.
    assert len(set(map(sum,t)))==1
    lam=F(sum(t[0])**2,den)
    cap=max(F(rows[i]*den,info[0][i//n]*info[1][i%n]) for i in range(d))
    assert cap>=1 and lam*cap>=g**4
    return int(g*10**6),int(lam*10**6),c>F(1,2)


def stability():
    # Exact subnormalized diagonal and off-diagonal slices, including
    # report cells which are absent under one of the two laws.
    key=list(product(range(2),repeat=4))
    def law(n):
        data=[(a+2*c+3*b+5*d+n*(1+a+b))%11 if n%3 or a!=b else 0
              for a,c,b,d in key]
        return {k:F(v,sum(data)) for k,v in zip(key,data)}
    def predict(v):
        q={}
        for a,c,b,d in key:
            u=sum(v[a,c,b,j] for j in range(2))
            w=sum(v[a,j,b,d] for j in range(2))
            r=sum(v[a,i,b,j] for i,j in product(range(2),repeat=2))
            q[a,c,b,d]=u*w/r if r else F()
        return q
    tv=lambda a,b:sum(abs(a[k]-b[k]) for k in key)/2
    def score(v,q,w):
        a=sum(min(v[k],w*q[k]) for k in key)
        b=sum(v[k]*w*q[k]/(v[k]+w*q[k]) for k in key if v[k]+q[k])
        return a,b
    count=0
    for n in range(12):
        v=law(n)
        for m in range(12):
            u=law(m)
            p,q=predict(v),predict(u)
            e=tv(v,u)
            assert sum(p.values())==sum(q.values())==1 and tv(p,q)<=3*e
            for w in (1,2,7):
                a,b=score(v,p,w)
                c,d=score(u,q,w)
                assert max(abs(a-c),abs(b-d))<=(1+3*w)*e
                count+=1
    return count


def run():
    results=[]
    for k in (2,3,6):
        for h in (1,2,5):
            a,b,c,d=threshold(k,10**12,h)
            assert abs(a-F(1,k))<F(1,1000) and abs(b-F(1,k))<F(1,1000)
            assert d>F(999,1000) and c<F(1,1000)
            results.append(int(a*10**6))
    n=3
    test=[]
    for s in (1,2,4,8):
        t=[[1+int(i==j)*s+2*int(i%n==j%n)+2*int(i//n==j//n)
            for i in range(n*n)] for j in range(n*n)]
        test.append(list(product_prediction(t,n)))
    return dict(stability=stability(),bernoulli=exact_coverage(),threshold=results,common=test)


if __name__=='__main__':
    print(run())



def sharp_powers():
    # Exact common masses for the two examples. The first test allows a
    # biased X-marginal, the second uses the actual posterior predictor.
    checked=0
    for d in range(2,55):
        g=F(1,d)
        diag=F(1,d**4)
        common=d**3*min(diag,F(1,d**3)*F(1,d))
        assert common==g and g**4==diag
        t=1-g+g*g
        pred=g*g
        c=min(t,pred)+(d-1)*min(g*g,pred)
        assert c==g
        assert t>g*g and 1<=(1-g)*2 and t<=1
        # sqrt(t) >= g and <= 1 give the exact interval for lambda/g^3.
        assert g**3*(g+1-g)**2==g**3 and g**3*(2-g)**2<=4*g**3
        checked+=2
    return checked

