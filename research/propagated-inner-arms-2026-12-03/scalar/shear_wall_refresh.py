"""Exact tests for the two-slice tensor inequality and both finite buffers."""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod, isqrt
import json

def transpose(m):
    return list(zip(*m))

def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in transpose(b)] for row in a]

def sub(a,b):
    return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]

def mul(a,c):
    return [[c*x for x in r] for r in a]

def kron(a,b):
    return [[x*y for x in row for y in row2] for row in a for row2 in b]

def diag(w):
    return [[v if i==j else F() for j in range(len(w))] for i,v in enumerate(w)]

def psd(a):
    assert a == [list(c) for c in transpose(a)]
    while a:
        h=a[0][0]
        assert h>=0
        if not h:
            assert not any(a[0])
            a=[row[1:] for row in a[1:]]
        else:
            a=[[v-x*y/h for y,v in zip(a[0][1:],row[1:])] for x,row in zip(a[0][1:],a[1:])]

def power(p,n):
    a=diag([F(1)]*len(p))
    for _ in range(n):
        a=mm(a,p)
    return a

def test(qform,n,m):
    h=mm(qform,transpose(qform))
    z=sum(map(sum,h))
    pi=[F(sum(row),z) for row in h]
    p=[[F(x,sum(row)) for x in row] for row in h]
    d=diag(pi)
    states=range(len(pi))
    paths=list(product(states,repeat=n+1))
    mass={x:pi[x[0]]*prod(p[a][b] for a,b in zip(x,x[1:])) for x in paths}
    assert sum(mass.values())==1
    joint=mm(d,power(p,n))
    q=power(p,m)
    pins=mm(d,power(p,2*m+n))
    ratio=max(q[i][j]*q[k][l]/q[i][l]/q[k][j] for i,j,k,l in product(states,repeat=4))
    r=F(isqrt((ratio.numerator*10**16-1)//ratio.denominator)+1,10**8)
    assert r*r>=ratio
    lo=(4*r/(1+r)**2)**2
    hi=((1+ratio)**2/(4*ratio))**2
    xy=list(product(states,repeat=2))
    share={(a,b,c,e):sum(q[a][i]*q[b][j]*q[c][i]*q[e][j]/pins[i][j] for i,j in xy)
           for (a,b),(c,e) in product(xy,repeat=2)}
    assert min(share.values()) >= lo and max(share.values()) <= hi
    As=[diag([F(0)]*len(pi)) for _ in range(3)]
    pn=power(p,n)
    for x,y in product(paths,repeat=2):
        a,c=x[0],y[0]
        if a==c:
            continue
        b,e=x[-1],y[-1]
        def t(k,i,j,u,v):
            same,cross=k[i][j]*k[u][v],k[i][v]*k[u][j]
            return abs(same-cross)/(same+cross)
        unpin=mass[x]*mass[y]
        rate=1-prod(t(p,*v) for v in zip(x,x[1:],y,y[1:]))
        for A,w in zip(As,[rate,rate*share[a,b,c,e],1-t(pn,a,b,c,e)]):
            A[a][a]+=unpin*w
            A[a][c]-=unpin*w
    a,b,e=As
    for x in As:
        psd(x)
        psd(sub(d,x))
        psd(sub(sub(d,x),joint))
    psd(sub(e,a))
    psd(sub(b,mul(a,lo)))
    psd(sub(mul(a,hi),b))
    def layer(k):
        return [[x/v for x in row] for v,row in zip(pi,k)]
    neq=mm(layer(a),layer(b))!=mm(layer(b),layer(a))
    return d,joint,a,b,lo,hi,neq

def tensor():
    models=[[[5,1,2],[1,2,3],[3,1,1]],[[5,1,1],[1,5,1],[2,1,4]],[[4,1],[1,2]]]
    count=noncommuting=0
    for n,m in product((1,2),(1,2,4)):
        results=[test(v,n,m) for v in models]
        noncommuting+=sum(x[-1] for x in results)
        for l,r in product(results,repeat=2):
            d,j,a,b,c,C,_=l
            e,k,u,v,t,T,_=r
            ident=kron(d,e)
            free=sub(ident,kron(sub(d,a),sub(e,u)))
            pinned=sub(ident,kron(sub(d,b),sub(e,v)))
            for x in (free,pinned):
                psd(sub(sub(ident,kron(j,k)),x))
            psd(sub(pinned,mul(free,min(c,t))))
            psd(sub(mul(free,max(C,T)),pinned))
            # Prefix expansion in the order first factor then second.
            weights=[sum(row) for row in e]
            avg=[[x*y for y in weights] for x in weights]
            psd(sub(sub(free,kron(a,avg)),kron(d,u)))
            count+=1
    assert noncommuting>0
    return count,noncommuting

def sumexp(x,k):
    return sum(x**j/factorial(j) for j in range(k+1))

def expupper(x,k):
    assert x<k+2
    return sumexp(x,k)+x**(k+1)/factorial(k+1)/(1-x/(k+2))

def zlower(x,k):
    return sum((x/2)**(2*j)/(factorial(j)*factorial(j+1)) for j in range(k+1))

def zupper(x,k):
    u=(x/2)**2
    r=u/((k+2)*(k+3))
    assert r<1
    return zlower(x,k)+u**(k+1)/(factorial(k+1)*factorial(k+2))/(1-r)

def up(x,scale):
    return -(-x*scale//1)

def coefficients(beta):
    Z=zupper(2*beta,30)
    q=(Z-1)/(Z+1)
    rows={}
    for m in (4,8,16,24,32,48):
        a=q**m
        rows[m]=[(1-a)**2*10**9//1,up(((1+a)/(1-a))**4,10**9)]
    b=10*beta
    epsilon=expupper(b,64)/sumexp(b,64)-1
    D=expupper(6*beta,72)/zlower(6*beta,30)/(1-epsilon)**2
    assert D<76
    fail=121*epsilon+120*F(75,76)**2048
    assert fail<F(4,10**9)
    return dict(buffer_times_1e9=rows,haar_cap_times_1e6=up(D,10**6),
                per_column_failure_times_1e12=up(fail,10**12))

def moment(indices):
    if any(v%2 for v in indices):
        return F(0)
    n=sum(indices)//2
    return F(prod(prod(range(1,v,2)) for v in indices), 2**n*factorial(n+1))

def haar():
    # Independent exact check for an integrated single interior site with two forces.
    # Expand via four-coordinate moments vs first rotating the source to its axis.
    from collections import defaultdict
    def factor(k,t,h):
        one={(0,0,0,0):F(1)}
        term=one
        total=defaultdict(F,one)
        for i in range(1,k+1):
            new=defaultdict(F)
            for x,c in term.items():
                new[x]+=c*t/i
                for j,a in enumerate(h):
                    y=list(x)
                    y[j]+=1
                    new[tuple(y)]+=c*a/i
            for x,c in new.items():
                total[x]+=c
            term=new
        return total
    a=[F(3,5),F(4,5),0,0]
    b=[F(1,2),F(1,2),F(1,2),F(1,2)]
    for k in range(1,7):
        first,second=factor(k,1,a),factor(k,1,b)
        val=sum(c*d*moment([i+j for i,j in zip(x,y)]) for x,c in first.items() for y,d in second.items())
        # coefficients of exp(s+t) Z(s*a+t*b) at (1,1), truncated separately
        c=F(0)
        for j in range(k+1):
            for x in range(j+1):
                for y in range(j-x+1):
                    z=j-x-y
                    u,v=2*x+z,2*y+z
                    if max(u,v)>k:
                        continue
                    c+=F(7,5)**z/(4**j*factorial(j+1)*factorial(x)*factorial(y)*factorial(z))*sumexp(F(1),k-u)*sumexp(F(1),k-v)
        assert c==val
    return 6

def main():
    count,neq=tensor()
    for q in (F(0),F(1,4),F(3,4),F(999,1000)):
        assert (1+q*q)/2*2*q/(1+q*q)==q
    data=dict(tensor_cases=count,noncommuting_single_column_cases=neq,haar_cases=haar(),
              product_energy=str(1-F(1,4)*F(3,4)),illegal_sum='1',rare_response='1',
              couplings={b:coefficients(F(b)) for b in ['2.299188','2.510363']})
    print(json.dumps(data,indent=2))

if __name__=='__main__':
    main()
