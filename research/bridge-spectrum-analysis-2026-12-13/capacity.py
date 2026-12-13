"""Tensor powers of the symmetric binary model via n+1 Hamming shells.
Certified logarithms and exponentials. No enumeration of 4**n pairs.
"""
from fractions import Fraction as F
from math import factorial,comb
from boundcore import log_pos,require


def log(x):
    x=F(x)
    if x<1:
        a,b=log_pos(1/x)
        return -b,-a
    return log_pos(x)


def log_min(x):
    return log(x)[0]


def log_max(x):
    return log(x)[1]


def expminus(x,upper):
    require(0<=x<=2)
    m=10**24
    u=F((x*m)//1 if upper else -((-x*m)//1),m)
    return sum((-u)**i/factorial(i) for i in range(31 if upper else 30))


def show(v):
    a,b=v
    L=10**14
    require(0<=a<=b and b-a<F(1,L))
    return [a*L//1,-((-b*L)//1)]


def finite(n,c):
    # E[d]=c^(-n). q=1/10, rows and columns uniform.
    l9,h9=log(9)
    total=10**n
    mass=[comb(n,k)*9**(n-k) for k in range(n+1)]
    assert sum(mass)==total
    budget=F(total,c**n)
    # a <= real cutoff < a+1.
    tail=s=0
    for a in range(n-1,-1,-1):
        tail+=mass[a+1]
        s+=tail
        if s*l9>=budget:
            break
    require((s-tail)*h9<budget<=s*l9)
    xlo=(budget-(s-tail)*h9)/(2*tail)
    xhi=(budget-(s-tail)*l9)/(2*tail)
    require(0<=xlo<=xhi<=2)
    head=sum(comb(n,k)*3**(n-k) for k in range(a+1))
    coeff=F(tail,3**(n-a-1))
    low=head+coeff*expminus(xhi,False)
    high=head+coeff*expminus(xlo,True)
    # -2 log of the optimal root spectral norm per factor.
    z=show((log_min(20**n/high**2)/n,log_max(20**n/low**2)/n))
    return {"n":n,"cutoff_integer":a,"per_copy":z}


def costs(q):
    d,i=[],[]
    for l in (log_min,log_max):
        d.append(q*l(10*q)+(1-q)*l(F(10,9)*(1-q)))
        i.append(q*l(2*q)+(1-q)*l(2*(1-q)))
    return d,[a+b for a,b in zip(d,i)]


def frontier(c):
    a,b=F(1,10),F(1,4)
    l,h=log(c)
    if c==1:
        b=a
    elif l>costs(b)[0][1]:
        a=b
    else:
        for _ in range(60):
            x=(a+b)/2
            d,_=costs(x)
            if d[1]<l:
                a=x
            else:
                require(d[0]>h)
                b=x
    return show((costs(b)[1][0],costs(a)[1][1]))


def verify():
    rows=[]
    for c in (F(1),F(51,50),F(6,5)):
        rows.append(dict(base=str(c),finite=[finite(n,c) for n in [8,16,64,256,1024]],
                         limit=frontier(c)))
    assert rows[0]["limit"][0]>rows[1]["limit"][1]>rows[2]["limit"][1]
    for x,y in zip(rows,rows[1:]):
        for i,j in zip(x["finite"],y["finite"]):
            assert i["per_copy"][0]>j["per_copy"][1]
    assert rows[-1]["limit"]==show(log(F(5,4)))
    return rows


if __name__=="__main__":
    import json
    print(json.dumps(verify()))
