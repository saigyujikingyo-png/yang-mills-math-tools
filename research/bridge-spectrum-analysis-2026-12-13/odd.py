"""Independent arithmetic for the conditional low-temperature power count."""
from itertools import combinations_with_replacement,product
from fractions import Fraction as F
from math import factorial,comb


def sign_changes(xs):
    count={}
    for x in xs:
        if x:
            count[abs(x)]=count.get(abs(x),0)+(1 if x>0 else -1)
    levels=[]
    y=0
    for k in sorted(count,reverse=True):
        y+=count[k]
        if y:
            levels.append(1 if y>0 else -1)
    return sum(a*b<0 for a,b in zip(levels,levels[1:]))


def longest(flags):
    # First element positive or freely assigned; 0 can have either sign.
    lo,hi=-10**6,-10**6
    for flag in flags:
        if flag<0:
            hi=max(hi,lo+1,0)
        elif flag>0:
            lo=max(lo,hi+1,0)
        else:
            lo,hi=max(lo,hi+1,0),max(hi,lo+1,0)
    return max(lo,hi)


def runs(bits):
    n=0
    while n<len(bits) and bits[n]==0:
        n+=1
    v=n
    i=n
    while i<len(bits):
        if bits[i]==1:
            i+=1
            continue
        j=i
        while i<len(bits) and bits[i]==0:
            i+=1
        v+=2*((i-j+1)//2)
    return v


def counts():
    n=0
    for k in range(1,10):
        for xs in combinations_with_replacement(range(-4,5),k):
            sc=sign_changes(xs)
            assert sc<=(k-1)//2
            sums=[sum(x**j for x in xs) for j in range(1,20,2)]
            if any(sums):
                signs=[(v>0)-(v<0) for v in sums]
                assert longest(signs)<=sc,(xs,sums)
            n+=1
    return n


def parity():
    # Exact Newton laws allowing signs. Example with one exceptional odd order.
    v=(22,13,8,-21,-16)
    assert sum(v)>0 and sum(i**3 for i in v)==0 and 22**5>21**5+16**5
    # A pair of consecutive exceptional orders at k=5 by the intermediate value theorem.
    lo,hi=F(3,5),F(61,100)
    f=lambda x:(1+2*x**5)**3-8*(F(1,2)+x**3)**5
    assert f(lo)>0 and f(hi)<0
    assert 1+2*lo>2 and 2**3*(F(1,2)+hi**3)**7<1
    # k=2 power-sum identity at each pair and each order.
    n=0
    for a,b in product(range(-5,6),repeat=2):
        for j in range(1,22):
            x,y=a+b,a*a+b*b
            rhs=sum(comb(j,2*r)*x**(j-2*r)*(2*y-x*x)**r for r in range(1+j//2))
            assert rhs==(a**j+b**j)*2**(j-1)
            n+=1
    return n


def power_identity():
    # Clearing factorial ratios on a putative extremal ray p/q gives
    # distinct degrees qd+(p-q)i, inconsistent with a leading monic term.
    n=0
    for p in range(2,18):
        for q in range(1,p):
            for d in range(1,9):
                assert q*d+(p-q)*d==p*d
                for i in range(d+1):
                    assert q*d+(p-q)*i==p*i+(q*d-q*i)
                    j=4
                    left=F(factorial(p*(j+i))*factorial(q*(j+d)),
                           factorial(q*(j+i))*factorial(p*j))
                    from math import prod
                    right=prod(p*j+x for x in range(1,p*i+1))*prod(
                        q*j+x for x in range(q*i+1,q*d+1))
                    assert right==left
                    n+=1
    return n


def verify():
    trials=0
    for n in range(1,14):
        for flags in product((0,1),repeat=n-1):
            row=flags+(1,)
            assert runs(row)==longest(row)
            trials+=1
    return dict(root_lists=counts(),run_checks=trials,two_roots=parity(),
                ray_checks=power_identity(),one_hole=[22,13,8,-21,-16],
                two_holes=[3,5])


if __name__=='__main__':
    print(verify())
