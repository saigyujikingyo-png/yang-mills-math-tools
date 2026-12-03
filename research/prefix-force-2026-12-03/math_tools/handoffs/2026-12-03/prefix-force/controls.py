"""Exact independent checks of adapted witnesses and two-wall posterior accounting."""
from fractions import Fraction as F
from itertools import product,permutations
from math import prod,comb,factorial
import json

def martingale():
    signs=(-1,1); space=list(product(signs,repeat=4))
    prob=[F(1,2),F(2,7),F(2,3),F(3,5)]
    mass={x:prod(p if u>0 else 1-p for p,u in zip(prob,x)) for x in space}
    count=0
    vals=[]
    for order in permutations(range(4)):
        for theta in (F(0),F(1,2),F(7,8)):
            total=F(0);linear=F(0);gini=F(0)
            def f(x):return x[0]*x[1]-2*x[2]*x[3]+x[0]*x[2]*x[3]+x[1]
            def fix(x,i,t):return x[:i]+(t,)+x[i+1:]
            for a,i in enumerate(order):
                prev=order[:a]
                def cond(x):
                    y=[z for z in space if all(z[k]==x[k] for k in order[:a+1])]
                    return sum(f(z)*mass[z] for z in y)/sum(mass[z] for z in y)
                expected={x:cond(x) for x in space}
                m=prob[i]
                pair=response=branch=F(0)
                for x,w in mass.items():
                    d=expected[fix(x,i,1)]-expected[fix(x,i,-1)]
                    pair+=w*2*m*(1-m)*abs(d)
                    h=(x[i]-(2*m-1))*prod(x[k] for k in prev)/2
                    response+=w*f(x)*h
                    k=theta*int(x[i]>0)+(1-theta)*m
                    branch+=w*2*k*(1-k)*abs(d)
                assert branch==(1-theta**2)*pair and abs(response)<=pair
                total+=pair**2;linear+=response**2;gini+=branch**2
            assert gini<=total and linear<=total
            vals.append(total);count+=1
    # A product of four fair signs has just one nonzero increment.
    f=lambda x:prod(x)
    cheating=sum((sum(abs(f(x)-f(fix(x,j,t))) for x in space for t in signs)*F(1,32))**2
                 for j in range(4))
    assert cheating==4
    # In a positive stationary two-state chain the raw forward force is a contact.
    rev=[]
    for q in [F(1,4),F(3,5),F(7,8)]:
        calc=[F(0)]*5
        for a,x,b in product(signs,repeat=3):
            p=(1+q*x*a)*(1+q*x*b)/8
            s=x-q*(a+b)/(1+q*q);r=x-2*q*a/(1+q*q)
            for i,v in enumerate([q*x*s,b*r,b*s,b*(r-s),a*r]):calc[i]+=p*v
        v=q*(1-q*q)/(1+q*q)
        assert calc==[v,v,0,v,-v]
        rev.append([str(y) for y in calc])
    return dict(order_sweep_cases=count,J1_range=[str(min(vals)),str(max(vals))],
        parity_true=1,with_suffix=int(cheating),reverse=rev)
def posterior():
    # Exchange the right-hand member of two pairs. Suffixes are summed first.
    m=4
    words=list(product((-1,1),repeat=2*m))
    def density(x):return (1+F(3,4)*prod(x))/2**m
    laws=[(x,density(x[:m])*density(x[m:]),density(x[:m-1]+x[-1:])*density(x[m:-1]+x[m-1:m])) for x in words]
    order=[0,1,2,4,5,6,3,7]
    old={(): (F(1),F(1))}
    masses=[F(1)];rides=[]
    for n in range(1,9):
        data={}
        for x,p,q in laws:
            y=tuple(x[k] for k in order[:n])
            r,s=data.get(y,(0,0))
            data[y]=(r+p,s+q)
        cur=sum(2*p*q/(p+q) for p,q in data.values())
        cost=check=F(0)
        for y,(p,q) in data.items():
            a,b=old[y[:-1]]
            cost+=(p+q)/2*((p-q)/(p+q)-(a-b)/(a+b))**2
            t=a/(a+b);f=p/a;g=q/b
            check+=2*a*b/(a+b)*t*(1-t)*(f-g)**2/(t*f+(1-t)*g)
        assert cost==check==masses[-1]-cur
        rides.append(cost/masses[-1]);masses.append(cur);old=data
    assert prod(1-x for x in rides)==masses[-1]
    # Same-circle counterexample: nonzero limiting purity, disappearing band affinity.
    tests=[]
    for n,w in [(8,2),(12,3),(16,4)]:
        gap=n//2-w
        c=(F(1,2)**gap+F(1,2)**(n-gap))/(1+F(1,2)**n)
        assert 2**n*c*c/2>=F(4**w,8)
        therm=(1+F(1,2)**(2*n))/(1+F(1,2)**n)**2
        tests.append(dict(n=n,w=w,thermal=float(therm**(2**n)),affinity_upper=float((1-c*c/2)**(2**n))))
    return dict(steps=list(map(str,rides)),b=str(masses[-1]),same_circle=tests)
def heat():
    # Haar coordinate moments on S^3. Taylor bounds for even derivatives.
    def moment(k):return F(comb(2*k,k),4**k*(k+1))
    def bounds(b,k=0):
        total=sum(moment(i+k)*b**(2*i)/factorial(2*i) for i in range(15))
        return total,total+2*b**30/factorial(30)
    b=F(1,6);lo,hi=bounds(b)
    v2,v2h=bounds(b,1);v4,v4h=bounds(b,2)
    dmin=v2/hi-F(1,4)
    second=((v4h/lo-v2/(2*hi)+F(1,16))+F(1,16))/2
    low=dmin*dmin/(4*second)
    power=(bounds(2*b)[1]+1)/(2*lo**2)-1
    upper=power/(2*(1+1/hi))
    assert F('0.0000029')<low<upper<F('0.0000031')
    # The paired Hellinger charge of each unmixed sign versus zero exceeds .00086.
    assert bounds(b/2)[1]**2 < (1-F('.00086'))**2*lo
    assert 1-F('.94636')>1-(1-3457*upper)**2
    assert 3457*F('.00086')>1
    return dict(SU2_field=str(b),alpha_lower=float(low),alpha_upper=float(upper),
                H2_mixture_upper=float(upper),H2_paired_lower=.00086)
def main():return dict(prefix=martingale(),posterior=posterior(),mixture=heat())
if __name__=='__main__':print(json.dumps(main(),indent=2))
