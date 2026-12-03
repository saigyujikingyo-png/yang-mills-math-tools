"""One-packet shape and a finite exact adaptive-revelation control."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial as fac,prod,exp,erf,sqrt,pi
import json
def cube():
    # tail erfc(4) < exp(-16)/(4*sqrt(pi)).
    r=sum(F(16**k,fac(k)) for k in range(55))
    u=1/(r*F(177,100))
    lower=(1-u*(8+F(1,4)))**2*(1-u/4)
    assert lower>F(999998,10**6)
    assert lower*F(999993,10**6)>F(99999,10**5)
    val=(erf(4)-8*exp(-16)/sqrt(pi))**2*erf(4)
    assert float(lower)<val<1
    return round(float(lower),11)
def reveal(n,m):
    # Finite Ising example only. Conditional laws and all decisions are exact.
    configs=list(product([-1,1],repeat=n))
    wt=[prod(10+x[i]*x[(i+1)%n] for i in range(n)) for x in configs]
    a=[1 if i%2 else -1 for i in range(n)]
    value=[sum(x[i]*a[i] for i in range(n)) for x in configs]
    @lru_cache(None)
    def mu(s):
        ok=[i for i,x in enumerate(configs) if all(not t or x[j]==t for j,t in enumerate(s))]
        w=sum(wt[i] for i in ok)
        return w,F(sum(value[i]*wt[i] for i in ok),w)
    def visit(s,k):
        w,v=mu(s)
        if k==m or (k>=2 and v>1):
            return v*v,F(0),F(k),1
        i=(sum((j+1)*x for j,x in enumerate(s))+k)%n
        while s[i]:i=(i+1)%n
        total=variation=steps=F(0);leaves=0
        for x in [-1,1]:
            t=s[:i]+(x,)+s[i+1:]
            z,d=mu(t);prob=F(z,w)
            z2,b,e,L=visit(t,k+1)
            total+=prob*z2;variation+=prob*(b+(d-v)**2);steps+=prob*e;leaves+=L
        return total,variation,steps,leaves
    val,cost,steps,leaves=visit((0,)*n,0)
    assert val==cost and steps<=m
    # Each neighbour influences a heat bath by <= 1/10. At most two sites per distance.
    alpha=F(1,5);osc=2*(1+2*alpha/(1-alpha))
    assert cost<=steps*osc**2/4
    return [n,m,leaves,str(steps),str(cost)]
if __name__=='__main__':
    print(json.dumps(dict(shape_floor=cube(),adaptive_finite_control=[
        reveal(n,m) for n in range(5,10) for m in range(1,6)],wilson_simulation=False),indent=2))
