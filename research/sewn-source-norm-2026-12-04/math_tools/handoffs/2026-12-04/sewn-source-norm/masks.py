"""Exact changing-field control for all 16 winding masks and a forbidden joint replacement."""
from fractions import Fraction as F
from itertools import product
from math import prod


def audit():
    signs=(-1,1)
    xs=list(product(signs,repeat=4))
    a=[F(1,3),F(-2,5),F(1,7),F(-1,6)]
    b=[F(-1,5),F(1,4),F(-2,7),F(2,9)]
    t=[F(1,2),F(-1,3),F(1,5),F(4,7)]
    exact=F(0)
    masks=[F(0)]*16
    for x,y in product(xs,repeat=2):
        weight=prod((1+a[k]*x[k])*(1+b[k]*y[k])*(1+t[k]*x[k]*y[k]) for k in range(4))
        exact+=weight*prod(x)*prod(y)
        mx=[(ai+tk*yi)/(1+ai*tk*yi) for ai,tk,yi in zip(a,t,y)]
        my=[(bi+tk*xi)/(1+bi*tk*xi) for bi,tk,xi in zip(b,t,x)]
        for mask in range(16):
            masks[mask]+=weight*prod(mx[k]*y[k] if mask&(1<<k) else x[k]*my[k] for k in range(4))
    assert exact!=0 and all(value==exact for value in masks)
    # With a=b=0, replacing both adjacent links by separate means kills a factor t^2.
    t=F(1,2)
    joint=sum((1+t*x*y)*x*y/4 for x,y in product(signs,repeat=2))
    product_of_means=sum((1+t*x*y)*(t*y)*(t*x)/4 for x,y in product(signs,repeat=2))
    assert joint==F(1,2) and product_of_means==F(1,8)
    # A same-root finite-sweep product can have a positive mean while true old cost is zero.
    cond_means=[F(3,4)*b for b in signs]
    assert sum(cond_means)/2==0 and sum(x*x for x in cond_means)/2==F(9,16)
    return len(xs)**2*len(masks)


if __name__=="__main__":
    print(audit(),"rational mask summands; interacting-link and hidden-bit controls passed.")
