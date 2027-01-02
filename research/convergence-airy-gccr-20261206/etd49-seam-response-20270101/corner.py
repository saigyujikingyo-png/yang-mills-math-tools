"""Finite WC checks. No Gibbs sampling or continuum data."""
from fractions import Fraction as F
from itertools import product
from math import cos, sin, sqrt


def check(x):
    if not x:
        raise ArithmeticError("WC check failed")


def paths(n):
    count = 0
    for x in product(range(n),repeat=4):
        path = [j for j in range(4) for _ in range(x[j])]
        for i in range(4):
            if x[i]+1==n:
                continue
            word = path + [i]
            flips = 0
            while (j:=len(word)-1-flips)>0 and word[j-1]>i:
                check(word[j]==i)
                word[j-1],word[j]=word[j],word[j-1]
                flips += 1
            check(word==sorted(word) and flips==sum(x[i+1:]))
            count += (flips>0)
    check(count == 4*(n-1)*n**3 - n**4 + 1)
    return count


def mul(a,b):
    w,x,y,z=a
    r,s,t,u=b
    return (w*r-x*s-y*t-z*u,w*s+x*r+y*u-z*t,
            w*t-x*u+y*r+z*s,w*u+x*t-y*s+z*r)


def small_field():
    for k in range(2,16):
        h=2.**(-k)
        p=(1.,0.,0.,0.)
        linear=[1.,0.,0.,0.]
        for j,theta in enumerate([h,h,-h/2,-h/3]):
            a=[cos(theta),0.,0.,0.]
            a[1+j%3]=sin(theta)
            linear[1+j%3]+=theta
            p=mul(p,a)
        check(sqrt(sum((x-y)**2 for x,y in zip(p,linear)))<=8*h*h)


def roots(t):
    return (3*t+1,3*t-1)


def sheet():
    for r,n in product([F(1,2),F(1),F(5,4),F(3,2)],(4,6,8,16)):
        tr0 = sum(x**n for x in roots(1))
        one = sum(x*y**(n-1) for x,y in zip(roots(r),roots(1)))
        all_ = sum(x**n for x in roots(r))
        check(one**n <= all_*tr0**(n-1))
    for u in (F(-1,2),0,F(1,2)):
        for p in range(1,21):
            lam = F(p,20)
            check(lam**2/(2*(1-u*lam)**2) <= 2)


def signs():
    # Center signs suffice for the vanishing of every wrong-link mean.
    for direct in (0,1):
        good,bad = [],[]
        for x,y,z,t in product((-1,1),repeat=4):
            g=(x*y,z*t)
            top=(g[direct],g[1-direct])
            good.append(sum(g[i]*top[i^direct] for i in range(2)))
            bad.append(sum(g[i]*top[1^i^direct] for i in range(2)))
        check(set(good)=={2} and sum(bad)==0)


if __name__ == "__main__":
    print("WC non-tree counts",*[paths(n) for n in range(2,7)])
    small_field()
    sheet()
    signs()
    print("WC PASS | quaternion remainder, direction weights, trace Holder, both corner signs")
