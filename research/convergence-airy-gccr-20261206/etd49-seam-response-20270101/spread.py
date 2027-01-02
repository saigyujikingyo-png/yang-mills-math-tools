"""SP: finite quaternion-group closing projection and SU2 spread checks."""
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, hypot
from random import Random
from corner import mul, check


def conj(u):
    w,x,y,z=u
    return (w,-x,-y,-z)


def turn(u,t):
    q=(cos(t),sin(t),0,0)
    return mul(mul(q,u),conj(q))


def dot(u,v):
    return sum(x*y for x,y in zip(u,v))


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def finite():
    # Single spatial loop with Q8 holonomy. Counting measure factors cancel.
    group=[tuple(s*int(i==j) for i in range(4)) for j in range(4) for s in (-1,1)]
    def act(h,x):
        return mul(mul(h,x),conj(h))
    p=[[Q(sum(act(h,x)==y for h in group),8) for y in group] for x in group]
    a=[[Q(2)**dot(x,y) for y in group] for x in group]
    ident=[[int(x==y) for y in group] for x in group]
    power=[ident]
    check(mm(p,p)==p and mm(a,p)==mm(p,a))
    for _ in range(8):
        power.append(mm(a,power[-1]))
    for n in (4,6,8):
        z=sum(mm(p,power[n])[i][i] for i in range(8))
        values=[]
        for j in range(n+1):
            outside=mm(p,power[n-j])
            num=sum(outside[k][i]*power[j][i][k]*dot(x,y)
                    for i,x in enumerate(group) for k,y in enumerate(group))
            values.append(num/z)
        check(values[0]==1 and values[-1]<1)
        check(all(a*c>=b*b for a,b,c in zip(values,values[1:],values[2:])))
        direct=sum(power[n][i][group.index(act(h,x))]*dot(x,act(h,x))
                   for i,x in enumerate(group) for h in group)
        check(values[-1]==direct/(8*z))
    print("SP1 PASS | Q8, three closure checks, full-wrap C_8",values[-1])


def spread():
    rng=Random(112)
    def rand():
        v=[rng.gauss(0,1) for _ in range(4)]
        return tuple(x/hypot(*v) for x in v)
    for ell,t in product((4,5,16,31),(-.87,.13,.71)):
        d=[rand() for _ in range(ell)]
        a,b=rand(),rand()
        def compute(t):
            q=(cos(t),sin(t),0,0)
            y=[turn(x,t*i/ell) for i,x in enumerate(d)]
            z=mul(mul(mul(q,a),y[0]),conj(mul(q,b)))
            return list(zip(y,y[1:]+[z]))
        for (u,v),(r,s),(g,h) in zip(compute(0),compute(t),compute(-t)):
            check(abs(dot(r,s)-dot(u,turn(v,t/ell)))<1e-12)
            cost=dot(u,v)-(dot(r,s)+dot(g,h))/2
            check(cost<=(t/ell)**2*(dot(u[2:],u[2:])+dot(v[2:],v[2:]))+1e-12)
    # K exponents excluded. beta=n^p. At p=19/2 only the third term is critical.
    p=Q(19,2)
    check(Q(5,2)+Q(4,5)*(1-p/2)==-Q(1,2))
    check((p+1)/2+Q(7,5)*(1-p/2)==0)
    check(1+Q(2,5)==2-Q(3,2)*Q(2,5)==Q(7,5))
    print("SP3/SP4 PASS | spread, last layer, symmetric costs, power 19/2")


if __name__=="__main__":
    finite()
    spread()
