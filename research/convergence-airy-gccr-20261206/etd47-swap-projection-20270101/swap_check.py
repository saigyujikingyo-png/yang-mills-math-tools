"""Exact rational checks for SG1-3. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product


def check(b, msg):
    if not b:
        raise ArithmeticError(msg)


def dot(a, b):
    return sum(i*j for i, j in zip(a,b))


def local():
    # Rational square roots of normalized conditional probabilities.
    ns = (1,2,3,4)
    rows = [(F(2*n*(n+1), n*n+(n+1)**2), F(2*n+1, n*n+(n+1)**2))
            for n in ns]
    count = 0
    for v in product(rows, repeat=3):
        for weights in ((1,1,1), (1,8,2), (7,1,1)):
            nu = [F(q,sum(weights)) for q in weights]
            g = [sum(n*r[i] for n,r in zip(nu,v)) for i in range(2)]
            h2 = dot(g,g)
            a = sum(n*m*dot(r,s)**2 for (n,r),(m,s) in
                    product(zip(nu,v),repeat=2))
            check(a<=h2<=1,"amplitude")
            swap = even = mass = F(0)
            for x,y,i,j in product(range(2),range(3),range(2),range(3)):
                w = nu[y]*nu[j]*(v[y][x]*v[j][i])**2
                r = v[j][x]*v[y][i]/(v[y][x]*v[j][i])
                swap += w*r
                even += w*2*r/(1+r*r)
                if r >= F(1,2):
                    mass += w
            check(a==swap==even and a>=F(4,5)*mass,"one-sided swap")
            for tau in ((F(1),F(1,8),F(2,3)), (F(0),F(1),F(1))):
                eps=sum(n*(1-t) for n,t in zip(nu,tau))
                loss=sum(n*(1-t)*dot(r,g) for n,t,r in zip(nu,tau,v))
                check(loss**2<=eps**2*h2,"linear rejection")
            count += 1
    print("SG1 PASS |",count,"conditional tables, swap and rejection")


def many():
    # Fully coupled loads over complete strings, not products of arm means.
    states = list(product(range(2),repeat=4))
    records = [(x,y) for x in states for y in states if sum(x)%2==sum(y)%2==0]
    for gain in (2,3,5):
        def m(x,y):
            return gain**sum(u==v for u,v in zip(x,y))
        a = {(x,y):(1+sum(x)**2)*(1+sum(y)**3)*m(x,y)**2 for x,y in records}
        Z = sum(a.values())
        swap = even = F(0)
        masses = {}
        for (x,y),w in a.items():
            # Good iff each arm has equal tips. Label by tip.
            if x==y:
                masses[x]=w
            for (u,v),q in a.items():
                r=F(m(x,v)*m(u,y),m(x,y)*m(u,v))
                swap += w*q*r
                even += w*q*2*r/(1+r*r)
        gram = sum(w*w for w in masses.values())
        check(Z**2 >= swap == even and swap>=gram>=F(sum(masses.values())**2,16),
              "four-arm collision")
    print("SG2-3 PASS | 3 correlated four-arm tables")


def controls():
    d=F(348,10**16)
    eps=F(685,10**16)
    check(1-d*d-eps>0 and 1/(1-d*d-eps)**2 < 1+F(1371,10**16),"AX7")
    print("SG3 PASS | beta=1/14 | K < 1 + 1.371e-13 (conditional on AX7)")


if __name__=="__main__":
    local()
    many()
    controls()
