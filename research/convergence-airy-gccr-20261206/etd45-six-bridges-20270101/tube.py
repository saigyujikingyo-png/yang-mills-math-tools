"""BR1--3. Exact two-state path checks. No Wilson data."""
from fractions import Fraction as F
from itertools import product


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def pair(n, fields):
    # Kernel has weights 3 and 1, hence tanh(beta)=1/2.
    mass = {(i,j):0 for i,j in product((0,1),repeat=2)}
    for path in product((0,1), repeat=n+1):
        w = 1
        for t,x in enumerate(path):
            w *= fields[t][x]
            if t:
                w *= 3 if path[t-1] == x else 1
        mass[path[0],path[-1]] += w
    return {k:F(v,sum(mass.values())) for k,v in mass.items()}


def variance_checks(a,b,n):
    # All nonconstant centered two-state directions have the same correlation.
    for z in (a,b):
        det = z[0,0]*z[1,1]-z[1,0]*z[0,1]
        row = [z[i,0]+z[i,1] for i in (0,1)]
        col = [z[0,i]+z[1,i] for i in (0,1)]
        check(det**2 <= F(1,4**n)*row[0]*row[1]*col[0]*col[1], "pair")
    for u,v,w in ((1,1,-3),(0,0,1),(1,-1,0)):
        mean = second = F(0)
        conditional = {}
        for (i,j),(k,l) in product(a,b):
            p = a[i,j]*b[k,l]
            x = u*i+v*k+w*i*k
            mean += p*x
            second += p*x*x
            r,s = conditional.get((j,l),(0,0))
            conditional[j,l] = (r+p,s+p*x)
        loss = second-sum(s*s/r for r,s in conditional.values())
        check(loss >= (1-F(1,4**n))*(second-mean**2), "tensor")


def bridge(r,n):
    # Stationary symmetric binary chain, Var(sign | both end states), averaged.
    a, b = F(1,2**r), F(1,2**(n+1))
    return sum((1+i*j*a*b)/4 * (1-((i*a+j*b)/(1+i*j*a*b))**2)
               for i,j in product((-1,1),repeat=2))


def test():
    for n in range(1,9):
        a = pair(n,[(1,1)]*(n+1))
        b = pair(n,[(j+1,3+(j%2)) for j in range(n+1)])
        variance_checks(a,b,n)
        check(bridge(1,n) <= F(3,4) and bridge(n,n) <= 1-F(1,4**n), "left boundary")
    check(bridge(8,8) > F(999,1000), "moving ends")
    # A retained complement may completely reveal a nonconstant source.
    states = [(x,x) for x in (0,1)]
    check(all(x-y == 0 for x,y in states) and len(set(x for x,_ in states)) == 2,
          "copy leak")
    print("BR1-BR3 PASS | 8 lengths, biased pairs, 24 tensor probes, moving ends, copy leak")


if __name__ == "__main__":
    test()
