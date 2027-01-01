"""U1-U3: rational tests, no full 4D production integrals."""
from fractions import Fraction as F
from itertools import product


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def f0_interval(square, depth=96):
    """Real S^3 Haar exponential integral, argument given by its square."""
    check(isinstance(square, (int, F)) and square >= 0, "square")
    term = total = F(1)
    for n in range(depth):
        term *= F(square) / (4*(n+1)*(n+2))
        total += term
    r = F(square) / (4*(depth+1)*(depth+2))
    check(r < 1, "increase depth")
    return total, total + term*r/(1-r)


def exp_lower(h, depth=120):
    t = s = F(1)
    for n in range(1, depth+1):
        t *= F(h)/n
        s += t
    return s


def collapse():
    trials = 0
    # q = -u n and opposite transverse components, B=s n.
    # Geometric deficit peaks at u=1/s for s>=sqrt(2).
    for s, beta in product((2,3,4),(1,4,8,16)):
        d = F(2,s)
        for u in [F(i,8) for i in range(9)]+[F(1,s)]:
            h = abs(s-2*u)
            a = s*s+4-4*s*u
            check(a <= (h+d)**2, "geometric cap")
            if u == F(1,s):
                check(a == (h+d)**2, "sharp geometry")
            _, diag_hi = f0_interval(a*beta*beta)
            cross_lo, _ = f0_interval((h*beta)**2)
            check(cross_lo*exp_lower(beta*d) >= diag_hi, "Haar ratio")
            # Conditional angular channel capped without polynomial prefactor.
            r = cross_lo/diag_hi
            check(2*r/(1+r) >= F(2)/(1+exp_lower(beta*d)), "collapsed gap")
            trials += 1
    return trials


def path_checks():
    # Binary Markov weight exp(beta*x*y) proportional to 3 on diagonal,
    # 1 off diagonal. Freeze two ends of the entire long path, not interior.
    k = F(1,2)
    trials = 0
    for r,n in product((1,3,5),(1,3,7)):
        s = n+1
        lag = k**r
        future = k**s
        D = sum((1+i*j*lag*future)/4 *
                (1-((i*lag+j*future)/(1+i*j*lag*future))**2)
                for i,j in product((-1,1),repeat=2))
        for j in range(1,n+1):
            # Evaluate intermediate conditioning explicitly.
            b = k**j
            more = sum((1+i*z*lag*b)/4 *
                       (1-((i*lag+z*b)/(1+i*z*lag*b))**2)
                       for i,z in product((-1,1),repeat=2))
            check((1-b*b)*D <= more <= 1-b*b, "inner observation")
            trials += 1
    return trials


def bottleneck():
    # Nontrivial slices, each internally coupled; exactly one shared edge
    # crosses each cut. Endpoints may have different marginals.
    states = [(i,j) for i,j in product((0,1),repeat=2)]
    def raw(x,y,i):
        return (3 if x[i%2]==y[i%2] else 1)*(7 if y[0]==y[1] else 2)*(1+y[0])
    def mul(a,b):
        return [[sum(t*v for t,v in zip(row,col)) for col in zip(*b)] for row in a]
    joint = [[F(x==y) for y in states] for x in states]
    for t in range(1,7):
        joint = mul(joint, [[F(raw(x,y,t)) for y in states] for x in states])
        total = sum(map(sum,joint))
        mu = [sum(row)/total for row in joint]
        nu = [sum(col)/total for col in zip(*joint)]
        for test in product((0,1),repeat=4):
            mean = sum(x*y for x,y in zip(mu,test))
            var = mean*(1-mean)
            post = [sum(x*z for x,z in zip(col,test))/sum(col) for col in zip(*joint)]
            explained = sum(q*(z-mean)**2 for q,z in zip(nu,post))
            check(explained <= F(1,4**t)*var,"heterogeneous cut")
    return 6*16


if __name__ == "__main__":
    print("U1-U3 PASS | inner times",path_checks(),"| exact S3 intervals",collapse(),
          "| interacting binary cuts",bottleneck())
