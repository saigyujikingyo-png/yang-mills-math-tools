"""ETD45-R. Rational checks of swaps and conditional wall scans."""
from fractions import Fraction as F
from itertools import product
from local_window import upper_sqrt, check


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def trace(a):
    return sum(row[i] for i,row in enumerate(a))


def swap():
    L = [[F(3),F(1)],[F(1),F(2)]]
    z = trace(mm(L,L))
    a = trace(mm(mm(L,L), mm(L,L)))/z**2
    det2 = overlap = F(0)
    for x,y,u,v in product(range(2),repeat=4):
        first, second = L[x][y]*L[u][v], L[x][v]*L[u][y]
        det2 += (first-second)**2
        overlap += min(first**2,second**2)
    check(overlap/z**2 < a and det2/(2*z**2) == 1-a, "full swap")


def probes(weights):
    # Y itself is the label. delta is bounded from above using f_X.
    X, Y = range(len(weights)), range(len(weights[0]))
    z = sum(map(sum,weights))
    w = [[F(v,z) for v in row] for row in weights]
    mu = list(map(sum,w))
    nu = list(map(sum,zip(*w)))
    r = [[w[x][y]/mu[x]/nu[y] for y in Y] for x in X]
    A = [[sum(mu[x]*r[x][y]*r[x][j] for x in X)*nu[j] for j in Y] for y in Y]
    check(all(sum(row) == 1 for row in A), "stochastic")
    delta = 2*sum(w[x][y]*(1-1/upper_sqrt(mu[x]/w[x][y]))
                  for x in X for y in Y if w[x][y])
    # 1/ceil(sqrt(1/q)) <= sqrt(q) for q>0.
    check(1-sum(nu[i]*A[i][i] for i in Y) <= delta, "prediction")
    power = A
    trials = 0
    for ell in range(1,5):
        a = [[power[i][j]/nu[j] for j in Y] for i in Y]
        d = [sum(nu[j]*a[i][j]**2 for j in Y) for i in Y]
        check(sum(nu[i]*d[i] for i in Y) == trace(mm(power,power)), "return trace")
        for exp_h in (1,2,3,4):
            good = [i for i in Y if 1 >= exp_h*nu[i]]
            eps = 1-sum(nu[i] for i in good)
            gap = ell*delta+2*upper_sqrt(eps)
            # For label Y the cut affinity is the diagonal on good labels.
            q = [power[i][i] if i in good else 0 for i in Y]
            check(all(exp_h*q[i]**2 <= d[i] for i in Y), "pointwise return")
            check(1-sum(nu[i]*q[i] for i in Y) <= gap, "mean defect")
            for cap in (1,2,3):
                J = sum(nu[i]*nu[j]*min(a[i][j],cap) for i,j in product(Y,repeat=2))
                mass = sum(mu[x]*nu[j]*min(cap,r[x][j]) for x in X for j in Y)
                check(mass <= J <= gap+F(cap,exp_h), "dual clipped bounds")
                trials += 1
        power = mm(power,A)
    return trials


if __name__ == "__main__":
    swap()
    cases = ([[9,1,2],[2,6,1]], [[1,0,0],[0,1,0],[0,0,1]],
             [[1000,0],[0,1]], [[3,5,1,2],[3,5,1,2]], [[19,1],[1,19]])
    n = sum(map(probes,cases))
    print(f"R1-R4 PASS | full swap and {n} exact scan tests | nonuniform and rare labels")
