"""BW1-4 exact finite tests only. No Wilson production data."""
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt


def check(x, msg):
    if not x:
        raise ArithmeticError(msg)


def root_floor(q):
    return F(isqrt((q.numerator << 180) // q.denominator),1 << 90)


def finite():
    count = 0
    for a,b,c in product((1,2,3,15),repeat=3):
        w = [[a,b,c],[b,a,1],[1,a,c]]
        X = range(3)
        z = sum(map(sum,w))
        mu = [F(sum(row),z) for row in w]
        nu = [F(sum(col),z) for col in zip(*w)]
        r = [[w[x][y]/(z*mu[x]*nu[y]) for y in X] for x in X]
        A = [[sum(mu[x]*r[x][i]*r[x][j] for x in X) for j in X] for i in X]
        for amp in [F(-1,5),F(0),F(1,4),F(7,4)]:
            # rank at most two, including signed kernels
            q = [[1+amp*(x-1)*(y-1) for y in X] for x in X]
            rank = 1 + (amp != 0)
            eps = sum(mu[x]*nu[y]*abs(q[x][y]-r[x][y]) for x,y in product(X,repeat=2))
            for cap in [F(1),F(5,2),F(4),F(9)]:
                J = sum(nu[x]*nu[y]*min(A[x][y],cap) for x,y in product(X,repeat=2))
                m = sum(mu[x]*nu[y]*min(r[x][y],cap) for x,y in product(X,repeat=2))
                check(J >= m >= 1-eps-rank/cap, "rank and scan")
                count += 1
        for rank in (1,2):
            # Entirely different marginals, with optional second product term.
            v = [[(8-x)*(y+1)+(rank-1)*(x+1)*(7-y) for y in X] for x in X]
            vz = sum(map(sum,v))
            aff_up = sum(root_floor(F(w[x][y]*v[x][y],z*vz))+F(1,1<<90)
                         for x,y in product(X,repeat=2))
            for cap in (2,4,8,16):
                m = sum(mu[x]*nu[y]*min(r[x][y],cap) for x,y in product(X,repeat=2))
                check(aff_up <= root_floor(m)+root_floor(F(rank,cap)), "affinity")
    return count


def rank(m,k):
    return sum(comb(m,j)*comb(k-j+3*m,3*m) for j in range(min(m,k)+1))


def poisson_floor(t,k):
    # Bound e^t from above by Taylor plus a geometric remainder.
    check(t >= 0 and k >= 0, "range")
    n = max(k+32,2*int(t)+32)
    u = v = low = F(1)
    for i in range(1,n+1):
        u *= F(t,i)
        v += u
        if i <= k:
            low += u
    tail = u*F(t,n+1)/(1-F(t,n+2))
    return low/(v+tail)


def test():
    n = finite()
    for m in range(1,5):
        for k in range(6):
            check(rank(m,k) == sum((j+1)**2*rank(m-1,k-j) for j in range(k+1)),
                  "sphere count")
    # m=2, beta=2, k=16, h=3.
    b = 2**18
    c = poisson_floor(8,16)
    R = rank(2,16)
    check(c>F(99,100), "Poisson tail")
    one = c-F(R,b)
    many = 1-(1-c)**3-sum((1-c)**i for i in range(3))*R/b
    check(many == (1-(1-c)**3)*(1-R/(b*c)) > one > 0, "multi-cut price")
    print(f"BW1-BW4 PASS | {n} signed/scan, 512 trial affinity tests | rank(2,16)={R} | "
          f"guaranteed 3-cut mass >= {int(10000*many)}/10000 (scalar budget only)")


if __name__ == "__main__":
    test()
