"""Q1--5. Finite rational diagnostic with exact exchange of two conditional pairs."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def trial(t, noise, hidden):
    # Physical states U,V. S2 = [[1,t],[t,1]]/(1+t), K = Tr(S2^2).
    # B is a noisy record of U. The raw auxiliary bit H is a noisy record of V.
    def noisy(a, b, p):
        return p if a != b else 1-p
    z = 2*(1+t*t)
    K = z/(1+t)**2
    states = list(product(range(2), repeat=3))
    P = {(b, u, v, h): (1 if u == v else t*t)/z
         * noisy(b, u, noise)*noisy(h, v, hidden)
         for b in range(2) for u, v, h in states}
    PB, PBV, PBUV = (defaultdict(F) for _ in range(3))
    for (b, u, v, h), p in P.items():
        PB[b] += p
        PBV[b, v] += p
        PBUV[b, u, v] += p
    check(sum(P.values()) == 1 and PB[0] == F(1,2), "probability")
    def I(x):
        b,u,v,h,i,j,k = x
        return (b,u,j,h,i,v,k)
    def J(x,y):
        return x[:2]+y[2:3]+x[3:], y[:2]+x[2:3]+y[3:]
    G = {(b,)+x+y: P[(b,)+x]*P[(b,)+y]/PB[b]
         for b,x,y in product(range(2), states, states)}
    L = {x:min(G[x],G[I(x)]) for x in G}
    DBUV, S = defaultdict(F), defaultdict(F)
    for (b,u,v,h,i,j,k), p in L.items():
        DBUV[b,u,v] += p
        S[b,v] += p
    for (b,u,v), p in DBUV.items():
        check(p <= PBUV[b,u,v] and p <= noisy(b,u,noise)*PBV[b,v],"Q1")
    # Symmetry gives A = [[x,y],[y,x]] in orthonormal coordinates.
    # Compare (sqrt(aa)+sqrt(bb))^2 with 1/K without rounding.
    aa, bb = (S[0,v]**2/PBV[0,v] if PBV[0,v] else F(0) for v in range(2))
    rest = 1/K-aa-bb
    check(rest >= 0 and rest**2 >= 4*aa*bb, "Q2")
    W = sum(min(S[b,v]*S[c,w], S[b,w]*S[c,v])
            for b,c,v,w in product(range(2), repeat=4))
    check(W*K <= 1, "Q3")
    field = F(0)
    for x,y in product([x for x in L if L[x]], repeat=2):
        a,b = J(x,y)
        field += min(L[x]*L[y], L[a]*L[b])
    check(field <= W, "Q5")
    if noise == 0 and hidden == F(1,2) and t in (0,1):
        check(field == W == 1/K, "saturation")
    return field < W


def cycles():
    # B=U=V, with an exactly visible label, or a coarse deterministic label.
    for n,blocks in [(4,[1]*4), (8,[4,2,1,1]), (12,[6,2,1,1,1,1])]:
        vals = [F(x,n) for x in blocks]
        K = n
        # Accept only pairs matching V under given B. D_bv = P_bv / block size.
        op2 = max(F(1,n*x) for x in blocks)
        W = sum(F(1,n*n) for x in blocks)
        check(W <= op2 <= F(1,K), "coarse")
        d = F(len(blocks),n)
        for r in range(1,len(blocks)+1):
            top = sum(vals[:r])
            mass = sum(x*(1-(1-x)**r) for x in vals)
            check(mass <= top and top <= 1-d+F(r,K), "Q4 and cyclic lower")


if __name__ == "__main__":
    count = strict = 0
    for t,noise,hidden in product([F(0),F(1,3),F(1)], [F(0),F(1,5),F(1,2)],
                                  [F(1,8),F(1,2)]):
        count += 1
        strict += int(trial(t,noise,hidden))
    cycles()
    check(strict>0, "raw and projected swaps differ")
    print("Q1--5 PASS |",count,"paired laws |",strict,
          "strict projection losses | saturation and coarse-label cycles")
