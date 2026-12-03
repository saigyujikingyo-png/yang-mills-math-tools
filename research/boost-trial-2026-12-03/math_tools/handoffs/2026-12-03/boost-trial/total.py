"""Exact determinant integration with reciprocal thermal nodes and zeros."""
from fractions import Fraction as Q
from itertools import combinations,product,permutations
from math import prod
import json


def det(A):
    n=len(A)
    def term(p):
        sign=(-1)**sum(p[i]>p[j] for i,j in combinations(range(n),2))
        return sign*prod(A[i][p[i]] for i in range(n))
    return sum(term(p) for p in permutations(range(n)))


def audit():
    rows=terms=0
    for m in (1,2,3,4):
        for nodes in [(Q(0),Q(1,3),Q(1,2),Q(1),Q(2)),
                      (Q(1,4),Q(1,2),Q(1),Q(2),Q(4))]:
            # Reciprocal case is a genuine detailed-balance moment law.
            weights=[Q(1,7)*(1 if t<=1 else t**(-20)) for t in nodes]
            c=[sum(w*x**i for w,x in zip(weights,nodes)) for i in range(20)]
            J=[det([[c[i+j+a] for i in range(m)] for j in range(m)]) for a in range(4)]
            assert J[2]>0 and J[2]**2<=J[1]*J[3] and max(J)<=5**m
            for I in combinations(range(1,8),m):
                H=det([[c[i+j] for i in range(m)] for j in I])
                exact=0
                deg=sum(I)-m*(m-1)//2
                for block in combinations(range(len(nodes)),m):
                    xs=[nodes[i] for i in block]
                    delta=prod(xs[j]-xs[i] for i,j in combinations(range(m),2))
                    numerator=det([[x**i for x in xs] for i in I])
                    assert numerator>=0 and numerator**m>=delta**m*prod(xs)**deg
                    exact+=prod(weights[i] for i in block)*delta*numerator
                    terms+=1
                assert H==exact and H**m*J[0]**(deg-m)>=J[1]**deg
                rows+=1
    return dict(tables=rows,alternants=terms)


if __name__=='__main__':
    print(json.dumps(audit(),sort_keys=True,indent=2))
