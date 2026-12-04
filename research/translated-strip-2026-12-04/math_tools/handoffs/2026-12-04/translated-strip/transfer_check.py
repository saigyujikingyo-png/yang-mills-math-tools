"""Finite exact tests of the compressed resolvent and the two-plane residual."""
from fractions import Fraction as F
from itertools import permutations


def check():
    count=0
    for size in [8,12,16]:
        for d in [1,2]:
            for s in range(1,size//d+1):
                for lam in [F(1,9),F(1,2),F(2)]:
                    measure=[(F(1,5),F(1,4)),(F(1,2),F(1,2)),(F(9,10),F(1,4))]
                    def moment(k):
                        return sum(p*(x**(k*d)+x**(size-k*d))/(1+x**size) for x,p in measure)
                    K=moment(1)
                    assert 1/(1+lam-K)<=sum(moment(k) for k in range(s))+moment(s)/lam
                    count+=1
    # Two reversible fair spins with correlation k and f=X+Y, exact optimal residual.
    for k in [F(0),F(1,4),F(4,5),F(99,100)]:
        norm_old=(1+k)**2
        assert 2*(1+k)-norm_old==norm_old*(1-k)/(1+k)
    # Verify the nontrivial eigenvalue bound on the complete permutation representation.
    from sympy import Matrix,eye
    perm=list(permutations(range(3)))
    def trans(i,j):
        mat=eye(6)*0
        for n,g in enumerate(perm):
            w=list(g)
            w[i],w[j]=w[j],w[i]
            mat[perm.index(tuple(w)),n]=1
        return Matrix(mat)
    assert (2*eye(6)-trans(0,2)-trans(1,2)).eigenvals()=={0:1,1:2,3:2,4:1}
    return count
