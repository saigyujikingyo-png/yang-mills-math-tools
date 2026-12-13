"""Exact local checks for (39)-(48). No floating point, no external packages."""
from math import factorial as fac, gcd
from fractions import Fraction as Q
from itertools import product


def mul(x, y, n):
    out = [0]*(n+1)
    for i, v in enumerate(x):
        if v:
            for j, w in enumerate(y[:n+1-i]):
                out[i+j] += v*w
    return out


def add(x,y,c=1):
    return [u+c*v for u,v in zip(x,y)]


def scale(x,c):
    return [c*v for v in x]


def elementary(x, n, d):
    """x[0] = multiplicity. x[j] = jth power sum in the convolution algebra."""
    e = [[1]+[0]*d]
    for i in range(1,n+1):
        v = [0]*(d+1)
        for j in range(1,i+1):
            v = add(v,mul(e[i-j],x[j],d),(-1)**(j-1))
        e.append(scale(v,Q(1,i)))
    return e


def thermal(m,g,n=16):
    # Pressure branches z^m +/- z^g, each four-fold. This tests only their algebra.
    d = m*n
    e = [0]*(d+1)
    e[0] = 1
    roots = []
    for sign in (1,-1):
        a = [0]*(d+1)
        a[m] += 1
        a[g] += sign
        roots.append(a)
    p,q=e,e
    sums = []
    for j in range(n+1):
        sums.append(scale(add(p,q),4))
        assert min(sums[-1]) >= 0
        if j:
            energy = next(i for i,v in enumerate(sums[-1]) if v)
            assert energy == (g*j if j%2==0 else g*(j-1)+m)
        p,q = mul(p,roots[0],d), mul(q,roots[1],d)
    assert not any(any(row) for row in elementary(sums,n,d)[9:])
    polys = [scale(v,Q(1,fac(j))) for j,v in enumerate(sums)]
    # (46),(47), up to first omitted term. Check all the coefficients.
    vs = [[0]*(d+1) for _ in range(n+2)]
    for i in range(n+2):
        for j, p in enumerate(polys):
            vs[i] = add(vs[i],p,(1+i)**j)
    for r in range(n+1):
        if r:
            vs = [add(y,x,-1) for x,y in zip(vs,vs[1:])]
        assert vs[0][:(r+1)*g] == sums[r][:(r+1)*g]
    return n


def coeftail(p,q,r,s):
    """Check the polynomial-exponential annihilation in (43)."""
    # A_j=sum c_i u_i**j killed at order r.  B_j has s distinct nonzero bases.
    # The necessary equality becomes a polynomial whose term i=r
    # has a strictly larger degree than all other terms.
    assert p>q
    deg = p*r
    assert all(q*r+(p-q)*i<deg for i in range(r))
    # Small finite certificate, with base 1 and independent integer powers.
    # For sequences of the form omega^j times polynomials of degree <=deg,
    # the evaluation matrix on consecutive positive j is invertible.
    mod = 1000000007
    size = s*(deg+1)
    M = [[pow(w,j,mod)*pow(j,i,mod)%mod for w in range(1,s+1)
          for i in range(deg+1)] for j in range(1,size+1)]
    for i in range(size):
        j = next(j for j in range(i,size) if M[j][i])
        M[i],M[j]=M[j],M[i]
        v = pow(M[i][i],-1,mod)
        for j in range(i+1,size):
            c = v*M[j][i]%mod
            for a in range(i+1,size):
                M[j][a]=(M[j][a]-c*M[i][a])%mod
    return size


def projective_test():
    # Two positive moment lists and a signed basis change.
    # Separate the complete vector before applying Newton.
    X = [2**j+(-5)**j for j in range(7)]
    Y = [3**j+(-7)**j for j in range(7)]
    A = [Q(x+y,2) for x,y in zip(X,Y)]
    B = [Q(x-y,2) for x,y in zip(X,Y)]
    assert A[0]==2 and B[0]==0 and B[1]!=0
    def rank2(U):
        return U[3]==U[1]*U[2]-Q(U[1]**2-U[2],2)*U[1]
    assert not rank2(A)
    assert all(rank2(U) for U in (X,Y))
    assert all(a+b==x and a-b==y for a,b,x,y in zip(A,B,X,Y))


def main():
    projective_test()
    counts = [thermal(m,g) for m in range(1,10) for g in range(1,m+1)
              if m<=2*g and gcd(m,g)==1]
    sizes = [coeftail(p,q,r,s) for p in range(2,8) for q in range(1,p)
             if gcd(p,q)==1 for r,s in product(range(1,4),repeat=2)]
    print("confluent tests",len(sizes),"max size",max(sizes),
          "pressure choices",len(counts),"power checks",sum(counts))


if __name__=="__main__":
    main()
