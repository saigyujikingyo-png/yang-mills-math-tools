"""Projected cubic observable on the equivariant polynomial module."""
from functools import lru_cache
from sphere import add, mul, var, ONE, vector_sum, dot, groups, integrate, elementary


def divdiff(polynomial, i, j):
    # Exact division in R[x0,x1,x2] by x_i - x_j, i < j.
    assert i < j
    result = {}
    p = polynomial.copy()
    while p:
        k = max(p)
        c = p.pop(k)
        if c:
            assert k[i] >= 1
            b = list(k)
            b[i] -= 1
            result[tuple(b)] = c
            b[j] += 1
            k = tuple(b)
            p[k] = p.get(k,0)+c
    return result


def reduce_diag(y):
    # y is a traceless equivariant diagonal indexed by the eigenvalues of A.
    assert not vector_sum(y)
    p = divdiff(add((1,y[0]),(-1,y[1])),0,1)
    q = divdiff(add((1,y[1]),(-1,y[2])),1,2)
    beta = divdiff(add((1,p),(-1,q)),0,2)
    alpha = add((1,p),(1,{(i,j,k+1):c for (i,j,k),c in beta.items()}))
    return elementary(alpha), elementary(beta)


# 4 for two derivatives, 3 for each tensor, 16 for H, 945 for angular moments.
SCALE = 4*3*16*945


@lru_cache(None)
def maps():
    t = [var(i) for i in range(3,6)]
    lam = [var(i) for i in range(3)]
    cof = [mul(lam[(i+1)%3],lam[(i+2)%3]) for i in range(3)]
    a,c = dot(lam,t),dot(cof,t)
    mats = groups()
    def heat(kernel,prefactor):
        diag,_,h,g = mats[kernel]
        out = []
        for i in range(3):
            expr = add((-10,diag[i]),(100,mul(t[i],h[i])),(25,g),(-175,mul(t[i],g)))
            out.append(integrate(mul(prefactor,expr)))
        return reduce_diag(out)
    for m in (0,1):
        for factor in (ONE,a,c):
            assert heat(m,factor) == ({},{})
        assert heat(6+m,ONE) == ({},{})
    return [(heat(m,mul(a,a)), heat(m,mul(a,c)), heat(m,mul(c,c)),
             heat(6+m,a),heat(6+m,c)) for m in (0,1)]


def operator(w):
    # Return SCALE times K w, with the common Gaussian restored implicitly.
    out = {k:SCALE*v for k,v in w.items()}
    M = maps()
    for (i,j,k,m),v in w.items():
        sign = 1 if m==1 else -1
        AA,AC,CC,A,C = M[m-1]
        def apply(table,coeff,di=0,dj=0):
            if not coeff:
                return
            for n,entries in enumerate(table,1):
                for (a,b,c),z in entries.items():
                    key = i+a-di,j+b-dj,k+c,n
                    assert min(key) >= 0
                    out[key] = out.get(key,0)-v*coeff*z
        # (4 d_s - 1)^2, 2(4 d_s - 1)(-4 d_q), 16 d_q^2
        apply(AA,1)
        apply(AA,-8*i,1)
        apply(AA,16*i*(i-1),2)
        apply(AC,8*j,0,1)
        apply(AC,-32*i*j,1,1)
        apply(CC,16*j*(j-1),0,2)
        # 4 sign (4 d_s - 1), -16 sign d_q
        apply(A,-4*sign)
        apply(A,16*sign*i,1)
        apply(C,-16*sign*j,0,1)
    return {k:v for k,v in out.items() if v}


if __name__ == "__main__":
    from moments import tensor, inner, derivatives, F
    w = tensor()
    n = inner(w,w)
    K = operator(w)
    mean = F(inner(w,K),SCALE*n)
    size = F(inner(K,K),SCALE**2*n)
    print(len(w),len(K),float(mean),float(size)**0.5)
    d,t = derivatives(w,n)
    assert mean == (t-d)/2, (float(mean),float((t-d)/2))
