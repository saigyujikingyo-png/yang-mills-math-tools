"""SU(2) Gaussian trials by integer operations. Matrix inversion is only a proposal."""
from fractions import Fraction as F
from functools import lru_cache


# Basis s^i q^j d^k times 1, U or V, labelled by m=0,1,2 respectively.
def degree(i, j, k, m):
    return 2*(i + 2*j + 3*k + m)


def laplacian(i, j, k, m):
    out = {}

    def add(a, b, c, value, n=m):
        if value:
            assert min(a,b,c) >= 0 and degree(a,b,c,n) == degree(i,j,k,m) - 2
            key = a, b, c, n
            out[key] = out.get(key, 0) + value
    # Scalar Laplacian plus derivatives hitting s^i and the tensor together.
    add(i-1, j, k, i*(18+4*(i-1)+16*j+24*k+8*m))
    add(i+1, j-1, k, j*(8+4*(j-1)+16*k))
    add(i, j+1, k-1, k*(2+4*(k-1)))
    add(i, j-2, k+1, 12*j*(j-1))
    if m == 1:
        add(i, j-1, k, -8*j, 2)
    if m == 2:
        add(i, j, k, -4-8*k, 1)
        add(i+1, j-1, k, 8*j, 2)
    return out


@lru_cache(None)
def moment(i, j, k):
    if i == j == k == 0:
        return 1
    terms = laplacian(i, j, k, 0)
    total = sum(value * moment(a, b, c) for (a,b,c,m),value in terms.items())
    quotient, remainder = divmod(total, degree(i,j,k,0))
    assert not remainder
    return quotient


@lru_cache(None)
def pair(i, j, k, m, n):
    if m == 0:
        assert n == 0
        return moment(i,j,k)
    if m == n == 1:
        return 2*moment(i+2,j,k)-6*moment(i,j+1,k)
    if m == n == 2:
        return 2*moment(i,j+2,k)-6*moment(i+1,j,k+1)
    assert {m, n} == {1, 2}
    return 9*moment(i,j,k+1)-moment(i+1,j+1,k)


def gram(term, other):
    i,j,k,m = term
    a,b,c,n = other
    return pair(i+a, j+b, k+c, m, n)


def image(term, p, q):
    # exp(|y|^2/4) (8 p^2 q h_x) exp(-|y|^2/4), y = sqrt(2p/q) x.
    i,j,k,m = term
    cube = p**3
    out = {t:-8*cube*v for t,v in laplacian(*term).items()}
    out[term] = (36 + 8*degree(*term))*cube
    out[i+1,j,k,m] = -2*cube
    out[i,j+1,k,m] = q**3
    return out


def basis(D, spin):
    tags = (0,) if spin == 0 else (1, 2)
    return [(e-m-3*k-2*j,j,k,m) for e in range(D//2+1) for m in tags
            for k in range((e-m)//3+1) for j in range((e-m-3*k)//2+1)]


def apply_h(v, p, q):
    out = {}
    for term, coefficient in v.items():
        for t, w in image(term, p, q).items():
            out[t] = out.get(t, 0)+w*coefficient
    return out


def inner(v, w):
    return sum(a*sum(b*gram(t, u) for u,b in w.items()) for t,a in v.items())


def stats(v, p, q):
    w = apply_h(v, p, q)
    scale = 8*p*p*q
    norm = inner(v,v)
    assert norm > 0
    mean = F(inner(v,w), scale*norm)
    variance = F(inner(w,w), scale**2*norm) - mean**2
    assert variance > 0
    return mean, variance


def mul(matrix, v):
    return [sum(a*b for a,b in zip(row,v)) for row in matrix]


def factor(matrix, D):
    # Integer-scaled inversion of the lower triangle. Its accuracy is NOT assumed.
    for k, row in enumerate(matrix):
        pivot = row[k]
        assert pivot != 0
        for i in range(len(matrix)-1,k,-1):
            ri = matrix[i]
            a = ri[k]
            b = D*a//pivot
            for j in range(k+1, i+1):
                ri[j] -= b*matrix[j][k]//D
            ri[k] = b


def solve(factorized, rhs, D):
    n = len(rhs)
    for i,r in enumerate(factorized):
        rhs[i] -= sum(r[j]*rhs[j] for j in range(i))//D
    for i,r in enumerate(factorized):
        rhs[i] = D*rhs[i]//r[i]
    for j in reversed(range(n)):
        rhs[j] -= sum(factorized[i][j]*rhs[i] for i in range(j+1,n))//D
    return rhs


def propose(spin, degree_cutoff, alpha, shift, repetitions=2, precision=100):
    p, q = alpha.numerator, alpha.denominator
    tags = basis(degree_cutoff, spin)
    n = len(tags)
    g = [[gram(t,u) for u in tags] for t in tags]
    M = []
    a = shift.denominator
    b = shift.numerator * 8*p*p*q
    D = 10**precision
    for i, t in enumerate(tags):
        w = image(t,p,q)
        M.append([D*(a*sum(c*gram(x,u) for x,c in w.items()) - b*g[i][j])
                  for j,u in enumerate(tags[:i+1])])
    factor(M,D)
    v = [D]+[0]*(n-1)
    for _ in range(repetitions):
        v = solve(M,mul(g,v),D)
        norm = max(map(abs,v))
        v = [x*D//norm for x in v]
    return dict(zip(tags,v))


def show(spin, cutoff, alpha, shift, repetitions=2, precision=100):
    v = propose(spin, cutoff, alpha, F(shift), repetitions, precision)
    m, w = stats(v, alpha.numerator, alpha.denominator)
    print(spin,cutoff,str(alpha),len(v),format(float(m),'.14f'),
          format(float(w),'.4g'),format(float(m-w/(F(32,5)-m)),'.14f'),flush=True)
