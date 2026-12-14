"""Independent rational transfer checks for the quantum strip estimate.
These deliberately small Z2 periods only test the finite tensor identities.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
from geometry import matmul, power, trace


def flip(x):
    return x ^ 1


def kernel(a):
    return 4 if a == 0 else 1


def half(a):
    return 2 if a == 0 else 1


def positions(n):
    return list(product((0,1), repeat=n))


def trans(a):
    return [list(row) for row in zip(*a)]


def verify_psd(matrix):
    """Exact symmetric elimination, including zero pivots."""
    a = [list(map(Q,row)) for row in matrix]
    assert a == trans(a)
    n = len(a)
    for k in range(n):
        assert a[k][k] >= 0
        if a[k][k] == 0:
            assert not any(a[k][k:])
            continue
        for i in range(k+1,n):
            r = a[i][k]/a[k][k]
            for j in range(k+1,n):
                a[i][j] -= r*a[k][j]


def strip_test():
    # Three directions x,t,y, with y periodic of length one and t length two.
    # The cell [0,1]x[0,1] has a cut y-link at both time ends, hence Q is
    # nontrivial. The two real x-links at the time ends belong to the cell.
    virtual = positions(3)   # y(0),y(1),t bond at a fixed x
    physical = positions(4)  # y(0),y(1),x(0),x(1)
    def local(e,a,b):
        z,w,u = a
        q,r,v = b
        if (z,w) != e[:2]:
            return 0
        return (half(z^w)*half(q^r)*half(z^q)*half(w^r)
                *kernel(e[2]^e[3]^u^v))
    Vs = [[[local(e,a,b) for b in virtual] for a in virtual] for e in physical]
    # Paired virtual matrix indices with equal tangential endpoints.
    support = [(i,j) for i,a in enumerate(virtual) for j,b in enumerate(virtual)
               if a[:2] == b[:2]]
    d = len(support)
    assert d == 16
    def paired(i,j):
        return virtual[i][:2] + (virtual[i][-1],virtual[j][-1])
    def raw_transfer(a,b):
        z,w,u,v = a
        q,r,h,l = b
        magnetic = kernel(z^w)*kernel(q^r)
        return (magnetic*kernel(z^q)*kernel(w^r)*
                sum(kernel(i^j^u^h)*kernel(i^j^v^l) for i,j in positions(2)))
    R = [[raw_transfer(paired(i,j),paired(k,l)) for k,l in support] for i,j in support]
    representation = [[sum(V[i][k]*V[j][l] for V in Vs)
                       for k,l in support] for i,j in support]
    assert R == representation
    verify_psd(R)
    # One padded block. O flips the first y bit of the signal cell.
    # The output of that cell lies OUTSIDE the equal-corner subspace.
    wrong = [[sum(Vs[e][i][k]*Vs[e^8][j][l] for e in range(16))
              for k,l in support] for i,j in support]
    assert all(not any(row) for row in wrong)
    pairs = [[matmul(V,W) for W in Vs] for V in Vs]
    padded = [[sum(P[e][i][k]*P[e^8][j][l] for e in range(16) for P in pairs)
              for k,l in support] for i,j in support]
    # Two signals separated by two ordinary cells in each direction.
    n = 6
    num = trace(power(matmul(padded,R), 2))
    den = trace(power(R,n))
    assert num > 0
    # Independent physical-time expansion. The y sector is a two-layer
    # Ising ladder, and flipping y bits does not affect the x-t plaquettes.
    def yamp(a,b):
        return prod(kernel(a[i]^b[i])*half(a[i]^a[(i+1)%n])*half(b[i]^b[(i+1)%n])
                    for i in range(n))
    nom0,den0 = 0,0
    for a in positions(n):
        uf = tuple(flip(y) if i in (0,3) else y for i,y in enumerate(a))
        for b in positions(n):
            u = yamp(a,b)
            nom0 += u*yamp(uf,b)
            den0 += u*u
    assert Q(num,den) == Q(nom0,den0)
    # The entire bare trace factors into the same ladder and a 2D Z2 torus.
    # For 2n plaquettes with counting measure: 2^(2n) (5^(2n) + 3^(2n)).
    assert den == den0*2**(2*n)*(5**(2*n)+3**(2*n))

    # Q4 for non-positive Hermitian boundaries. Here the matrices are
    # diagonal in the virtual labels, so absolute values are entrywise.
    Hj = [1,-3,2,-1,-2,5,-4,3]
    Hl = [-2,3,1,-4,1,5,3,-1]
    def matrix(signless):
        a = [[0]*16 for _ in range(16)]
        for P in pairs:
            for i in range(8):
                for j in range(8):
                    w = Hj[i]*Hl[j]
                    if signless:
                        w = abs(w)
                    v = [(k,Q0[i][j]) for k,Q0 in enumerate(P) if Q0[i][j]]
                    for k,x in v:
                        for l,y in v:
                            a[k][l] += w*x*y
        return a
    tau = matrix(False)
    pos = matrix(True)
    assert any(v<0 for row in tau for v in row)
    for sgn in (-1,1):
        verify_psd([[pos[i][j]+sgn*tau[i][j] for j in range(16)] for i in range(16)])
    test_trace = sum(abs(Hj[i])*power(R,2)[r][c]*abs(Hl[k])
                     for r,(i,j) in enumerate(support) for c,(k,l) in enumerate(support)
                     if i==j and k==l)
    assert test_trace == trace(pos)
    return {"rotated_entries":d*d,"padded_flip":str(Q(num,den)),
            "unbuffered_flip":0,"envelope_trace":test_trace,
            "ordinary_partition_counting":str(den)}


def area_test():
    # Euler counts for the double of an L by R rectangle and the exact
    # exponent balance of the four corner factors.
    checks = 0
    for L,R in product((1,2,4,9,13),repeat=2):
        v = 2*(L+1)*(R+1)-2*(L+R)
        e = 2*(L*(R+1)+R*(L+1))-2*(L+R)
        assert v == 2*L*R+2 and e == 4*L*R and v-e+2*L*R==2
        for n in (4,8,12,21):
            count = n*(v+e)
            assert (n-1)*count == n*(n-1)*(6*L*R+2)
            for b in (2,4,6):
                norm = Q(-1,2)*b*n*n
                shared = Q(4*b*n*n,4)
                assert norm+shared == Q(b*n*n,2)
                checks += 1
    return checks


def check_quantum():
    return {"quantum_strip":strip_test(),"double_sphere_counts":area_test()}
