"""Independent one-dimensional audit of the separable comparison in rStation 7."""
from fractions import Fraction as F


def compare(ell, E, n=5000):
    # Lower inertia comparison on [0,12] with u(0)=0 and free right end.
    # A/C and B/C are endpoint values of a linear lower bound for the potential.
    P, Q = E.numerator, E.denominator
    D = 10**22
    old = right = edge = count = 0
    for j in range(12*n + 1):
        if j == 12*n:
            left = 0
        else:
            C = n*Q
            A = j*Q-n*P
            B = A+Q
            if ell:
                assert ell == 1
                if j == 0:
                    A += 2*n*n*C
                    B += 2*n*n*C
                else:
                    k = 2*j+1
                    A = A*k**3 + 8*n*n*(k+2)*C
                    B = B*k**3 + 8*n*n*(k-2)*C
                    C *= k**3
            T = 4*n*n*C + min(A,B)
            assert T > 0
            R = max(A*A,B*B)
            den = 12*n*n*C*T
            a = D*(A*T-R)//den
            b = D*(B*T-R)//den
            left = D+3*a+b
        if j:
            pivot = right + left
            if j > 1:
                pivot += (-edge*edge)//old
            assert pivot != 0
            count += pivot < 0
            old = pivot
        if j < 12*n:
            right, edge = D+a+3*b, -D+a+b
    return count


def main():
    assert __debug__
    a = F("2.33810736")
    b = F("4.08794930")
    c = F("3.36125")
    indices = [compare(0,a),compare(0,b),compare(1,c)]
    assert indices == [0,1,0]
    threshold = min(a+b/2,c+a/2)
    assert threshold > F("4.382082")
    assert threshold - F("4.116719737") > F(".2653")
    print("separable indices:", indices, "singlet lower bound:", threshold)


if __name__ == "__main__":
    main()
