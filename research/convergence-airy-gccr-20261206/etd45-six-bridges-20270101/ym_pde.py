"""Exact finite controls for PDE-A,B,C,DE,F. No Wilson sampling or proof replay."""
from fractions import Fraction as Q


def require(b):
    if not b:
        raise ArithmeticError("failed exact control")


def gaussian():
    # X_i independent. S = sum b_i X_i + independent noise.
    for n in range(1, 65):
        tail = Q(1, 2**n)
        for i in range(n, 0, -1):
            b2 = Q(1, 2**i)
            tail += b2
            require(b2 / tail == Q(1, 2))
        require(tail == 1)
        # Relative variance left in the normalized collective source.
        require((1 - sum(Q(1, 2**i) for i in range(1, n+1))) == Q(1, 2**n))


def delayed():
    # R has superdiagonal 2,1/8 alternately. ||R^2|| <= 1/4.
    for n in range(2, 26):
        r = [Q(2) if i % 2 == 0 else Q(1, 8) for i in range(n-1)]
        require(max(r) == 2)
        require(all(x*y <= Q(1, 4) for x,y in zip(r, r[1:])))
        # Inverse of I+R. Check induced l1 and linfinity bounds exactly.
        a = [[Q(int(i == j)) for j in range(n)] for i in range(n)]
        for i in reversed(range(n-1)):
            for j in range(i+1, n):
                a[i][j] = -r[i]*a[i+1][j]
        # Check (I+R)a=I and a(I+R)=I, not only the resulting norms.
        for i in range(n):
            for j in range(n):
                require(a[i][j]+(r[i]*a[i+1][j] if i+1<n else 0)==(i==j))
                require(a[i][j]+(a[i][j-1]*r[j-1] if j>0 else 0)==(i==j))
        require(max(sum(map(abs, row)) for row in a) <= 4)
        require(max(sum(map(abs, row)) for row in zip(*a)) <= 4)


def windows():
    # h=2 gives g=(1,1)/sqrt(2), rho_1=1/2 and rho_{d>=2}=0.
    for n in range(3, 28):
        for d in range(1, n):
            overlap = sum(Q(1,2) for k in range(-1, n) if k <= 0 <= k+1
                          and k <= d <= k+1)
            require(overlap == (Q(1, 2) if d == 1 else 0))
        # A=(2I-S-S*)/4, exact 2-site lambda=1/4, b1=1/4.
        require(Q(1,4) - 2*(1-Q(1,2))*Q(1,4) == 0)
        require(Q(1,2*n) == Q(1,2)-Q(n-1,2*n))  # constant trial
        # Hidden rank-one direction A=I-J/n. Window lower bound 1-2/n.
        require(1-Q(2,n) > 0 and 1-n*Q(1,n) == 0)


def one_loss():
    # Scalar spectral measures on two atoms, including 0 and 1.
    for N in (1, 2, 5, 13):
        a, b = Q(1,N), Q(1,5)
        phi = lambda u: 1-(1-a*u)**(2*N)+b*u
        for i in range(9):
            for j in range(9):
                x, y = Q(i,8)/a, Q(j,8)/a
                u = (2*x+y)/3
                require((2*phi(x)+phi(y))/3 <= phi(u) <= (2*N*a+b)*u)
    # Noncommuting cut: H on centered two-dimensional test space.
    # T=I-1/2 [[1,-1],[-1,1]], S=diag(0,1), ||ad_S^2 T||=1/2.
    for k in range(1, 21):
        a = Q(1,2**k)
        require(Q(1,2)/a == 2**(k-1))  # diverges


def minorization():
    # eta_i = p nu + (1-p) xi_i on two outcomes.
    for i in range(1, 9):
        p = Q(i,8)
        for j in range(9):
            prob = Q(j,8)
            for k in range(9):
                x, y = p/2+(1-p)*Q(k,8), p/2+(1-p)*Q(8-k,8)
                m = prob*x+(1-prob)*y
                require(prob*x*(1-x)+(1-prob)*y*(1-y) >= p*m*(1-m))


if __name__ == "__main__":
    for name, test in (("A", gaussian), ("B", delayed), ("C", windows),
                       ("DE", one_loss), ("F", minorization)):
        test()
        print("PDE-" + name, "PASS")
