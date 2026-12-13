"""Direct checks for (58)-(60) using exact scalar quadrature and transfer moments."""
from itertools import product
from fractions import Fraction as F
from math import prod
from centre import mul


def norm2(x):
    return sum(v*v for v in x)


def direct_second():
    # Seven-point symmetric rule, exact through degree seven in each entry.
    weights = (1, 9, 45, 70, 45, 9, 1)
    assert [sum(w*x**k for w, x in zip(weights, range(-3, 4))) for k in range(8)] == [
        180*n for n in (1,0,1,0,3,0,15,0)]
    count=0
    for root in (1, 2, 3, 4, 8):
        t=F(1, root**2)
        lam=1/(2*(1+9*t+12*t*t))
        b=1+4*t-2*t*lam
        for xx in ((3,0,0,0), (1,2,2,0), (2,0,1,2)):
            assert norm2(xx)==9
            x=tuple(F(q,3) for q in xx)
            # Keep all 16 entries of the raw second moment.
            mean = [0]*4
            moment = [[0]*4 for _ in range(4)]
            r=3*root
            denom=r**3*lam.denominator
            for points in product(range(-3,4), repeat=4):
                w=prod(weights[a+3] for a in points)
                y=[root*u+3*q for u,q in zip(xx,points)]
                multiplier=(lam.denominator*r*r+
                            lam.numerator*(r*r+54-norm2(y)))
                z=[a*multiplier for a in y]
                for i in range(4):
                    mean[i]+=w*z[i]
                    for j in range(4):
                        moment[i][j]+=w*z[i]*z[j]
                count+=1
            assert tuple(F(v, 180**4*denom) for v in mean)==x
            C=[[F(v,180**4*denom**2) for v in row] for row in moment]
            assert sum(C[i][i] for i in range(4))==b
            parallel=sum(x[i]*C[i][j]*x[j] for i,j in product(range(4),repeat=2))
            perp=(b-parallel)/3
            assert parallel>=1 and perp>=0
            theta=(parallel-perp)/b
            assert -F(1,3)<=theta<=1
            assert C==[[perp*int(i==j)+(parallel-perp)*x[i]*x[j] for j in range(4)] for i in range(4)]
            # Quaternion product at two distinct links. Using the full matrices
            # handles non-diagonal real-imaginary covariances.
            units=[tuple(int(k==j) for j in range(4)) for k in range(4)]
            second=lambda a,b:sum(C[i][j]*C[k][l]*a[i][k]*b[j][l]
                                    for i,j,k,l in product(range(4),repeat=4))
            dot=[[mul(e,f)[0] for f in units] for e in units]
            assert second(dot,dot)==b*b*(1+theta**2*(4*mul(x,x)[0]**2-1))/4
    return count


def sectors():
    trials=0
    for beta in [F(1,4),F(2),F(2299188,10**6),F(2510363,10**6),F(12),F(32),F(128)]:
        # Positive Bessel series. After k=256 the next term is <1/4 of
        # the last, and the ratio decreases.
        bounds=[]
        for n in [1,2]:
            v=total=(beta/2)**n/n
            for k in range(1,257):
                v*=(beta/2)**2/(k*(n+k))
                total+=v
            assert (beta/2)**2 < F(257**2,4)
            bounds.append((total,total+v/3))
        r=bounds[1][0]/bounds[0][1]
        t=1/beta
        b=1+4*t-t/(1+9*t+12*t*t)
        assert 1+3*t<b<1+4*t
        for lengths in [(2,3,4),(4,4,4),(6,8,10),(12,12,12)]:
            for mask in range(1,8):
                n=sum(lengths[i] for i in range(3) if mask>>i&1)
                # Same algebraic test for a pure electric field on any
                # product of k cycles, using a lower bound for I2/I1.
                u=r**n
                assert 1-u*u <= u*(b**n-1)
                trials+=1
    return trials


def run():
    print("seven: independent radial tuples",direct_second(),
          "pure electric sector bounds",sectors())


if __name__=="__main__":
    run()
