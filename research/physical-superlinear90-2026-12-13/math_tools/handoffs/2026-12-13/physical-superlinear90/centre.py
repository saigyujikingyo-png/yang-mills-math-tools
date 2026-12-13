"""Centre and winding checks. Exact quaternion quadrature for affine products."""
from fractions import Fraction as F
from itertools import product
from math import comb


def mul(a, b):
    s, x, y, z = a
    t, u, v, w = b
    return (s*t - x*u - y*v - z*w, s*u + t*x + y*w - z*v,
            s*v + t*y + z*u - x*w, s*w + t*z + x*v - y*u)


def test_characters():
    # Directed incidence of K4.
    edges = [(i, j) for i in range(4) for j in range(i)]
    b = [[(i == k) - (j == k) for i, j in edges] for k in range(4)]
    assert all(sum(p*q for p, q in zip(b[i], b[j])) == 4*(i == j)-1
               for i in range(4) for j in range(4))
    w = []
    for n in range(7):
        y = sum((int(a == b) - int(a == b+1))*comb(a+2, 2)*comb(b+2, 2)*comb(n-a-b+2, 2)
                for a in range(n+1) for b in range(n+1-a))
        w.append(y)
    assert w == [1, 0, 6, 1, 21, 6, 56]
    # q=3−2√2 in the quadratic field, q²−6q+1=0 and 0<q<1.
    a, c = 3, -2
    assert (a*a + 2*c*c - 6*a + 1, 2*a*c - 6*c) == (0, 0)
    assert (a-1)**2 < 2*c*c < a*a and c < 0 < a-1
    n0, n1 = 4, 64
    y0, y1 = F(57,100), F(313,100)
    slope=(y1-y0)/(F(1,n0)-F(1,n1))
    assert y1+slope/n1-slope/n0 == y0
    assert 1/(3*F(2718,1000)*(2**22-1)**3) < F(167,10**23)
    return w


def test_noise():
    # At most two powers per noise block. Axis distribution has exact mean
    # zero and covariance I. Conditionally arbitrary unit quaternions remain.
    axes = [tuple(sign*2*(k == i) for k in range(4)) for sign in [-1,1] for i in range(4)]
    identity = (1,0,0,0)
    a = [(1,2,2,0), (-2,2,0,1), (1,-2,2,0), (2,0,1,2), (2,-2,0,-1)]
    assert all(sum(x*x for x in v)==9 for v in a)
    tests = samples = 0
    for n in range(1, 6):
        # beta=9. Multiply by 3 every time.
        w = identity
        for v in a[:n]:
            w = mul(w, v)
        first = second = 0
        for noise in product(axes, repeat=n):
            o = identity
            for v, z in zip(a, noise):
                o = mul(o, tuple(x+y for x,y in zip(v,z)))
            first += o[0]
            second += o[0]**2
            samples += 1
        assert first == w[0]*8**n
        assert F(second,8**n)-w[0]**2 == F(13**n-9**n, 4)
        tests += 1
    return tests, samples


def electric_rational():
    # Two adjacent copies on a single electric ring. Compare the exact first
    # winding eigenvalue when I_2/I_1 is given by its bounding series.
    tests = 0
    for b in [F(2),F(3),F(8),F(16),F(32),F(64),F(128)]:
        lo, hi = [], []
        for n in [1,2]:
            term = (b/2)**n / n
            s = term
            for j in range(1,257):
                term *= (b/2)**2 / (j*(j+n))
                s += term
            assert (b/2)**2 < 257**2/4
            lo.append(s)
            hi.append(s+term/3)
        assert hi[1] < lo[0]
        for l in [2,3,4,6,8,12,16]:
            first = (lo[1]/hi[0])**l
            assert 0 < first < 1
            assert 1-first <= ((1+4/b)**l-1)/2
            tests += 1
    return tests


def maxwell():
    # Free two-polarisation gas. The subcube alone is enough, with
    # 2*pi*sqrt(3)/8 < 2 and exp(2)<8.
    assert F(22,7)**2*3/16 < 4
    for m in [32,64,128,256,512,1024,2048]:
        lattice=((2*(m//8)+1)**3-1)
        assert lattice > F(m**3,64)
        assert lattice//4 > 2*m.bit_length()
    return 7


def run():
    w = test_characters()
    a,b = test_noise()
    print("K4:",w,"quaternion products",a,"noise tuples",b,
          "electric rings",electric_rational(),"Maxwell subcubes",maxwell())


if __name__ == "__main__":
    run()
