"""Integer certificate for a three-axis SU(2) box. See CERTIFICATE.md."""
from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt

LENGTHS = (4, 7, 8)
VOLUME = 224
BITS = 100
ONE = 1 << BITS
OMEGA_ERR = ONE >> 42
ANGLE_SCALE = 10**7
TEST_NODES = (
    (0, 0, 0),
    (8026, 14065, 15029),
    (32134, 56195, 60030),
    (72412, 126194, 134741),
    (129009, 223736, 238726),
    (202133, 348364, 371378),
    (292052, 499498, 531924),
    (399093, 676427, 719425),
    (523645, 878325, 932786),
    (666156, 1104245, 1170767),
    (827137, 1353132, 1431987),
    (1007156, 1623829, 1714946),
    (1206838, 1915085, 2018041),
    (1426866, 2225571, 2339586),
    (1667966, 2553893, 2677838),
    (1930906, 2898604, 3031027),
    (2216478, 3258230, 3397386),
    (2525475, 3631279, 3775184),
    (2858670, 4016272, 4162757),
    (3216772, 4411755, 4558542),
    (3600384, 4816324, 4961101),
    (4009945, 5228643, 5369140),
    (4445666, 5647464, 5781529),
    (4907459, 6071638, 6197298),
    (5394865, 6500134, 6615641),
    (5906985, 6932043, 7035900),
    (6442424, 7366584, 7457554),
    (6999251, 7803102, 7880200),
    (7574983, 8241062, 8303532),
    (8166608, 8680036, 8727323),
    (8770628, 9119686, 9151408),
    (9383152, 9559747, 9575664),
    (10000000, 10000000, 10000000),
)


def pi_floor():
    # The Machin identity follows by applying the tangent addition formula
    # and using 0 < 4 arctan(1/5) - arctan(1/239) < pi/2.
    def bounds(den):
        f = sum(Fraction((-1)**k, den**(2*k+1)*(2*k+1)) for k in range(32))
        return f, f + Fraction(1, den**65*65)
    a, b = bounds(5)
    c, d = bounds(239)
    lo = (ONE*(16*a-4*d))//1
    hi = (ONE*(16*b-4*c))//1
    assert lo == hi and 3*ONE < lo < hi+1 < Fraction(22, 7)*ONE
    return lo


PI = pi_floor()
COS_DIVISORS = [ONE*(2*k-1)*(2*k) for k in range(1, 23)]
assert 22**46*ONE < 7**46*factorial(46)
LOG_COEFF = [2*ONE//(2*k+1) for k in range(15, -1, -1)]


@lru_cache(maxsize=None)
def axis(length, num, den):
    """Lower bound for Q(2-2cos((2 pi k + pi num/den)/length))."""
    assert 0 <= num <= den
    out = []
    for k in range(length):
        D = length*den
        a = 2*k*den + num
        x = PI * min(a, 2*D-a) // D
        xx = x*x >> BITS
        val = term = ONE
        for j, divisor in enumerate(COS_DIVISORS, 1):
            term = term*xx//divisor
            val += -term if j % 2 else term
        out.append(max(0, 2*(ONE-val)-1024))
    return out


def log_tail(u):
    """Lower bound for Q log((1+v)/(1-v)) at u=floor(Qv), 0<=v<=1/3."""
    u2 = u*u >> BITS
    r = 0
    for a in LOG_COEFF:
        r = a + (r*u2 >> BITS)
    return r*u >> BITS


LOG_TWO = log_tail(ONE//3)
# Bound the two contributions from the input and log truncation independently.
assert 79*(1 << 50) + 2 + 4*(ONE//10**16+100) < OMEGA_ERR
assert Fraction(2, 33*3**33)*Fraction(9, 8) < Fraction(1, 10**16)


def omega(s):
    """Lower bound for Q omega of the true eigenvalue when s is rounded down."""
    y = (2*ONE+s+isqrt(s*(s+4*ONE)))//2
    j = y.bit_length()-1-BITS
    unit = ONE << j
    assert 0 <= j <= 3 and unit <= y < 2*unit
    v = ((y-unit) << BITS)//(y+unit)
    return j*LOG_TWO + log_tail(v)


def total_angles(a, den):
    x, y, z = [axis(size, n, den) for size, n in zip(LENGTHS, a)]
    return sum(omega(i+j+k) for i in x for j in y for k in z)


BASE = total_angles((0, 0, 0), 1)
PAD = VOLUME*OMEGA_ERR


def psi(a, den):
    if not any(a):
        return 0, 0
    v = total_angles(a, den)-BASE
    return max(0, v-PAD), v+PAD


def nodes(sub):
    yield TEST_NODES[0]
    for x, y in zip(TEST_NODES, TEST_NODES[1:]):
        for j in range(1, sub+1):
            yield tuple((sub-j)*a + j*b for a, b in zip(x, y))


def certificate(sub=16):
    D = sub*ANGLE_SCALE
    n = (len(TEST_NODES)-1)*sub
    scales = tuple(56//size for size in LENGTHS)
    assert all(a*b == 56 for a, b in zip(scales, LENGTHS))
    price = [0, 0, 0]
    upper = lower = 0
    x = (0, 0, 0)
    points = nodes(sub)
    assert next(points) == x
    for y in points:
        increments = [a*(v-u) for a, u, v in zip(scales, x, y)]
        assert min(increments) > 0
        lo, hi = psi(y, D)
        upper += isqrt(56*hi*ONE*sum(t*t for t in increments)) + 1
        for i, dx in enumerate(increments):
            lower += dx*isqrt(56*price[i]*ONE)
            vertex = y[:i] + (x[i],) + y[i+1:]
            price[i] += max(0, lo-psi(vertex, D)[1])
        x = y
    assert x == (D,)*3
    low = Fraction(4*PI*lower, 56*D*ONE**2)
    high = Fraction(4*(PI+1)*upper, 56*D*ONE**2)
    # The identical-angle path is integrated independently by lower endpoints.
    d2 = sum(t*t for t in scales)
    direct = sum(isqrt(56*psi((j,)*3, n)[0]*ONE*d2) for j in range(n))
    straight = Fraction(4*PI*direct, 56*n*ONE**2)
    return low, high, straight


def check():
    lo, hi, straight = certificate()
    assert Fraction(18268, 1000) < lo <= hi < Fraction(18349, 1000)
    assert straight > Fraction(18482, 1000)
    assert straight-hi > Fraction(133, 1000)
    print("K12 three-axis SU(2), L=4,7,8, 512 segments on half-path")
    print("enclosures 18.268 < S < 18.349 < 18.482 < same-angle action")
    print("finite bounds shown to six decimals", *(f"{float(t):.6f}" for t in (lo, hi, straight)))


if __name__ == "__main__":
    check()

