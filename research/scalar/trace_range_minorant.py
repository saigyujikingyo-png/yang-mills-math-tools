"""Exact rational lower certificate for the once-differenced stress-trace window."""

from fractions import Fraction
from math import factorial, gcd, lcm


SCALE = 1_000_000
THRESHOLD = 607_000
CLOSE_THRESHOLD = 606_531
# All entries denote x = entry / SCALE. The simple threshold is listed separately.
LOWER = (
    102, 1303, 4201, 9078, 16097, 25328, 36792, 50476, 66346,
    84349, 104416, 126464, 150398, 176110, 203482, 232384, 262679,
    294220, 326854, 360419, 394749, 429674, 465017, 500601, 536247,
    571773,
)
UPPER = (
    641747, 675838, 709099, 741358, 772452, 802222, 830516, 857191,
    882113, 905163, 926235, 945250, 962182, 977192,
)

# A shorter range, with a simple zero at x=0, stops at W(72h).
SHORT_LOWER = (
    840, 4086, 10078, 18927, 30667, 45290, 62754, 82984, 105885,
    131333, 159186, 189282, 221439, 255461, 291135, 328235, 366524,
    405757, 445678, 486028, 526542, 566955,
)
SHORT_UPPER = (
    646413, 684936, 722313, 758301, 792665, 825183, 855651, 883884,
    909720, 933038, 953790, 972163,
)

# A sparser rule has a zero of order 37 at x=0 and P(1)=1.
SPARSE_LOWER = (
    207282, 257733, 304507, 349837, 394363, 438278, 481593, 524236, 566086,
)
SPARSE_UPPER = (
    646820, 685383, 722524, 758080, 791893, 823813, 853701, 881432,
    906898, 930028, 950819, 969526,
)

# The true cutoff lies just below CLOSE_THRESHOLD/SCALE.
CLOSE_LOWER = (
    163, 2195, 6971, 14676, 25380, 39094, 55789, 75399, 97834, 122974,
    150677, 180777, 213090, 247413, 283526, 321195, 360171, 400197,
    441006, 482324, 523871, 565368,
)
CLOSE_UPPER = (
    647082, 686744, 725247, 762331, 797746, 831255, 862641, 891714,
    918323, 942407, 964211,
)

# Each center below is replaced by two rational nodes, (center ± 1000)/10**13.
DUAL68 = (
    7100905270, 34681729779, 86965720222, 166520193645, 274816122191,
    412444748836, 579373497382, 775119215649, 998847849388,
    1249432401939, 1525489953892, 1825408523155, 2147369100035,
    2489365515654, 2849223494486, 3224619584294, 3613100312242,
    4012101727484, 4418969383852, 4830978755200, 5245356043213,
    5659299325525, 6474664514838, 6870536449865, 7254919168474,
    7625199575631, 7978874195297, 8313580341771, 8627139106547,
    8917628175490, 9183540802234, 9424255058325, 9642196206276,
)
DUAL66 = (
    9043657251, 44207337194, 109275525982, 205468919254, 333165415109,
    492225335312, 682112164307, 901952876526, 1150575072728,
    1426534052896, 1728135358793, 2053455397132, 2400361464282,
    2766531862186, 3149476460174, 3546557867563, 3955013268623,
    4371976901692, 4794503120875, 5219589953972, 5644203060501,
    6479854748712, 6884882466665, 7277464648516, 7654775062719,
    8014107468587, 8352907454871, 8668814185740, 8959727746393,
    9223951595375, 9460608695390, 9671566360533,
)


def multiply_linear(poly, constant, linear):
    """Multiply an ascending integer coefficient list by constant + linear*t."""
    result = [0] * (len(poly) + 1)
    for degree, coeff in enumerate(poly):
        result[degree] += constant * coeff
        result[degree + 1] += linear * coeff
    return result


def evaluate(poly, point):
    value = 0
    for coeff in reversed(poly):
        value = value * point + coeff
    return value


def derivative(poly):
    return [i * coeff for i, coeff in enumerate(poly) if i]


def certificate(lower, upper, origin_order=0, endpoint=False, threshold=THRESHOLD):
    """Return ascending integers a and d > 0 such that P(x) = sum a[k]*x**k/d."""
    nodes = lower + (threshold,) + upper
    assert all(left < right for left, right in zip((0,) + nodes, nodes + (SCALE,)))
    assert threshold >= CLOSE_THRESHOLD

    # In t = SCALE*x, B has all specified zeros except its own upper node.
    terms = []
    for point in upper + ((SCALE,) if endpoint else ()):
        base = [0] * origin_order + [-threshold, 1]
        if endpoint and point != SCALE:
            base = multiply_linear(base, SCALE, -1)
        for root in lower + upper:
            if root != point:
                base = multiply_linear(multiply_linear(base, -root, 1), -root, 1)
        value = evaluate(base, point)
        assert value > 0
        if point == SCALE:
            terms.append((base, value))
            continue
        slope = evaluate(derivative(base), point)
        numerator = multiply_linear(base, value + point * slope, -slope)
        terms.append((numerator, value**2))

    denominator = lcm(*(d for _, d in terms))
    coeff_t = [0] * len(terms[0][0])
    for numerator, d in terms:
        factor = denominator // d
        for i, coef in enumerate(numerator):
            coeff_t[i] += factor * coef
    deriv_t = derivative(coeff_t)
    degree = origin_order + 2 * (len(lower) + len(upper)) + int(endpoint)
    assert len(coeff_t) == degree + 1 and coeff_t[-1] != 0
    assert all(val == 0 for val in coeff_t[:origin_order])
    if endpoint:
        assert evaluate(coeff_t, SCALE) == denominator
    for node in nodes:
        assert evaluate(coeff_t, node) == (denominator if node in upper else 0)
        if node != threshold:
            assert evaluate(deriv_t, node) == 0

    coeff_x = [val * SCALE**i for i, val in enumerate(coeff_t)]
    common = gcd(denominator, *coeff_x)
    return [val // common for val in coeff_x], denominator // common


def trace_moment(j):
    return Fraction(1, (j + 1)**8) - Fraction(2, (j + 2)**8) + Fraction(1, (j + 3)**8)


def verify(lower, upper, origin_order, endpoint, bracket, threshold=THRESHOLD):
    coeff, denom = certificate(lower, upper, origin_order, endpoint, threshold)
    moments = [trace_moment(j) for j in range(len(coeff))]
    norm = moments[0]
    exact = sum(a * m for a, m in zip(coeff, moments)) / (denom * norm)
    assert Fraction(bracket, 10**17) < exact < Fraction(bracket + 1, 10**17)

    # Raw W(kh) coefficients of the strict, unnormalized test.
    target = Fraction(4, 10**9)
    difference_weights = [Fraction(a, denom) for a in coeff]
    difference_weights[0] -= target
    raw_weights = [Fraction(0)] * (len(coeff) + 2)
    for j, weight in enumerate(difference_weights):
        raw_weights[j] += weight
        raw_weights[j + 1] -= 2 * weight
        raw_weights[j + 2] += weight
    assert sum(raw_weights) == 0
    assert sum(w / (j + 1)**8 for j, w in enumerate(raw_weights)) == (exact - target) * norm
    abs_sum = sum(abs(w) for w in raw_weights)
    weighted_sum = sum(abs(w) / (j + 1)**8 for j, w in enumerate(raw_weights))
    if origin_order == 0 and not endpoint:
        assert (exact - target) * norm > Fraction(112, 10**54) * weighted_sum
    print(f"degree {len(coeff)-1}; origin order {origin_order}; "
          f"{sum(bool(c) for c in raw_weights)} raw readings")
    print(f"normalized integral {float(exact):.16g}; margin {float(exact - target):.12g}")
    print(f"absolute coefficient sum on raw times {float(abs_sum):.9e}")
    print(f"sufficient relative accuracy on all UV-scaled raw readings "
          f"{float((exact-target)*norm/weighted_sum):.9e}")


def verify_dual(centers, threshold, bracket):
    """Positive rational weights matching all moments up to len(nodes)-1."""
    scale = 10**13
    pinned = threshold * (scale // SCALE)
    left = (CLOSE_THRESHOLD - 1) * (scale // SCALE)
    right = THRESHOLD * (scale // SCALE)
    nodes = sorted([1, pinned, scale - 1] +
                   [p + offset for p in centers for offset in (-1000, 1000)])
    assert all(a < b for a, b in zip(nodes, nodes[1:]))
    assert all(t < left or t > right or t == pinned for t in nodes)
    degree = len(nodes) - 1
    norm = trace_moment(0)
    moments = [scale**j * trace_moment(j) / norm for j in range(degree + 1)]
    denominator = lcm(*(m.denominator for m in moments))
    exact_moments = [m.numerator * (denominator // m.denominator) for m in moments]

    product = [1]
    for node in nodes:
        product = multiply_linear(product, -node, 1)
    weights = []
    for node in nodes:
        # Divide the product by t-node; the normalized quotient is a cardinal.
        quotient = [0] * (degree + 1)
        quotient[-1] = 1
        for j in reversed(range(degree)):
            quotient[j] = product[j + 1] + node * quotient[j + 1]
        assert product[0] == -node * quotient[0]
        weight = Fraction(sum(c * m for c, m in zip(quotient, exact_moments)),
                          denominator * evaluate(quotient, node))
        assert weight > 0
        weights.append(weight)

    # Shared integer denominator verifies every moment without accumulated rounding.
    common = lcm(denominator, *(w.denominator for w in weights))
    integer_weights = [w.numerator * (common // w.denominator) for w in weights]
    for j, moment in enumerate(exact_moments):
        assert sum(w * t**j for w, t in zip(integer_weights, nodes)) == moment * (common // denominator)
    tail = sum(w for w, t in zip(weights, nodes) if t > pinned)
    assert Fraction(bracket, 10**17) < tail < Fraction(bracket + 1, 10**17)
    assert tail < Fraction(4, 10**9)
    print(f"positive quadrature through degree {degree}; tail {float(tail):.16g}; "
          f"smallest weight {float(min(weights)):.9e}")


if __name__ == "__main__":
    # The tail after degree ten starts with term 11 and decays at ratio ≤1/24.
    exp_lower = sum(Fraction(1, 2**j * factorial(j)) for j in range(11))
    exp_upper = exp_lower + Fraction(24, 23 * 2**11 * factorial(11))
    assert Fraction(CLOSE_THRESHOLD - 1, SCALE) * exp_upper < 1
    assert Fraction(CLOSE_THRESHOLD, SCALE) * exp_lower > 1
    verify(LOWER, UPPER, 0, False, 442709826)
    verify(SHORT_LOWER, SHORT_UPPER, 1, False, 405562816)
    verify(SPARSE_LOWER, SPARSE_UPPER, 37, True, 401640658)
    verify(CLOSE_LOWER, CLOSE_UPPER, 0, True, 402909972, CLOSE_THRESHOLD)
    verify_dual(DUAL68, THRESHOLD, 397624427)
    verify_dual(DUAL66, CLOSE_THRESHOLD - 1, 395963688)
