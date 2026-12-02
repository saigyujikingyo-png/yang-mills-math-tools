"""Exact upper-triangle pencil in raw separated T00 pairings and polynomial witnesses."""
import argparse
import json
from fractions import Fraction as F
from itertools import zip_longest
from math import factorial, lcm


C = F(533, 500)


def add(a, b, factor=1):
    result = list(a) + [0] * max(0, len(b) - len(a))
    for j, coefficient in enumerate(b):
        result[j] += factor * coefficient
    while len(result) > 1 and not result[-1]:
        result.pop()
    return result


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, left in enumerate(a):
        for j, right in enumerate(b):
            result[i+j] += left * right
    return result


def raw_pair_coefficients(moment_coefficients):
    # Index k means W(kh); the h/2 buffer at each end supplies the first shift.
    return [0] + multiply(moment_coefficients, [1, -2, 1])


def affine_pencil(degree):
    if degree < 0:
        raise ValueError("degree must be nonnegative")
    by_time = {k: [] for k in range(1, 2*degree + 6)}

    def entry(i, j, offset, coefficients):
        for k, value in enumerate(raw_pair_coefficients(coefficients)):
            if value:
                by_time[k+offset].append([i, j, str(value)])

    entry(0, 0, 0, [C])
    for i in range(degree+1):
        entry(0, i+1, i, [1])
        for j in range(i, degree+1):
            entry(i+1, j+1, i+j, [1, -4, 4])
    return {"size": degree+2, "upper_triangle_by_W_kh": by_time}


def chebyshev_probe(order, count=1):
    if order < 1 or count < 1:
        raise ValueError("order and count must be positive")
    # Average T_k(1-2t) in t, where t=(1-2x)^2.
    previous, current, total = [1], [1, -2], [0]
    for k in range(1, order+count):
        if k >= order:
            total = add(total, current)
        if k+1 < order+count:
            previous, current = current, add(multiply([2, -4], current), previous, -1)
    assert total[0] == count
    in_t = [-F(coefficient, count) for coefficient in total[1:]]
    in_x = [0]
    for coefficient in reversed(in_t):
        in_x = add(multiply(in_x, [1, -4, 4]), [coefficient])
    return in_x


def gain(probe):
    return add([2*c for c in probe],
               multiply([1, -4, 4], multiply(probe, probe)), -1)


def gain_kernel_coefficients(order):
    """Integer coefficients of K_order in x, in ascending powers."""
    if type(order) is not int or order < 1:
        raise ValueError("order must be a positive integer")
    # 2(1-2x)^2 K_N = 1-T_{4N}(1-2x). Divide in ascending powers.
    degree = 4*order
    chebyshev_coefficient = 1
    kernel = [0]
    for j in range(degree):
        numerator = -2*(degree-j)*(degree+j)*chebyshev_coefficient
        denominator = (j+1)*(2*j+1)
        chebyshev_coefficient, remainder = divmod(numerator, denominator)
        assert remainder == 0 and chebyshev_coefficient % 2 == 0
        previous_two = kernel[-2] if j else 0
        kernel.append(-chebyshev_coefficient//2 + 4*kernel[-1] - 4*previous_two)
    assert kernel[-2:] == [0, 0]
    return kernel[:-2]


def gain_time_coefficients(order, cap=0):
    """Coefficients of V_h(G_order-cap) indexed by k in W(kh), without a matrix."""
    return raw_pair_coefficients(add(gain_kernel_coefficients(order), [-F(cap)]))


def squared_gain_coefficients(order):
    """Integer coefficients of K_order squared, using its double-angle identity."""
    kernel = gain_kernel_coefficients(order)
    doubled = gain_kernel_coefficients(2*order)
    difference = add([4*c for c in kernel], doubled, -1)
    square = []
    for j, coefficient in enumerate(difference):
        assert coefficient % 4 == 0
        entry = coefficient//4
        if j:
            entry += 4*square[-1]
        if j >= 2:
            entry -= 4*square[-2]
        square.append(entry)
    assert square[-2:] == [0, 0]
    return square[:-2]


def density_kernel_coefficients(order):
    """Squared positive kernel normalized by its Lebesgue integral."""
    square = squared_gain_coefficients(order)
    common = lcm(*range(1,len(square)+1))
    integral = F(sum(c*(common//(j+1)) for j,c in enumerate(square)),common)
    assert integral > 0
    return [c/integral for c in square]


def range_readout_coefficients(order, mode="gain", cap=0):
    if type(order) is not int or order < 1:
        raise ValueError("order must be a positive integer")
    if mode == "density":
        return raw_pair_coefficients(add(density_kernel_coefficients(order), [-F(cap)]))
    if mode == "cross_difference":
        shifted = multiply(range_readout_coefficients(order,"cross"), [1,-1])
        return add(shifted, raw_pair_coefficients([-F(cap)]))
    orders = {"gain": ((order, 1),),
              "cross": ((order, 3), (2*order, -2)),
              "increment": ((order+1, 1), (order, -1)),
              "curvature": ((order+1, 1), (order, -2), (order-1, 1))}
    if mode not in orders:
        raise ValueError("unknown range readout")
    result = raw_pair_coefficients([-F(cap)])
    for k, coefficient in orders[mode]:
        if k:
            result = add(result, gain_time_coefficients(k), coefficient)
    return result


def evaluate(coefficients, moments):
    assert len(coefficients) <= len(moments)
    return sum(c*m for c, m in zip(coefficients, moments))


def forward_prefix():
    """Bound the first 256 gains on every decreasing tilt of the reference law."""
    # Recurrence for K_N=(1-T_{2N}(1-2t))/(2t), t=(1-2x)^2.
    t = [1, -4, 4]
    d = add([1], t, -1)
    factor = add(add([2], t, -16), multiply(t, t), 16)
    forcing = [8*c for c in d]
    previous, current = [0], [4*c for c in d]
    last = 512
    base = lcm(*range(1, 4*last+2))
    common = base**6
    inverse = [common//k**6 for k in range(1, 4*last+2)]
    moments = [v-2*w+y for v,w,y in zip(inverse, inverse[1:], inverse[2:])]
    common8 = base**8
    inverse8 = [common8//k**8 for k in range(1, 4*last+2)]
    moments8 = [v-2*w+y for v,w,y in zip(inverse8, inverse8[1:], inverse8[2:])]
    maximum, argmax = 0, 0
    gamma6_pair, gamma8_pair = [], []
    for order in range(1, last+1):
        if order <= 256 or order >= last-1:
            value = evaluate(current, moments)
            if order <= 256 and value > maximum:
                maximum, argmax = value, order
            if order >= last-1:
                gamma6_pair.append(F(value,moments[0]))
                gamma8_pair.append(F(evaluate(current,moments8),moments8[0]))
        if order < last:
            previous, current = current, add(add(multiply(factor,current), previous,-1), forcing)
    # The positive and negative summands in the incomplete Gamma integral
    # use opposite rational endpoints for log(64).
    m = 8
    log_lo = 12*sum(F(1,(2*j+1)*3**(2*j+1)) for j in range(m))
    log_hi = log_lo+F(54,4*(2*m+1)*3**(2*m+1))
    def tail(rate, point):
        series = sum((rate*point)**i/factorial(i) for i in range(6))
        return series / (64**rate * rate**6)
    normalization = F(moments[0],common)
    mass_lo = (tail(1,log_lo)-2*tail(2,log_hi)+tail(3,log_lo))/normalization
    assert mass_lo > F(7779,10000)
    assert F(maximum,moments[0]) < F(817,1000)
    assert F(817,1000)/mass_lo < F(1024,961) < C
    assert min(gamma6_pair) > F(109,100) > C
    assert sum(gamma8_pair) < C
    return {"positive_orders_all_physical_sources":256,
            "physical_gain_upper":"1024/961",
            "reference_maximizer_first_256":argmax,
            "reference_max_first_256":float(F(maximum,moments[0])),
            "reference_mass_below_one_over_64_lower":float(mass_lo),
            "reference_gains_511_and_512":list(map(float,gamma6_pair)),
            "grade_eight_gains_511_and_512":list(map(float,gamma8_pair)),
            "grade_eight_pair_sum":float(sum(gamma8_pair))}


def grade_eight_envelope(order=3000):
    """Outward rational integral of min(4*N^2,1/(1-2x)^2) in the UV comparison."""
    b = lambda j: F(1,(j+1)**8)-F(2,(j+2)**8)+F(1,(j+3)**8)
    # On [0,1/4], replace the positive power-series tail by a single moment.
    degree = 9
    left = sum((j+1)*2**j*b(j) for j in range(degree+1))
    left += 4*(degree+2)*2**(degree+1)*b(degree+1)
    left /= b(0)
    def primitive(x):
        s = x-F(1,2)
        if abs(s) <= F(1,4*order):
            return 4*order**2*s
        return (1 if s>0 else -1)*(2*order-1/(4*abs(s)))
    def upper_log(x):
        z = (1-x)/(1+x)
        n = 12
        return (2*sum(z**(2*j+1)/(2*j+1) for j in range(n))
                + 2*z**(2*n+1)/((2*n+1)*(1-z*z)))
    grid, scale = 1024, 10**16
    normalization = factorial(7)*b(0)
    upper_units = 0
    for j in range(grid//4,grid):
        x, next_x = F(j,grid), F(j+1,grid)
        cell = (primitive(next_x)-primitive(x))*upper_log(x)**7*(1-x)**2/normalization
        upper_units += -((-cell.numerator*scale)//cell.denominator)
    upper = left+F(upper_units,scale)
    assert upper < C
    return {"simultaneous_orders":order,"upper":float(upper),"strict_upper_rounded_up":
            str(F(-((-upper.numerator*10**8)//upper.denominator),10**8))}


def check():
    base = [F(1, k**6) for k in range(1, 8)]
    s = [base[j] - 2*base[j+1] + base[j+2] for j in range(5)]
    h0, h1, h2 = [s[j] - 4*s[j+1] + 4*s[j+2] for j in range(3)]
    linear = (s[0]+6*s[1])**2 / (s[0]*(h0+12*h1+36*h2))
    optimum = (h2*s[0]**2-2*h1*s[0]*s[1]+h0*s[1]**2)/(s[0]*(h0*h2-h1**2))
    assert C < linear < optimum and h0*h2 > h1*h1
    for order in range(1, 9):
        p = chebyshev_probe(order)
        assert len(p)-1 == 2*order-2
        for x in (F(0), F(1, 3), F(1, 2), F(3, 5), F(1)):
            z2 = (1-2*x)**2
            q = 1-z2*sum(c*x**j for j,c in enumerate(p))
            value = sum(c*x**j for j,c in enumerate(gain(p)))
            assert abs(q) <= 1 and value >= 0 and z2*value == 1-q*q
            if z2 == 0:
                assert value == 4*order**2
        r = len(p)-1
        vector = [1] + [-c for c in p]
        pencil = affine_pencil(r)["upper_triangle_by_W_kh"]
        via_matrix = [0] + [sum((1 if i == j else 2)*vector[i]*vector[j]*F(v)
                                 for i,j,v in entries) for entries in pencil.values()]
        assert via_matrix == raw_pair_coefficients(add([C], gain(p), -1))
        assert gain_time_coefficients(order, C) == [-c for c in via_matrix]
    prefactor = 32**2 * 4**4 * F(1, 2)**5 * F(2, 5)**2 * F(3, 4)**3 / 9
    assert prefactor > 60 and sum(F(8**j, factorial(j)) for j in range(13)) > 2048
    # exp(2/3) < 100/51 by summing the tail with ratio <= (2/3)/5.
    a = F(2,3)
    assert sum(a**j/factorial(j) for j in range(4))+a**4/factorial(4)/(1-a/5) < F(100,51)
    gamma8_density = a**7 * F(49,100)**2 / factorial(7)
    def gamma8(j):
        return F(1,(j+1)**8)-F(2,(j+2)**8)+F(1,(j+3)**8)
    m1, m4 = gamma8(1)/gamma8(0), gamma8(4)/gamma8(0)
    outer = (1-F(16,100**2))*(1+4*m1-5*m4/F(3,8)**4)
    central = gamma8_density*F(99,100)*(3*7000-50)
    gamma8_gain = outer+central
    assert gamma8_gain > C
    p = chebyshev_probe(2, 3)
    separate = [chebyshev_probe(n) for n in (2, 3, 4)]
    assert p == [sum(row)/3 for row in zip_longest(*separate, fillvalue=0)]
    return {"F1_degree_one_budget": float(optimum), "F1_direction_1_plus_6x": float(linear),
            "shell_prefactor": str(prefactor), "gamma8_gain_lower": str(gamma8_gain),
            "gamma8_gain_lower_decimal": float(gamma8_gain), "witness_orders_checked": 8}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--matrix", type=int, metavar="DEGREE")
    mode.add_argument("--witness", type=int, metavar="N")
    mode.add_argument("--forward-prefix", action="store_true")
    mode.add_argument("--common-scale", action="store_true")
    parser.add_argument("--count", type=int, default=1, help="average consecutive witness orders")
    args = parser.parse_args()
    if args.count != 1 and args.witness is None:
        parser.error("--count requires --witness")
    if args.common_scale:
        result = grade_eight_envelope()
    elif args.forward_prefix:
        result = forward_prefix()
    elif args.matrix is not None:
        result = affine_pencil(args.matrix)
    elif args.witness is not None:
        p = chebyshev_probe(args.witness, args.count)
        coefficients = raw_pair_coefficients(add(gain(p), [-C]))
        result = {"degree": len(p)-1, "p_in_x": list(map(str,p)), "strict_positive_excludes_budget_by_W_kh":
                  {j: str(c) for j,c in enumerate(coefficients) if c}}
    else:
        result = check()
    print(json.dumps(result, ensure_ascii=False, indent=2))
