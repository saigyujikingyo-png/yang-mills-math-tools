"""Exact finite readout checks and Gamma-eight control for the adjacent-order test."""
import argparse
from fractions import Fraction as F
from math import factorial, lcm

if __package__:
    from .energy_range_affine import (density_kernel_coefficients, evaluate, gain_kernel_coefficients,
                                      multiply, range_readout_coefficients, squared_gain_coefficients)
    from .energy_range_wilson_loops import example_reader, wilson_gain
else:
    from energy_range_affine import (density_kernel_coefficients, evaluate, gain_kernel_coefficients,
                                     multiply, range_readout_coefficients, squared_gain_coefficients)
    from energy_range_wilson_loops import example_reader, wilson_gain


def kernel(order, x):
    t = (1-2*x)**2
    if t == 0:
        return 4*order**2
    q0, q1 = 1, 1-2*t
    for _ in range(order):
        q0, q1 = q1, 2*(1-2*t)*q1-q0
    return (1-q0**2)/t


def check():
    for n in (1, 2, 5):
        square = multiply(gain_kernel_coefficients(n), gain_kernel_coefficients(n))
        area = sum(F(c,j+1) for j,c in enumerate(square))
        normalized = density_kernel_coefficients(n)
        assert normalized == [c/area for c in square]
        assert len(range_readout_coefficients(n,"density"))-1 == 8*n-1
        for x in (F(1,7), F(1,2), F(4,5)):
            # Here raw W(kh)=x^k and V_h=x(1-x)^2.
            norm = x*(1-x)**2
            expected = {"cross":3*kernel(n,x)-2*kernel(2*n,x),
                        "increment":kernel(n+1,x)-kernel(n,x),
                        "curvature":kernel(n+1,x)-2*kernel(n,x)+kernel(n-1,x),
                        "density":kernel(n,x)**2/area}
            for mode, value in expected.items():
                coeff = range_readout_coefficients(n,mode)
                assert evaluate(coeff,[x**j for j in range(len(coeff))]) == norm*value
            assert abs(expected["curvature"]) <= 8
    source = example_reader()
    def loop_map(n, mode):
        return {tuple(row["path"]):F(row["coefficient"]) for row in
                wilson_gain(n,source,mode=mode)["objective_by_loop"]}
    for mode, terms in (("cross",((2,3),(4,-2))), ("increment",((3,1),(2,-1))),
                        ("curvature",((3,1),(2,-2),(1,1)))):
        actual = loop_map(2,mode)
        expected = {}
        for k, weight in terms:
            for path, value in loop_map(k,"gain").items():
                expected[path] = expected.get(path,0)+weight*value
        assert actual == {path:v for path,v in expected.items() if v}
    # A uniform bound on total variation and the two boundary values.
    center_variation = F(1,2)*(F(86,1000)*15+F(96,95)*F(69,2))
    outer_variation = F(384,95)*8+8*(F(384,95)-1)
    assert center_variation < 19 and outer_variation < 57
    assert (center_variation+outer_variation+4+8)/4 < 22
    assert 2*sum(F(1,(2*j+1)*3**(2*j+1)) for j in range(3)) > F(693,1000)
    density_lower = F(693,1000)**7/(4*factorial(7))
    error_1600 = F(187,40*1600**2)+F(35,1600**3)
    assert density_lower > 2*error_1600
    n = 512
    coeff = range_readout_coefficients(n,"cross")
    denominator = lcm(*range(1,len(coeff)))**8
    raw = [0]+[denominator//k**8 for k in range(1,len(coeff))]
    norm = raw[1]-2*raw[2]+raw[3]
    cross = F(evaluate(coeff,raw),norm)
    increment = F(evaluate(range_readout_coefficients(n,"increment"),raw),norm)
    current = F(evaluate(range_readout_coefficients(n),raw),norm)
    assert current < F(516,1000) and cross > F(49,100)
    return {"gapless_G_512":float(current), "gapless_S_512":float(cross),
            "gapless_increment_512":float(increment), "uniform_error_constant":22,
            "squared_kernel_error_1600":float(error_1600),
            "gapless_certified_margin_1600_lower":float(density_lower-2*error_1600)}


def gamma8_squared(order):
    square = squared_gain_coefficients(order)
    base = lcm(*range(1,len(square)+3))
    common = base**8
    raw, following = common, common//2**8
    weight = raw-2*following+common//3**8
    integral, area = 0, 0
    for j, coefficient in enumerate(square):
        third = common//(j+3)**8
        integral += coefficient*(raw-2*following+third)
        area += coefficient*(base//(j+1))
        raw, following = following, third
    value = F(integral*base,weight*area)
    error = F(187,40*order**2)+F(35,order**3)
    return {"order":order,"gapless_density_readout":float(value), "error_bound":float(error),
            "density_strictly_positive_by_exact_readout":value>error}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gamma8-square",type=int,metavar="N")
    args = parser.parse_args()
    print(check() if args.gamma8_square is None else gamma8_squared(args.gamma8_square))
