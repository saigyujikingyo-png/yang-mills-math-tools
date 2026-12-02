"""Recompute SU(2) pinning radii and even moment orders with Decimal arithmetic."""

from decimal import Decimal, ROUND_CEILING, getcontext


getcontext().prec = 70
D = Decimal
ONE = D(1)
TWO = D(2)
PI_LOWER = D("3.14159265358979323846264338327950288419716939937510")
PI_UPPER = PI_LOWER + D("1e-50")


def ball_interval(radius):
    """Alternating sinc series, valid for the small radii in the table."""
    assert 0 < radius < D("0.01")
    square = radius * radius
    lower_factor = ONE - square / 5
    upper_factor = lower_factor + TWO * square**2 / 105
    prefactor = TWO * radius**3 / 3
    return prefactor * lower_factor / PI_UPPER, prefactor * upper_factor / PI_LOWER


def min_order(edge_count, log_probability, ball_mass):
    threshold = (-edge_count * ball_mass.ln() - log_probability / 2) / D("1.05").ln()
    return 2 * int((threshold / 2).to_integral_value(rounding=ROUND_CEILING))


def print_order(label, edge_count, radius, log_probability, expected):
    lower, upper = ball_interval(radius)
    high_order = min_order(edge_count, log_probability, lower)
    low_order = min_order(edge_count, log_probability, upper)
    assert high_order == low_order == expected
    print(f"{label:22} radius {radius:.12f}  even order {high_order}")


def radial_budget(k, beta, count, radius):
    strength = k * beta
    angular = strength / 2 if strength <= D("1.5") else strength**2 / 6 + D("0.375")
    square = radius**2
    lower_cost = D("0.6") * count * strength * square / 2
    upper_cost = count * (ONE + D("0.6") * ((angular * square).exp() - ONE)).ln()
    return lower_cost, upper_cost


def main():
    beta, zeta = D("2.299188"), D("0.02")
    edges, chords = 648, 433
    count = 2 * chords
    for label, size, expected in (("all links", edges, 523210), ("tree gauge", chords, 338880)):
        radius = (ONE + zeta).ln() / (4 * beta * size)
        print_order(label, size, radius, D(0), expected)

    denominator = count * (2 * beta + 2 * beta**2 / 3)
    radius = ((ONE + zeta / 2).ln() / denominator).sqrt()
    log_probability = 2 * (zeta / (2 * (ONE + zeta))).ln() - 4 * (ONE + zeta / 2).ln()
    print_order("random, half margin", chords, radius, log_probability, 193150)

    radius = ((ONE + zeta).ln() / denominator).sqrt()
    log_probability = 4 * (zeta / (ONE + zeta)).ln()
    print_order("random, full margin", chords, radius, log_probability, 184054)

    radius = D("0.0024796")
    l2, h2 = radial_budget(2, beta, count, radius)
    _, h4 = radial_budget(4, beta, count, radius)
    slack = (ONE + zeta).ln() - l2 - h2
    log_probability = 4 * zeta.ln() - 2 * l2 - h4
    assert slack > D("5.45e-7") and log_probability.exp() > D("1.5054e-7")
    print_order("random, radial", chords, radius, log_probability, 173656)
    print(f"radial slack {slack:.12g}  guaranteed ball fraction {log_probability.exp():.12g}")


if __name__ == "__main__":
    main()
