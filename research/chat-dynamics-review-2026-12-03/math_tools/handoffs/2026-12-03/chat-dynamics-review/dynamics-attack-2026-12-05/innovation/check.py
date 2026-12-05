import argparse
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path


def wilson_exterior_check():
    # Pairs encode real + imaginary_coefficient * sqrt(3) i.
    one, minus = (F(1), F(0)), (F(-1), F(0))
    u, u_bar = (F(-1, 2), F(1, 2)), (F(-1, 2), F(-1, 2))
    spatial_and_outer_x = (one, one, u, u_bar, one)
    spatial_and_outer_y = tuple((-a, -b) for a, b in spatial_and_outer_x)
    for a, b in spatial_and_outer_x + spatial_and_outer_y:
        assert a * a + 3 * b * b == 1
    field_x = tuple(sum(value[k] for value in spatial_and_outer_x) for k in (0, 1))
    field_y = tuple(sum(value[k] for value in spatial_and_outer_y) for k in (0, 1))
    assert field_x == (2, 0) and field_y == (-2, 0)

    sphere = (one, minus, (F(3, 5), F(4, 5)), (F(-3, 5), F(-4, 5)))
    for x, y in itertools.product(sphere, repeat=2):
        dot = sum(a * b for a, b in zip(x, y))
        difference = tuple(a - b for a, b in zip(x, y))
        gap = sum((a - 2 * b) ** 2 for a, b in zip(difference, one))
        assert dot + 2 * (x[0] - y[0]) == 3 - gap / 2

    # Rational points of r**2 + d**2 = 4 verify the quartic radius deficit.
    for tangent in (F(0), F(1, 5), F(2, 5), F(1)):
        r = 4 * tangent / (1 + tangent**2)
        d = 2 * (1 - tangent**2) / (1 + tangent**2)
        assert r * r + d * d == 4
        deficit = 3 - (r * r / 2 - 1 + 2 * d)
        assert deficit == (2 - d) ** 2 / 2 == r**4 / (2 * (2 + d) ** 2)
        assert deficit >= r**4 / 32
    return {"first_field_over_beta": list(map(str, field_x)),
            "second_field_over_beta": list(map(str, field_y)),
            "pair_completion_checks": len(sphere) ** 2,
            "quartic_deficit_checks": 4}


def product_anova_check():
    states = tuple(itertools.product((-1, 1), repeat=4))
    coordinates = range(4)
    subsets = tuple(frozenset(j for j in coordinates if mask & (1 << j))
                    for mask in range(16))
    coefficients = {subset: F((-1) ** index * (index + 1), 7)
                    for index, subset in enumerate(subsets)}
    value = {state: sum(coefficients[subset] * math.prod(state[j] for j in subset)
                        for subset in subsets) for state in states}
    reveal = (F(1, 3), F(1, 4), F(3, 7), F(2, 5))
    result = F(0)
    for mask in subsets:
        weights = defaultdict(list)
        for state in states:
            key = tuple(state[j] for j in sorted(mask))
            weights[key].append(value[state])
        variance = F(0)
        for group in weights.values():
            mean = sum(group) / len(group)
            variance += sum((x - mean) ** 2 for x in group) / len(states)
        assert variance == sum(coefficients[b] ** 2 for b in subsets if not b <= mask)
        probability = math.prod(reveal[j] if j in mask else 1 - reveal[j] for j in coordinates)
        result += probability * variance
    predicted = sum((1 - math.prod(reveal[j] for j in b)) * coefficients[b] ** 2
                    for b in subsets if b)
    assert result == predicted
    homogeneous_bound = sum((1 - max(reveal) ** len(b)) * coefficients[b] ** 2
                            for b in subsets if b)
    assert result >= homogeneous_bound
    return {"source_states": len(states), "reveal_patterns": len(subsets),
            "exact_variance": str(result), "common_rate_lower_bound": str(homogeneous_bound)}


def angular_color_check():
    # Deliberately correlated core-hit masks. The proof uses only per-edge hit rates.
    hit_masks = {frozenset(): F(2, 5), frozenset((0, 1)): F(1, 5),
                 frozenset((1, 2)): F(1, 10), frozenset((0, 1, 2)): F(3, 10)}
    radial_reserves = (F(1, 6), F(3, 7), F(2, 5))
    epsilon = max(sum(weight for mask, weight in hit_masks.items() if edge in mask)
                  for edge in range(3))
    checked = 0
    for mask in range(1, 8):
        occupied = {j for j in range(3) if mask & (1 << j)}
        baseline = 1 - math.prod(1 - radial_reserves[j] for j in occupied)
        actual = sum(weight * (1 - math.prod(1 - radial_reserves[j] for j in occupied - hit))
                     for hit, weight in hit_masks.items())
        assert actual >= (1 - epsilon) * baseline
        checked += 1
    return {"nonempty_ANOVA_supports": checked, "largest_marginal_core_hit": str(epsilon)}


def contraction_check():
    prior = (F(1, 5), F(2, 5), F(2, 5))
    channel = ((F(1, 2), F(1, 3), F(1, 6)), (F(1, 6), F(1, 2), F(1, 3)),
               (F(1, 5), F(1, 5), F(3, 5)))
    indices = range(3)
    mixture = tuple(sum(prior[i] * channel[i][j] for i in indices) for j in indices)
    reverse = tuple(tuple(prior[i] * channel[i][j] / mixture[j] for i in indices)
                    for j in indices)
    composed = tuple(tuple(sum(channel[i][j] * reverse[j][k] for j in indices)
                           for k in indices) for i in indices)

    def dobrushin(rows):
        return max(sum(abs(a - b) for a, b in zip(row, other)) / 2
                   for row, other in itertools.product(rows, repeat=2))

    delta = dobrushin(channel)
    assert dobrushin(composed) <= delta
    for i, k in itertools.product(indices, repeat=2):
        assert prior[i] * composed[i][k] == prior[k] * composed[k][i]
    counted = 0
    for values in itertools.product(range(-2, 3), repeat=3):
        mean = sum(prior[i] * values[i] for i in indices)
        centered = tuple(value - mean for value in values)
        source_variance = sum(prior[i] * centered[i] ** 2 for i in indices)
        explained = sum(mixture[j] * sum(reverse[j][i] * centered[i] for i in indices) ** 2
                        for j in indices)
        pair_kernel_variance = sum(
            prior[i] * prior[k] * (centered[i] - centered[k]) ** 2 *
            sum(channel[i][j] * channel[k][j] / mixture[j] for j in indices) / 2
            for i, k in itertools.product(indices, repeat=2)
        )
        assert explained <= delta * source_variance
        assert pair_kernel_variance == source_variance - explained
        counted += 1
    return {"channel_dobrushin": str(delta), "composition_dobrushin": str(dobrushin(composed)),
            "source_checks": counted}


def radial_quadrature():
    from scipy.integrate import quad
    from scipy.special import ive

    rows = []
    for beta in (16, 64, 256, 1024, 4096):
        scale = beta ** 0.25
        endpoint = 2 * scale

        def integrands(u):
            r = u / scale
            d = math.sqrt(max(0, 4 - r * r))
            k = 2 * beta * d
            difference = r * r / (2 + d)
            if k < 1e-8:
                return (0, 0, 0, 0)
            scaled_z = 2 * ive(1, k) / k
            mean_omega = ive(2, k) / ive(1, k)
            second_omega = 1 - 3 * mean_omega / k
            var_omega = max(0, second_omega - mean_omega**2)
            weight = u * u * d * beta ** 1.5 * scaled_z * math.exp(-beta * difference**2 / 2)
            conditional_mean = math.sqrt(beta) * (difference + d * (1 - mean_omega)) / 2
            conditional_var = beta * (d * d * var_omega + r * r * (1 - second_omega) / 3) / 4
            return (weight, weight * conditional_mean, weight * conditional_mean**2,
                    weight * conditional_var)

        # The omitted interval is exponentially negligible at these betas.
        quadratures = [quad(lambda u: integrands(u)[i], 0, min(endpoint, 12), epsabs=2e-9)[0]
                       for i in range(4)]
        norm, mean, second, residual = quadratures
        residual /= norm
        total = residual + second / norm - (mean / norm) ** 2
        rows.append({"beta": beta, "source_variance": total, "radius_conditional_variance": residual,
                     "ratio": residual / total})
    assert all(left["ratio"] > right["ratio"] for left, right in zip(rows, rows[1:]))
    assert rows[-1]["ratio"] < 0.06
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--without-quadrature", action="store_true")
    args = parser.parse_args()
    results = {
        "exact_wilson_exterior": wilson_exterior_check(),
        "exact_product_ANOVA": product_anova_check(),
        "exact_correlated_angular_flags": angular_color_check(),
        "exact_finite_contraction_control": contraction_check(),
    }
    if not args.without_quadrature:
        results["illustrative_deterministic_radial_quadrature_not_a_certificate"] = radial_quadrature()
    path = Path(__file__).with_name("CHECKS.json")
    path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
