"""Exact positive-spectral controls for the dyadic audit; no field sampling."""
from fractions import Fraction as F
import json
import math
from pathlib import Path


def moment(q, n):
    return q ** n / (n + 1)


def ratio(q, n):
    return moment(q, n) ** 2 / moment(q, 2 * n)


def main():
    telescopes = 0
    for q in [F(1), F(1, 2), F(3, 4)]:
        for t in [1, 2, 3, 7]:
            for levels in range(1, 8):
                product = F(1)
                for j in range(levels):
                    product *= ratio(q, t * 2 ** j) ** (2 ** (levels - 1 - j))
                assert product == moment(q, t) ** (2 ** levels) / moment(q, t * 2 ** levels)
                telescopes += 1

    common_ratios = 0
    for n in range(1, 100):
        exact = F(2 * n + 1, (n + 1) ** 2)
        assert ratio(F(1), n) == ratio(F(1, 2), n) == exact
        common_ratios += 1

    tail_coefficients = []
    for first in range(10):
        end = first + 35
        s0 = sum((F(1, 2 ** (j + 1)) for j in range(first, end)), F(0))
        s1 = sum((F(j, 2 ** (j + 1)) for j in range(first, end)), F(0))
        assert s0 + F(1, 2 ** end) == F(1, 2 ** first)
        assert s1 + F(end + 1, 2 ** end) == F(first + 1, 2 ** first)
        tail_coefficients.append({"J": first, "constant": str(F(1, 2 ** first)), "linear": str(F(first + 1, 2 ** first))})

    epsilon = F(1, 2 ** 80)
    def contaminated(n):
        return (1 - epsilon) * F(1, 2) ** n + epsilon / (n + 1)
    for n in range(513):
        assert abs(contaminated(n) - F(1, 2) ** n) <= epsilon
    diagnostics = []
    for n in [1, 16, 64, 128, 256, 512]:
        cn = contaminated(n)
        defect = 1 - contaminated(2 * n + 1) / contaminated(2 * n)
        diagnostics.append({"n": n, "effective_slope": -math.log(float(cn)) / n, "relative_defect": float(defect)})

    result = {
        "status": "passed", "exact_telescopes": telescopes,
        "identical_gapped_gapless_ratios": common_ratios,
        "tail_coefficients": tail_coefficients,
        "uniform_prefix_absolute_error": str(epsilon),
        "contaminated_spectrum_diagnostics": diagnostics,
        "scope": "Exact scalar spectral controls only. The tiny positive uniform spectral tail makes the contaminated model gapless for every epsilon>0."
    }
    Path(__file__).with_name("checks.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
