"""Published endpoint arithmetic only; no chains, sampling, or coverage proof."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json

root = Path(__file__).resolve().parent
data = json.loads((root / 'measure.json').read_text())
scale, rows = data['scale'], data['rows']
lambda_lo = F(min(rows['aa']['lo'], rows['bb']['lo']), scale) - F(
    max(abs(rows['ab']['lo']), abs(rows['ab']['hi'])), scale
)
clearance = F(-rows['wz']['hi'], scale) - F('6.992891505e-8')
gain = clearance**2 / (F(rows['ww']['hi'], scale) * F(rows['zz']['hi'], scale))
claimed = F(1898501049, 10**12)
assert gain >= claimed
assert lambda_lo > F('0.04862953726')

for degree in range(32):
    n = degree + 1
    actual = sum((
        F(2 * (i + 1)**2, factorial(n-i-1) * factorial(n+i+1))
        for i in range(degree+1)
    ), F(0))
    assert actual == F(n * 2**(2*n-1), factorial(2*n))
    assert actual <= F(1, factorial(degree)**2)

u = [F(1), F(2), F(3)]
fu = [1/(x+F(1,4))-1/(x+F(3,5)) for x in u]
weights = [x*fu[i]/(4*(4-x)) for i, x in enumerate(u)]
assert weights[0] <= weights[1] <= weights[2]
dual_value = fu[0] - 4*fu[1] + 3*fu[2]
assert dual_value == F(119, 4680)

result = {
    'lambda_lower_exact': str(lambda_lo),
    'lambda_lower': float(lambda_lo),
    'g_clearance_conservative': float(clearance),
    'g_fraction_lower_conservative': float(gain),
    'g_claimed_fraction': float(claimed),
    'g_claimed_percent': float(100*claimed),
    'lagrange_identity_checked_N': list(range(32)),
    'three_point_target_positive': str(dual_value),
    'two_point_normalized_weights': [str(x) for x in weights],
    'scope': 'Only published endpoint arithmetic and two algebraic identities; no Monte Carlo replay or statistical certification.',
}
print(json.dumps(result, indent=2))
