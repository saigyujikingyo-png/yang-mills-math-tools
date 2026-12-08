"""Exact rational outward bounds for H3/H5 summary constants; zero ETD events."""
from fractions import Fraction as F
from pathlib import Path
import json


def atan_partial(x, last):
    return sum(((-1)**j * x**(2*j+1) / (2*j+1)
                for j in range(last+1)), F(0))


# Machin: pi=16 atan(1/5)-4 atan(1/239). Alternating-series bounds.
pi_upper = 16*atan_partial(F(1, 5), 12)-4*atan_partial(F(1, 239), 13)
a, cutoff = F(1, 10), 5
even_lower = 1-(pi_upper**2/8-1)/(1-a*a)**2
odd_upper = (2*a**4/3)*cutoff*(cutoff+1)*(2*cutoff+1)
odd_upper += 1/(4*(1-a*a)**2*cutoff)
c_haar = odd_upper/even_lower
x = F(1, 1024)
axis_error = x*(3-x)/(1-x)**2
tanh_four_atanh = 4*axis_error*(1+axis_error**2)/(1+6*axis_error**2+axis_error**4)
c_chain = (c_haar+tanh_four_atanh)/(1+c_haar*tanh_four_atanh)
assert even_lower > 0
assert c_haar < F(95877, 1000000)
assert c_chain < F(107493, 1000000) < F(108, 1000)
out = {
    "status": "PASS",
    "scope": "exact rational scalar certificate for the stated H3/H5 formulas, not their Wilson embedding",
    "pi_upper": str(pi_upper),
    "pi_bound_method": "Machin identity and alternating arctangent partial sums",
    "Haar_upper": str(c_haar),
    "Haar_display_upper": "0.095877",
    "chain_upper": str(c_chain),
    "chain_display_upper": "0.107493",
    "Haar_strict_margin": str(F(95877, 1000000)-c_haar),
    "chain_strict_margin": str(F(107493, 1000000)-c_chain),
}
Path(__file__).with_name("ROUNDING-CHECK.json").write_text(
    json.dumps(out, indent=2)+"\n"
)
print(json.dumps({"status": "PASS", "Haar_upper": 0.095877,
                  "chain_upper": 0.107493, "arithmetic": "Fraction"}))
