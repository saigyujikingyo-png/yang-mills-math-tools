import json, math, statistics as st
from pathlib import Path
root = Path('scalar/mixed_paired_fixed_anchor_probe_data')
r = json.loads((root/'results.json').read_text())['actual_wilson']['root_records']
s = json.loads((root/'spatial_winding.json').read_text())['loop_means']
def sign(x):
    return (x > 0) - (x < 0)
rows = []
for i, (a, z) in enumerate(zip(r, s)):
    assert i == a['root']
    v = sum((sign(z[0][0][j])-sign(z[1][0][j])) *
            (sign(z[0][1][j])-sign(z[1][1][j])) for j in range(3))/12
    t, c = math.tanh(v), 1/math.cosh(v)
    b = c*t/(t+v*c*c) if v else .5
    L, U = c+b*(v*t-a['mu']), math.exp(-v)
    rows.append((a['mu'], L, U, U-L))
assert len(rows) == 24
for col in zip(*rows):
    print(st.mean(col), st.stdev(col)/math.sqrt(len(col)))
