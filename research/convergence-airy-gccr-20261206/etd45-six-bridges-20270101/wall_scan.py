"""Finite R2--4 audit for one B and one segment, using integers/Fractions.
Usage: python3 -B wall_scan.py TABLE.json [ell] [cap]
TABLE is a rectangular nonnegative joint weight matrix (rows X, columns Y).
Use decimal strings, integer weights, or "p/q"; positive marginals required.
Sampled, coarsened or truncated input gives a diagnostic for that input only.
"""
import sys
import json
from fractions import Fraction as F


def scan(table, ell, cap):
    if type(ell) is not int or ell < 1 or not isinstance(cap,(int,F)) or cap < 1:
        raise ValueError("need integer ell >= 1 and rational cap >= 1")
    if not table or not table[0] or any(len(row) != len(table[0]) for row in table):
        raise ValueError("empty or ragged array")
    if any(type(v) not in (str,int,F) for row in table for v in row):
        raise ValueError("encode non-integers as rational strings")
    w = [[F(v) for v in row] for row in table]
    rows, cols = list(map(sum,w)), list(map(sum,zip(*w)))
    if min(map(min,w)) < 0 or min(rows+cols) <= 0:
        raise ValueError("negative weight or zero marginal")
    z = sum(rows)
    X, Y = range(len(rows)), range(len(cols))
    nu = [v/z for v in cols]
    # Stochastic transition, then convert to density against nu.
    A = [[sum(w[x][i]*w[x][j]/rows[x] for x in X)/cols[i] for j in Y] for i in Y]
    power = A
    for _ in range(ell-1):
        power = [[sum(power[i][k]*A[k][j] for k in Y) for j in Y] for i in Y]
    D = [sum(row[j]**2/nu[j] for j in Y) for row in power]
    J = [sum(min(row[j],cap*nu[j]) for j in Y) for row in power]
    clipped = sum(nu[i]*J[i] for i in Y)
    eligible = sum(min(w[x][j],cap*rows[x]*nu[j]) for x in X for j in Y)/z
    if not (0 <= eligible <= clipped <= 1 and min(D) >= 1 and
            all(sum(row)==1 for row in power)):
        raise ArithmeticError("finite scan identity failure")
    return dict(scope="supplied finite joint table only", ell=ell, cap=F(cap),
                Y_weights=nu, D_by_start=D, J_by_start=J,
                trace=sum(nu[i]*D[i] for i in Y), J=clipped,
                last_draw_lower=eligible)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        for bad in ([], [[1],[0]], [[1,-1],[2,3]], [[1,2],[2]], [[0.1]]):
            try:
                scan(bad,1,1)
            except ValueError:
                continue
            raise ArithmeticError("invalid input accepted")
        for n in (1,2,5):
            independent = scan([[1,2],[2,4]],n,1)
            copy = scan([[1,0],[0,1]],n,1)
            if not (copy["trace"] == 2 and copy["J"] == F(1,2) and
                    independent["trace"] == independent["J"] == 1):
                raise ArithmeticError("control")
        print("wall_scan PASS | independent and copied walls, invalid input rejection")
    else:
        if len(sys.argv) > 4:
            raise SystemExit(__doc__)
        with open(sys.argv[1],encoding="utf-8") as f:
            weights = json.load(f,parse_float=F)
        output = scan(weights, int(sys.argv[2]) if len(sys.argv)>2 else 1,
                      F(sys.argv[3]) if len(sys.argv)>3 else 1)
        print(json.dumps(output, default=str, indent=2))
