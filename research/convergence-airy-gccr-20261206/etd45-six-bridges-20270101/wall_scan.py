"""Finite R2--4 audit for one B and one segment, using integers/Fractions.
Usage: python3 -B wall_scan.py TABLE.json [ell] [cap]
TABLE is a rectangular nonnegative joint weight matrix (rows X, columns Y).
Use decimal strings, integer weights, or "p/q"; positive marginals required.
Small-table reference defaults to 128 x 48, 256 steps and bounded exact arithmetic.
Sampled, coarsened or truncated input gives a diagnostic for that input only.
"""
import re
import sys
import json
from fractions import Fraction as F


def rational(v):
    if type(v) is str:
        if len(v)>128:
            raise ValueError("rational too long")
        # Fraction accepts scientific notation. Avoid unbounded powers of ten.
        if "e" in v.lower():
            exponent = re.search(r"[eE]([+-]?[0-9]{1,3})\s*$", v)
            if not exponent or abs(int(exponent.group(1)))>128:
                raise ValueError("exponent outside reference budget")
    elif type(v) not in (int,F):
        raise ValueError("encode non-integers as rational strings")
    try:
        z = F(v)
    except ZeroDivisionError as err:
        raise ValueError("zero denominator") from err
    if max(z.numerator.bit_length(),z.denominator.bit_length())>512:
        raise ValueError("rational outside reference budget")
    return z


def scan(table, ell, cap):
    cap = rational(cap)
    if type(ell) is not int or not 1<=ell<=256 or cap<1:
        raise ValueError("need integer 1<=ell<=256 and rational cap >= 1")
    if (type(table) not in (list,tuple) or not 1<=len(table)<=128 or
            any(type(row) not in (list,tuple) or not 1<=len(row)<=48
                or len(row)!=len(table[0]) for row in table)):
        raise ValueError("need a rectangular array, at most 128 x 48")
    w = [[rational(v) for v in row] for row in table]
    if sum(v.denominator.bit_length()-1 for row in w for v in row)>4096:
        raise ValueError("shared denominator budget exceeded")
    rows, cols = list(map(sum,w)), list(map(sum,zip(*w)))
    if min(map(min,w)) < 0 or min(rows+cols) <= 0:
        raise ValueError("negative weight or zero marginal")
    z = sum(rows)
    X, Y = range(len(rows)), range(len(cols))
    nu = [v/z for v in cols]
    # Stochastic transition, then convert to density against nu.
    A = [[sum(w[x][i]*w[x][j]/rows[x] for x in X)/cols[i] for j in Y] for i in Y]
    # A common denominator to power ell bounds the exact growth. Repeated
    # squaring avoids ell dense matrix products. Reject huge intermediate limbs.
    from math import lcm
    den = 1
    for row in A:
        for entry in row:
            den = lcm(den,entry.denominator)
            if ell*(den-1).bit_length()>8192:
                raise ValueError("power denominator outside reference budget")
    def multiply(a,b):
        return [[sum(a[i][k]*b[k][j] for k in Y) for j in Y] for i in Y]
    power = A
    for bit in bin(ell)[3:]:
        power = multiply(power,power)
        if bit == "1":
            power = multiply(power,A)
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
        for bad in ([], [[1],[0]], [[1,-1],[2,3]], [[1,2],[2]], [[0.1]],
                    ["12","34"],"12",[b"12"],[["1e100000000"]],[[True]],
                    [["1/0"]],[[1]*49],[[1]]*129):
            try:
                scan(bad,1,1)
            except ValueError:
                continue
            raise ArithmeticError("invalid input accepted")
        for bad_n in (0,True,257):
            try:
                scan([[1]],bad_n,1)
            except ValueError:
                continue
            raise ArithmeticError("invalid length accepted")
        for n in (1,2,3,4,5,11):
            # Symmetric two-state table has nontrivial transition root 1/4.
            fixture = scan([[3,1],[1,3]],n,1)
            if fixture["trace"] != 1+F(1,4)**(2*n):
                raise ArithmeticError("power")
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
        with open(sys.argv[1],"rb") as f:
            data = f.read(1048577)
        if len(data)>1048576:
            raise ValueError("table exceeds 1 MiB")
        weights = json.loads(data.decode("utf-8"),parse_float=rational)
        output = scan(weights, int(sys.argv[2]) if len(sys.argv)>2 else 1,
                      rational(sys.argv[3]) if len(sys.argv)>3 else 1)
        print(json.dumps(output, default=str, indent=2))
