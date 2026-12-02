"""Exact all-scale sign tests for the single centered point energy-density source."""
from fractions import Fraction as F


def gamma_moment(j, difference):
    moment = F(1, (1+j)**6)
    if difference:
        moment += F(1, (3+j)**6) - F(2, (2+j)**6)
    return moment


def chebyshev_readouts(a, count, difference):
    """Normalized Gamma(6) readouts of T_n(2X/a-1), with the same seed throughout."""
    previous, current = [F(1)], [-F(1), 2/a]
    moments = [gamma_moment(j, difference) for j in range(2*count+1)]
    rows = []
    for n in range(1,count+1):
        square = sum(c*d*moments[i+j] for i,c in enumerate(current)
                     for j,d in enumerate(current))
        u = [a*i*c/(2*n) for i,c in enumerate(current) if i]
        tilted_norm = sum(c*d*moments[i+j+1] for i,c in enumerate(u)
                          for j,d in enumerate(u))
        rows.append((square/moments[0], (moments[0]-square)/tilted_norm))
        following = [F(0)] * (len(current)+1)
        for i,c in enumerate(current):
            following[i] -= 2*c
            following[i+1] += 4*c/a
        for i,c in enumerate(previous):
            following[i] -= c
        previous, current = current, following
    return rows


def main():
    a = F(3,4)
    for difference, end in ((False,11), (True,13)):
        rows = chebyshev_readouts(a,end+1,difference)
        values = [r[0] for r in rows]
        assert all(x<1 for x in values[:end]) and values[-1]>1
        for n in (1, end, end+1):
            print("time difference", difference, "n, Gamma readout, relative margin",
                  n, *map(float,rows[n-1]))
        for n,value in enumerate(values,1):
            envelope = 1+9**n*gamma_moment(4*n,difference)/(4*gamma_moment(0,difference))
            assert value <= envelope
    # T_n(5/3)=(3^n+3^-n)/2. The error calculation uses |T_n(-11/3)|.
    upper_moment_rate = F(22,3)/8
    assert upper_moment_rate**2 == F(121,144)
    assert (a/4)*(2+F(3)+F(1,3)) == 1
    assert (a/4)*(2+F(1)+F(1)) == a


if __name__ == "__main__":
    main()
