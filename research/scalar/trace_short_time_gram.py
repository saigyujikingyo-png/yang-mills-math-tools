"""Rational bounds for the physical trace's short-distance time-shift forms."""
from fractions import Fraction as F


def moment(k):
    return F(1, k**8) - F(2, (k+1)**8) + F(1, (k+2)**8)


def strictly_positive(matrix):
    """Sylvester's criterion by exact symmetric Schur elimination."""
    work = [row.copy() for row in matrix]
    for i in range(len(work)):
        pivot = work[i][i]
        if pivot <= 0:
            return False
        for j in range(i+1, len(work)):
            for k in range(i+1, len(work)):
                work[j][k] -= work[j][i] * work[i][k] / pivot
    return True


def pencil(r, q):
    return [[q*moment(1+i+j)-moment(2+i+j) for j in range(r)] for i in range(r)]


def bracket(r):
    lo, hi = F(0), F(1)
    assert strictly_positive(pencil(r, hi))
    for _ in range(38):
        mid = (lo+hi)/2
        if strictly_positive(pencil(r, mid)):
            hi = mid
        else:
            lo = mid
    return lo, hi


def main():
    for size in range(1,7):
        lo,hi = bracket(size)
        grid = 10**12
        lower = (lo*grid).__floor__()
        upper = (hi*grid).__ceil__()
        print(size, f"[0.{lower:012d}, 0.{upper:012d}]")
    assert moment(2)/moment(1) == F(311021,85337600)
    assert strictly_positive(pencil(5,F(481,1000)))
    assert not strictly_positive(pencil(6,F(1,2)))
    m = lambda k: moment(k)-8*moment(k+1)+16*moment(k+2)
    witness = m(10)/m(9)
    assert m(9)>0 and witness>F(1,2)
    print("sixth translate witness",witness,float(witness))


if __name__ == "__main__":
    main()
