"""Exact Barta intervals for the first positive eigenvalue on the tilted unit S^3."""
from fractions import Fraction as F
from math import isqrt
import argparse
import json


def floor_digits(x, digits):
    z = x * 10**digits
    return z.numerator // z.denominator


def show(x, digits, upper=False):
    d = -floor_digits(-x, digits) if upper else floor_digits(x, digits)
    return ('-' if d < 0 else '') + f'{abs(d) // 10**digits}.{abs(d) % 10**digits:0{digits}d}'


def positive_test(h, d, l, degree):
    """Trailing minors of 2d(A_N-l/d) in ascending powers of (1-t)/2."""
    tail = [0] * (degree + 3)
    tail[degree + 1] = 1
    for k in range(degree, -1, -1):
        diag = 2 * ((k+1)*(k+3)*d+(2*k+1)*h-l)
        pair = 4*h*(k+1)**2*(2*k+5)*d
        tail[k] = diag*tail[k+1] - pair*tail[k+2]
        if tail[k] <= 0:
            return None
    return tail


def enclosure(H, degree=128, bits=120):
    H = F(H)
    if H < 0 or degree < 1 or bits < 1:
        raise ValueError('H>=0 and positive degree, bits required')
    if H == 0:
        return F(3), F(3)
    h = H.numerator << bits
    d = H.denominator << bits
    l, u = 3*d, 3*d+h
    assert positive_test(h, d, l, degree) and not positive_test(h, d, u, degree)
    while u-l > 1:
        trial = (u+l)//2
        if positive_test(h, d, trial, degree) is not None:
            l = trial
        else:
            u = trial
    tail = positive_test(h, d, l, degree)
    coef, scale = [], 1
    for k in range(degree+1):
        coef.append(tail[k+1]*scale)
        scale *= 4*h*(k+1)
    assert min(coef) > 0
    # Independent direct differential operator on the polynomial.
    defect = [0] * (degree+2)
    for k, a in enumerate(coef):
        defect[k] += 2*((k*(k+4)+3)*d + (2*k+1)*h - l)*a
        if k:
            defect[k-1] -= k*(2*k+3)*d*a
        defect[k+1] -= 4*h*(k+1)*a
    assert all(i == 0 for i in defect[1:-1])
    assert defect[0] == tail[0] > 0 and defect[-1] < 0
    lo = F(l,d) + F(defect[-1],2*d*sum(coef))
    hi = F(l,d) + F(defect[0],2*d*coef[0])
    return max(lo,F(3)), hi


def sqrt_lower(x, digits=38):
    return F(isqrt(x.numerator*10**(2*digits)//x.denominator), 10**digits)


def simple_bounds(H):
    H = F(H)
    a = 2*H+3
    alpha = 1/(2*(sqrt_lower(a*a+2) + F(1,10**38) + a))
    assert 2*alpha**2+a*alpha <= F(1,4)
    small = 3+F(2,15)*H**2-H**4*(F(6,4375)+(F(1,75)+F(2,875)*H)**2)
    large = H+F(1,2)+5*alpha
    old = (3+sqrt_lower(9 + F(32,25)*H**2))/2
    return old, small, large


def verify():
    rows = []
    for b in (F('2.299188'),F('2.510363')):
        for scale in (0,1,2,4,6):
            H = scale*b
            lo, hi = enclosure(H)
            old, small, large = simple_bounds(H)
            assert max(old,small,large) <= hi
            assert hi-lo < F(1,10**27)
            assert lo <= 3+F(2,15)*H**2
            a, z = enclosure(H, 78, 96)
            assert max(a,lo) <= min(z,hi)
            rows.append({'beta':show(b,6),'H_over_beta':scale,
                         'lambda_lower':show(lo,24),
                         'lambda_upper':show(hi,24,True),
                         'lambda_over_beta_lower':show(lo/b,12),
                         'previous_lower_over_beta':show(old/b,12),
                         'squared_weight_four_lower':show((1+lo/b)**4-1,9)})
    assert len(rows)==10
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('H',nargs='?',help='nonnegative decimal or fraction. No H runs the table.')
    parser.add_argument('--degree',type=int,default=128)
    parser.add_argument('--bits',type=int,default=120)
    args=parser.parse_args()
    if args.H is None:
        print(json.dumps(verify(),ensure_ascii=False,indent=2))
    else:
        lo,hi=enclosure(F(args.H),args.degree,args.bits)
        lo=max(lo,*simple_bounds(F(args.H)))
        assert lo<=hi
        print('lower',show(lo,24))
        print('upper',show(hi,24,True))


if __name__=='__main__':
    main()
