"""Exact separated free-stress control. No generalized eigenvalue is trusted."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
import json
from row import coeff, conv, flat, row, space


# Integer vectors in ascending degree. Optimization chose them, signs use rationals.
RAW = [-4758837098, 9110422762525, -3835729551654422, 656271572769780088, -58481766225897587647, 3090345378112400063471, -104497271173850746470364, 2368261216371792778959552, -36948407231270385120279697, 401406847508853683334365168, -3027159137899789251511717916, 15521043942411394656237754233, -51561266596237714089573553462, 100000000000000000000000000000, -85899996693993224244485125674]
DIFF = [-743515, 3055595060, 3507875282786, -2565255126298721, 521491369901948896, -50487049455107851566, 2797944418051252760034, -97514529925000786697116, 2255816215941842859133502, -35711124103478973325313511, 392153024779670491243191546, -2981497325486347739006478633, 15383305032304944455901285689, -51357379722033270378734893986, 100000000000000000000000000000, -86176383210975055626794013716]
SCALE = 10**29
K = F(1, 256)


@lru_cache(None)
def C(n, k):
    n, k = F(n), F(k)
    return (n*n-16*k*k)/(n*n+4*k*k)**6


@lru_cache(None)
def A(n, m):
    assert n >= 1
    return C(n, 0)+2*sum(x*C(n,k) for k,x in enumerate(space(m)) if k)


def integer_minors(a):
    b = [r[:] for r in a]
    den = 1
    minors = []
    for i in range(len(b)):
        pivot = b[i][i]
        assert pivot > 0
        minors.append(pivot)
        for j in range(i+1,len(b)):
            for k in range(i+1,len(b)):
                b[j][k], r = divmod(b[j][k]*pivot-b[j][i]*b[i][k], den)
                assert r == 0
        den = pivot
    return minors


def previous(t, diff):
    # Bound one true 15x15 quadratic form at a time, including spatial error.
    m, U, N = 64, 1 << 240, 15
    a = [0]+[int((U*A(n,m))//1) for n in range(1,t+30+2*diff)]
    step = 1+ceil(U*2*K/sum(coeff(m)))
    err = N*6*4**diff*step
    v = conv([1,-5], [1,-2,1] if diff else [1])
    matrix = [[sum(c*a[t+i+j+k] for k,c in enumerate(v)) - (err if i==j else 0)
               for i in range(N)] for j in range(N)]
    mm = integer_minors(matrix)
    return dict(t=t,difference=bool(diff),scaled_error=err,
                last_index=t+2*(N-1)+1+2*diff,
                positive_minor_bits=[x.bit_length() for x in mm])


def signed(t, diff, m, vector):
    P = [F(y,SCALE) for y in vector]
    if diff:
        P = conv(P,[1,-1])
        assert sum(P) == 0
    a = row(P,F(1,5),F(1),F(t),m)
    kp = sum(w*C(n,1) for n,w in a['K_P'])
    assert kp == -sum(x*y*C(i-j,1) for i,x in enumerate(P) for j,y in enumerate(P)) > 0
    G = sum(c*A(int(n),m) for n,c in a['time'])
    E = kp*a['K_P_multiplier']
    old = K*sum(map(abs,P))**2*a['K_P_multiplier']
    assert G+E < 0 and G+old > 0
    assert sum(c*C(n,k) for n,k,c in flat(a,1)) == G+E
    # A longer spatial row pins down the very small signed value independently.
    ref = sum(c*A(int(n),64) for n,c in a['time'])
    eps = 12*kp/sum(coeff(64))
    assert abs(ref-G) <= E+eps and ref+eps < 0
    return dict(t=t,difference=bool(diff),m=m,latest=int(a['time'][-1][0]),
                kp=float(kp),central=float(G),gram_budget=float(E),naive_budget=float(old),
                upper_grid_e50=ceil((G+E)*10**50),
                upper_per_gram_e49=ceil((ref+eps)*10**49/kp),
                lower_per_gram_e49=int((ref-eps)*10**49//kp))


def test():
    assert C(0,1)==-K
    return dict(model="massless free scalar stress at separated points",
                fits=[previous(1,False),previous(1,True),previous(2,True)],
                violations=[signed(2,False,54,RAW),signed(1,True,55,DIFF)])


if __name__ == '__main__':
    print(json.dumps(test(), indent=2))
