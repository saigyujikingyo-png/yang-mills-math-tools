"""Exact conditional-shear and spatial-plaquette bounds on the original Wilson box."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import json

from columns.certificate import bessel, exp_upper
from .midpoint_purity_haar import (
    BETA, ETA, V, dot, midpoint_error, quat_mul, relative_errors, weight_ratio,
)


N = 12
SIDE = 4
UNITS = tuple(tuple(Q(i == j) for i in range(4)) for j in range(4))
ONE, I, J, _ = UNITS


def conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def rotate(link, q):
    return quat_mul(quat_mul(link, q), conjugate(link))


def shift(site, axis):
    return tuple((n + (i == axis)) % SIDE for i, n in enumerate(site))


def magnetic(links):
    def plaquette(i, j):
        return dot(quat_mul(links[i], links[j]), quat_mul(links[j], links[i]))
    return tuple(plaquette((i+1) % 3, (i+2) % 3) for i in range(3))


def traceless(v):
    mean = sum(v) / 3
    return tuple(x-mean for x in v)


def check_flat_adjoint(links):
    # C_x is a rotation of the temporal spin. Every spatial edge satisfies R_i C_{x+i}=C_x.
    def frame(site, q):
        for x, link in zip(site, links, strict=True):
            for _ in range(x):
                q = rotate(conjugate(link), q)
        return q

    for x in product(range(SIDE), repeat=3):
        for i, link in enumerate(links):
            for vector in UNITS:
                assert rotate(link, frame(shift(x, i), vector)) == frame(x, vector)


def single_link():
    radius = 6 * BETA
    i1_low, _ = bessel(1, radius)
    _, i2_high = bessel(2, radius)
    directional = Q(893394936, 10**9)
    assert i2_high/i1_low < directional
    density = radius*exp_upper(radius)/(2*i1_low)
    assert density < Q('66.056')
    return directional, density


def temporal_fibers(directional):
    a, b = (I, J, ONE), (I, ONE, J)
    check_flat_adjoint(a)
    check_flat_adjoint(b)
    mag_a, mag_b = magnetic(a), magnetic(b)
    assert mag_a == (1,1,-1) and mag_b == (1,-1,1)
    ma, mb = (traceless(tuple(-x for x in v)) for v in (mag_a, mag_b))
    assert dot(ma, ma) == dot(mb, mb) == Q(8,3)
    assert dot(ma, mb) == -Q(4,3)
    positive = Q(V,3)*dot(ma, ma)*(1-ETA)

    # The magnetic mean at either interface is (1,0,0).
    midmag = tuple((u+v)/2 for u, v in zip(mag_a, mag_b, strict=True))
    corners = [traceless(tuple(x-y for x, y in zip(v, midmag, strict=True)))
               for v in product((-1,1), repeat=3)]
    assert max(dot(v, v) for v in corners) == 6
    stable = [t not in (5,11) for t in range(N)]
    assert sum(flag and stable[(t+6)%N] for t,flag in enumerate(stable)) == 10
    assert sum(flag and stable[(t+1)%N] for t,flag in enumerate(stable)) == 8
    assert Q(4)**2 == Q(8,3)*6
    w6_upper = Q(V,3*N)*(10*dot(ma, mb)+2*6)
    w1_lower = Q(V,3*N)*(8*dot(ma, ma)-4*4)
    split = w6_upper-ETA*w1_lower
    assert w6_upper == -Q(64,27) and w1_lower == Q(256,27)
    assert positive > Q('56.795067') and split+2*midpoint_error() < -Q('2.38600')

    # This time-independent field lies wholly outside the discarded spatial event.
    other = (I, (Q(7,25),Q(0),Q(24,25),Q(0)), ONE)
    assert magnetic(other) == (1,1,-Q(527,625))
    separation = Q(1152,625) - 2*directional
    assert separation > 0
    retained = (1-ETA)*Q(2*V,9)*separation**2
    assert retained > Q('0.04518')
    return {'adjoint_frames_checked':2*3*V, 'A_H6_exact':str(positive),
            'six_A_six_B_H6_upper':str(split), 'retained_H6_lower':str(retained)}


def check_face_groups():
    counts = []
    for i,j in combinations(range(3), 2):
        for parity in (0,1):
            anchors = []
            occurrences = Counter()
            for t in range(N):
                for x in product(range(SIDE), repeat=3):
                    if x[j] % 2 != parity:
                        continue
                    anchors.append((t,x,i))
                    occurrences.update(((t,x,i), (t,shift(x,j),i), (t,x,j), (t,shift(x,i),j)))
            assert all(occurrences[edge] == 1 for edge in anchors)
            counts.append(len(anchors))
    assert counts == [384]*6
    return counts


def spatial_tail(density):
    groups = check_face_groups()
    # Haar{x_0 <= -1+.01} <= 4 sqrt(2) .01^(3/2)/(3 pi) < 1/1500.
    p = Q(44038,10**6)
    assert density/1500 < p
    n,k = groups[0],64
    theta = k*(1-p)/(p*(n-k))
    assert theta > 1
    single_group = (1+p*(theta-1))**n/theta**k
    assert single_group == (n*p/k)**k*(n*(1-p)/(n-k))**(n-k)
    bad = len(groups)*single_group
    exact_bound = V*(1+ETA)*Q(8,3)**2*bad
    _,den,num = relative_errors()
    delta = Q(4,3)*max(den,num)
    assert V*(1+ETA)*(Q(8,3)+delta)**2+midpoint_error() < 457
    poly_bound = 457*weight_ratio(N)*bad
    assert bad < Q('7.309e-18')
    assert max(exact_bound,poly_bound) < Q('3.34e-15')
    return {'faces_per_orientation':2*n,'discard_if_at_least':2*k,
            'plaquette_at_most':'-99/100','single_conditional_probability_upper':str(p),
            'union_probability_upper':'7.309e-18','original_H6_contribution_upper':'3.34e-15',
            'polynomial_H6_contribution_upper':'3.34e-15'}


def separated_return_test():
    # Center two disjoint windows, with the mean taken in the same vacuum.
    left, right = Q(2,3), Q(9,10)
    weight_left, weight_right = Q(9,10), Q(1,10)
    f_left, f_right = weight_right, -weight_left
    assert weight_left*f_left + weight_right*f_right == 0
    norm = weight_left*f_left**2 + weight_right*f_right**2
    transfer = weight_left*left*f_left**2 + weight_right*right*f_right**2
    inferred = (weight_right*left + weight_left*right)/(weight_left+weight_right)
    assert transfer/norm == inferred == Q(263,300) and left < Q(17,20) < inferred
    return {'two_atom_compression':str(inferred),'excluded_q':'17/20'}


def main():
    directional,density = single_link()
    print(json.dumps({'geometry':[4,4,4,12], 'beta':str(BETA),
                      'single_plaquette_conditional_absolute_upper':str(directional),
                      'temporal_fibers':temporal_fibers(directional),
                      'spatial_tail':spatial_tail(density),
                      'separated_return_test':separated_return_test()}, indent=2))


if __name__ == '__main__':
    main()
