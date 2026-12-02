"""Check the survival-conditioned collar bounds and the matched occupation constants."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from math import isqrt
from pathlib import Path


def ceil_fraction(value, scale):
    return F(-(-value.numerator * scale // value.denominator), scale)


def sqrt_upper(value, scale=10**21):
    root = isqrt(value.numerator*scale**2//value.denominator)
    if root**2*value.denominator != value.numerator*scale**2:
        root += 1
    return F(root,scale)


def exp_upper(x, order=72):
    """Positive Taylor series with a geometric bound on the omitted terms."""
    term = total = F(1)
    for i in range(1, order + 1):
        term *= x / i
        total += term
    assert x < order + 2
    return total + term*x/(order+1)/(1-x/(order+2))


def finite_wilson_bounds():
    def selected(site, direction):
        x,y,z = site
        return (y%2 == 0 and z%2 == 1, x%2 == 0 and z%2 == 0,
                x%2 == 1 and y%2 == 1)[direction]

    for side in (12,24):
        count = 0
        for site in product(range(side), repeat=3):
            count += sum(selected(site,i) for i in range(3))
            after = [tuple((v+(axis == i))%side for axis,v in enumerate(site)) for i in range(3)]
            for i,j in ((0,1),(0,2),(1,2)):
                assert sum((selected(site,i), selected(after[i],j), selected(after[j],i),
                            selected(site,j))) == 1
        assert count == 3*side**3//4
    for side, beta, width in ((12, "0.0775", 3), (12, "0.0775", 6),
                              (12, "2.299188", 400), (24, "2.510363", 800)):
        exp = exp_upper(2*F(beta))
        q = ceil_fraction((exp-1)/(exp+1), 10**22)
        columns = 3*side**3//4
        influence = ceil_fraction(q**width, 10**30)
        # atanh(x) = integral from 0 to x of 1/(1-u^2) <= x/(1-x^2).
        upper_atanh = influence/(1-influence**2)
        gain = min(8*columns*influence,16*columns*upper_atanh**2)
        print("Wilson", side, beta, width, "prediction gain <=",
              float(ceil_fraction(gain, 10**12)))


def matched_occupation():
    archived = json.loads(Path(__file__).with_name("mixed_paired_matched.json").read_text(),
                          parse_float=F)
    c, v = F("0.187781"), F("0.437227")
    assert all(row["posterior_square_prefactor"] < c and row["layer_multiplier"] < v
               for row in archived["rows"])

    def tail_bound(start):
        # Bound the tail product past cut by exp(x) <= 1/(1-x).
        cut = 48
        x = 3*c*v**cut/(1-v)
        assert 0 < x < 1
        value = ceil_fraction(1/(1-x), 10**35)
        for i in reversed(range(start, cut)):
            value = ceil_fraction(value*(1+3*c*v**i), 10**35)
        return value

    tails = [tail_bound(i) for i in range(20)]
    print("matched mass upper", float(ceil_fraction(tails[0], 10**6)))
    print("matched good-probability factor (>0.426720)", float(1/tails[0]))
    for i in (4, 6, 8):
        print("late cuts after", i, "merges, TV <=", float(ceil_fraction(1-1/tails[i], 10**7)))
    for probability in map(F, ("0.01", "0.0001", "0.000001", "0.000000001")):
        bound, cut = min((1-(1-min(1,4**i*probability))/b, i) for i,b in enumerate(tails))
        print("raw positive-circle probability", float(probability), "weighted upper",
              float(ceil_fraction(bound, 10**7)), "cut", cut)
    # log(4) < 1.3863 follows from this finite partial sum for the exponential.
    term = total = F(1)
    for i in range(1, 18):
        term *= F("1.3863")/i
        total += term
    assert total > 4
    entropy = 3*c*(1/(1-v)+F("1.3863")/(1-v)**2)
    print("matched relative entropy upper", float(ceil_fraction(entropy, 10**3)))
    speed = sqrt_upper(v)
    increment = 3*sqrt_upper(c)/2
    marked_entropy = increment*(1/(1-speed)+F("1.3863")/(1-speed)**2)
    print("matched physical-path entropy upper", float(ceil_fraction(marked_entropy, 10**3)))
    marked_memory = increment*speed**12/(1-speed)
    print("matched physical-path TV after 12 cuts <=", float(ceil_fraction(marked_memory,10**7)))


def matmul(a, b):
    columns = list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in columns] for row in a]


def posterior_square(rows, key):
    grouped = defaultdict(lambda: [F(0), F(0)])
    for sign, z, left, y, right, mass in rows:
        totals = grouped[key(z,left,y,right)]
        totals[0] += mass
        totals[1] += mass*sign
    mass = sum(total for total, _ in grouped.values())
    return sum(signed**2/total for total, signed in grouped.values())/mass


def check_two_spin_collar():
    """Exact physical-sign histories on a separate finite transfer control."""
    states = range(4)
    wall = lambda x: x//2
    wts = [2 if wall(x) == x%2 else 1 for x in states]
    t = [[F(wts[x]*wts[y] * 5**(wall(x) == wall(y)) * 2**(x%2 == y%2))
          for y in states] for x in states]
    assert all(t[x][y] == t[3-x][3-y] == t[y][x] for x,y in product(states, repeat=2))
    n = 18
    powers = [[[F(x == y) for y in states] for x in states]]
    for _ in range(n):
        powers.append(matmul(t,powers[-1]))
    plus = [[t[x][z]/2 for z in states] for x in states]
    minus = [[t[x][3-z]/2 for z in states] for x in states]
    live = [[plus[x][z]+minus[x][z] for z in states] for x in states]
    ordinary = sum(v*v for row in matmul(powers[n//2-1],live) for v in row)

    # At fixed observed walls, integrate the two cap interior spins freely.
    free = {}
    error = {}
    for wl, wy, wr in product(range(2), repeat=3):
        cand = (2*wy,2*wy+1)
        weights = [sum(t[l][y] for l in states if wall(l) == wl)
                   *sum(t[y][r] for r in states if wall(r) == wr) for y in cand]
        free[wl,wy,wr] = weights[0]/sum(weights)
        for l,r in product(states,repeat=2):
            if (wall(l),wall(r)) != (wl,wr):
                continue
            pinned = [t[l][y]*t[y][r] for y in cand]
            error[l,wy,r] = abs(pinned[0]/sum(pinned)-free[wl,wy,wr])
    wall_error = {(wl,wy,wr): max(error[l,wy,r] for l,r in product(states,repeat=2)
                                   if (wall(l),wall(r)) == (wl,wr))
                  for wl,wy,wr in product(range(2), repeat=3)}
    periodic_z = sum(powers[n][x][x] for x in states)
    periodic_bad = sum(powers[n-2][r][l]*t[l][y]*t[y][r]*wall_error[wall(l),wall(y),wall(r)]
                       for l,y,r in product(states,repeat=3))/periodic_z

    for j,b in enumerate((3,5,7,9)):
        early = b-2
        before = [matmul(t, a) for a in (minus,plus)]
        right = matmul(powers[n-early-b-1],live)
        rows = [(sign,z,l,y,r, left[l][z]*t[l][y]*t[y][r]*right[r][z])
                for sign,left in zip((-1,1),before)
                for z,l,y,r in product(states,repeat=4)]
        mass = sum(row[-1] for row in rows)
        predicted_mass = sum(v*v for row in matmul(powers[n//2-early],live) for v in row)
        assert mass == predicted_mass and mass >= ordinary / 4**j
        exact_tv = sum(m*error[l,wall(y),r] for _,_,l,y,r,m in rows)/mass
        endpoint = posterior_square(rows,lambda z,l,y,r:(z,y))
        kept = posterior_square(rows,lambda z,l,y,r:(z,wall(y)))
        walls = posterior_square(rows,lambda z,l,y,r:(z,wall(l),wall(y),wall(r)))
        both = posterior_square(rows,lambda z,l,y,r:(z,wall(l),y,wall(r)))
        assert kept <= endpoint <= walls+4*exact_tv and 0 < both-walls <= 4*exact_tv
        mean_wall_error = sum(m*wall_error[wall(l),wall(y),wall(r)]
                              for _,_,l,y,r,m in rows)/mass
        assert exact_tv <= mean_wall_error
        assert (mean_wall_error*mass/ordinary)**2 <= 4*periodic_bad  # seam identity weight 1/2

        # Independently propagate the two signs through a fresh match.
        c = matmul(powers[2],live)
        signed = [[(powers[b][y][z]-powers[b][y][3-z])/2 for z in states] for y in states]
        bias = [[signed[y][z]/c[y][z] for z in states] for y in states]
        assert endpoint == sum(m*bias[y][z]**2 for _,z,l,y,r,m in rows)/mass
        forecasts = [matmul(powers[2], a) for a in (minus,plus)]
        future = powers[n-2*b]
        first = second = joint_square = F(0)
        for z,y,yp in product(states,repeat=3):
            q, qp = bias[y][z], bias[yp][z]
            joint_square += c[y][z]*future[y][yp]*c[yp][z]*q**2*qp**2/mass
            for i,ip in product(range(2),repeat=2):
                weight = forecasts[i][y][z]*future[y][yp]*forecasts[ip][yp][z]/mass
                tilt = (1+(2*i-1)*q)*(1+(2*ip-1)*qp)
                first += weight*tilt
                second += weight*(tilt-1)**2
        assert first == 1+2*endpoint+joint_square and second == 2*endpoint+7*joint_square
        minus, plus = [[[a[y][z]*(1+sign*bias[y][z])/2 for z in states] for y in states]
                       for sign,a in zip((-1,1),forecasts)]
        live = [[c[y][z]*(1+bias[y][z]**2)/2 for z in states] for y in states]
        assert all(plus[y][z]+minus[y][z] == live[y][z] and
                   plus[y][z]-minus[y][z] == signed[y][z] for y,z in product(states,repeat=2))
        print("exact two-spin control", j, "gain", float(both-walls), "TV", float(exact_tv))


if __name__ == "__main__":
    finite_wilson_bounds()
    matched_occupation()
    check_two_spin_collar()
