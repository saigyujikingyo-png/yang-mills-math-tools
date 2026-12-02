"""Exact checks for the surviving sign on an unprocessed Wilson middle interval."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from math import isqrt
from pathlib import Path

from .paired_survival_positive_middle import third_block


def floor_decimal(x, digits=9):
    scale = 10**digits
    units = x.numerator * scale // x.denominator
    return f"{units // scale}.{units % scale:0{digits}d}"


def sqrt_upper(x, scale=10**21):
    if x == 0:
        return F(0)
    root = isqrt(x.numerator * scale**2 // x.denominator)
    if root**2 * x.denominator < x.numerator * scale**2:
        root += 1
    value = F(root, scale)
    assert value**2 >= x > (value - F(1, scale))**2
    return value


def matched_walls():
    archive = json.loads(Path(__file__).with_name("mixed_paired_matched.json").read_text(),
                         parse_float=F)
    assert archive["temperature_ladders"] == 32 and archive["nominal_union_failure"] == F(1, 20)
    for row in archive["rows"]:
        side = row["side"]
        # The printed working parameters were explicitly rounded upwards.
        c, v = ({3: (F("0.187781"), F("0.437227")),
                 6: (F("0.186448"), F("0.435155"))})[side]
        assert row["posterior_square_prefactor"] <= c and row["layer_multiplier"] <= v
        values = []
        for j in (1, 2, 3, 6, 12):
            delta = c * v**(j-1)
            values.append(floor_decimal(((1-delta)/(1+delta))**2))
        print("matched middle variance", side, values)
        loss = F(third_block(side)["positive_cubic"])
        survival_ratio_upper = 1-loss
        variance = (1/sqrt_upper(survival_ratio_upper)-1)**2
        print("post-third middle variance", side, floor_decimal(variance))


def multiply(left, right):
    columns = list(zip(*right))
    return [[sum(x*y for x,y in zip(row,column)) for column in columns] for row in left]


def matrix(size, entry):
    return [[entry(i,j) for j in range(size)] for i in range(size)]


def groups(rows, observe):
    mass_by_observation = defaultdict(lambda: [F(0), F(0)])
    for z, left, right, positive, negative in rows:
        cell = mass_by_observation[observe(z,left,right)]
        cell[0] += positive
        cell[1] += negative
    return mass_by_observation


def project(rows, observe):
    cells = groups(rows, observe)
    mass = sum(positive+negative for positive,negative in cells.values())
    mean = {key: (positive-negative)/(positive+negative)
            for key,(positive,negative) in cells.items()}
    risk = sum(4*positive*negative/(positive+negative)
               for positive,negative in cells.values())/mass
    return mass, mean, risk


def check_staggered_walls(transfer, powers, cut, live):
    """Compare exact odd wall correlations and the information lost at each cut."""
    states = range(len(transfer))
    parity = [(-1)**((i % 4).bit_count()) for i in states]
    length = min(3,6-cut)
    both = matrix(len(transfer), lambda i,z: live[0][i][z]+live[1][i][z])
    bias = matrix(len(transfer), lambda i,z: live[0][i][z]-live[1][i][z])
    forward = [multiply(powers[t],both) for t in range(length)]
    marked = [multiply(powers[t],bias) for t in range(length)]
    reverse = [multiply(powers[10-2*cut-t],both) for t in range(length)]
    for z in states:
        mass = sum(forward[0][i][z]*reverse[0][i][z] for i in states)
        predicted, fine_square, errors = [], [], []
        for p,d,r in zip(forward,marked,reverse):
            assert sum(d[i][z]*r[i][z] for i in states) == 0
            assert sum(parity[i]*p[i][z]*r[i][z] for i in states) == 0
            amplitude = abs(sum(parity[i]*d[i][z]*r[i][z] for i in states))/mass
            square = sum(d[i][z]**2*r[i][z]/p[i][z] for i in states)/mass
            predicted.append(amplitude)
            fine_square.append(square)
            errors.append(square - amplitude**2)
        product_rho = F(1)
        for t in range(length-1):
            joint = {(i,k): forward[t][i][z]*transfer[i][k]*reverse[t+1][k][z]/mass
                     for i,k in product(states,repeat=2)}
            wall_joint = defaultdict(F)
            for (i,k), probability in joint.items():
                wall_joint[parity[i],parity[k]] += probability
            rho = abs(sum(u*v*probability for (u,v),probability in wall_joint.items()))
            assert 0 <= rho < 1
            shared_risk = 1-(predicted[t]**2+predicted[t+1]**2)/2
            assert shared_risk >= (1-rho)/2
            assert max(0,predicted[t+1]-rho*predicted[t])**2 <= errors[t]
            overlap = sum(2*p*joint[i^1,k]/(p+joint[i^1,k]) for (i,k),p in joint.items())
            wall_overlap = sum(2*p*wall_joint[-u,v]/(p+wall_joint[-u,v])
                               for (u,v),p in wall_joint.items())
            assert 1-fine_square[t+1] >= overlap and overlap <= wall_overlap == 1-rho**2
            product_rho *= rho
        assert 1-fine_square[-1] >= (1-product_rho**2-errors[-1]
                                      -2*sum(sqrt_upper(error) for error in errors[:-1]))


def test_transfer(diagonal):
    """Keep four original-sign histories separately, including deaths on each arm."""
    states = range(8)  # a translation-invariant species and a Z2 x Z2 orbit
    size = len(states)
    single = matrix(size, lambda i,j:
                    F(1 + (2 if i//4 == j//4 else 1) * diagonal * ((i ^ j) % 4 == 0)
                      + (3 if i//4 == 0 else 9) * ((i ^ j) % 4 == 1)))
    transfer = multiply(single, list(zip(*single)))
    powers = [matrix(size, lambda i,j: F(i == j))]
    for _ in range(10):
        powers.append(multiply(transfer, powers[-1]))

    # The first and third leaf shifts coincide. Equal locations retain their multiplicity.
    def source(x, z, sign):
        return sum(transfer[x][z ^ (u ^ w) ^ (v << 1)]/8
                   for u,v,w in product(range(2), repeat=3) if (-1)**(u+v+w) == sign)

    alive = [matrix(size, lambda i,j: source(i,j,sign)) for sign in (1,-1)]
    dead = [matrix(size, lambda i,j: F(0)) for _ in (1,-1)]
    full_period = None
    small_error = positive_remainder = 0

    for cut in range(2, 6):
        old = [multiply(transfer, part) for part in alive]
        lost = [multiply(transfer, part) for part in dead]
        middle = powers[10-2*cut]
        fresh = [matrix(size, lambda i,j: part[i][j]**2/(old[0][i][j]+old[1][i][j]))
                 for part in old]
        # An originally positive path dies against a negative match, and conversely.
        killed = [matrix(size, lambda i,j: lost[s][i][j] +
                         old[s][i][j]*old[1-s][i][j]/(old[0][i][j]+old[1][i][j]))
                  for s in range(2)]
        assert killed[0] == killed[1]
        ordinary = [matrix(size, lambda i,j: fresh[s][i][j]+killed[s][i][j])
                    for s in range(2)]

        def endpoint_rows(left, right):
            return [(z,i,j, left[0][i][z]*middle[i][j]*(right[0][j][z]+right[1][j][z]),
                     left[1][i][z]*middle[i][j]*(right[0][j][z]+right[1][j][z]))
                    for z,i,j in product(states, repeat=3) if middle[i][j]]

        all_rows, old_rows, new_rows = (endpoint_rows(a,a) for a in (ordinary,old,fresh))
        half_rows = endpoint_rows(fresh,ordinary)
        mass = lambda rows: sum(positive+negative for _,_,_,positive,negative in rows)
        denominator, old_mass, new_mass = map(mass,(all_rows,old_rows,new_rows))
        if full_period is None:
            full_period = denominator
        assert denominator == full_period
        single_survival, h = mass(half_rows)/denominator, new_mass/denominator
        assert h >= single_survival**2

        endpoint = lambda z,i,j: (z,i,j)
        _, _, exact = project(new_rows, endpoint)
        delta = correction = F(0)
        for z,i,j,positive,negative in old_rows:
            x = ((positive-negative)/(positive+negative))**2
            y = ((old[0][j][z]-old[1][j][z])/(old[0][j][z]+old[1][j][z]))**2
            prob = (positive+negative)/old_mass
            delta += prob*x
            correction += prob*(x-y)**2/((1+x)*(1+y))
        ratio = new_mass/old_mass
        assert (1-exact)*4*ratio == 4*delta-2*correction
        assert 4*ratio >= (1+delta)**2 and exact >= ((1-delta)/(1+delta))**2
        positive_remainder += correction > 0

        for obs in (endpoint, lambda z,i,j: (z,(i % 4).bit_count() % 2),
                    lambda z,i,j: (z,i//4,j % 2), lambda z,i,j: (z,)):
            _, predictor, raw_risk = project(all_rows,obs)
            _, _, live_risk = project(new_rows,obs)
            assert live_risk >= exact
            new_cells = groups(new_rows,obs)
            raw_cells = groups(all_rows,obs)
            fixed_risk = sum(positive*(1-predictor[key])**2+negative*(-1-predictor[key])**2
                             for key,(positive,negative) in new_cells.items())/new_mass
            assert h*fixed_risk <= raw_risk-1+single_survival
            if raw_risk <= F(1,2):
                assert live_risk <= fixed_risk <= raw_risk
            err = sum(min(pair) for pair in raw_cells.values())/denominator
            live_err = sum(pair[1] if predictor[key] >= 0 else pair[0]
                           for key,pair in new_cells.items())/new_mass
            assert h*live_err <= err - (1-single_survival)/2
            assert h >= (1-2*err)**2
            if err <= F(1,4):
                assert live_err <= err
                small_error += 1
        if cut < 5:
            check_staggered_walls(transfer,powers,cut,fresh)
        alive, dead = fresh, killed
    assert positive_remainder >= 2
    return small_error


def plane_check():
    """Actual periodic xy links, leaf shifts, and the exposure of two plane scores."""
    weights = {r: defaultdict(lambda: [0,0]) for r in (1,2)}
    for r,source in weights.items():
        for u,v,w in product(range(2),repeat=3):
            source[((u+r*w) % 3,v)][(u+v+w) % 2] += 1
    for x,y in product(range(3),range(2)):
        assert weights[2][x,y] == weights[1][(x+1) % 3,y][::-1]

    for side in (5,6,9):
        for r in range(side):
            allowed = defaultdict(set)
            for u,v,w in product(range(2), repeat=3):
                allowed[((u+r*w) % side, v)].add((-1)**(u+v+w))
            assert all(len(signs) == (2 if r == 0 else 1) for signs in allowed.values())

        def plaquette(x,y):
            return ((x,y,0),((x+1) % side,y,1),(x,(y+1) % side,0),(x,y,1))

        for plane in (list(product(range(side), repeat=2)),
                      [(x,y) for x,y in product(range(side), repeat=2) if (x+2*y) % 3 == 0]):
            m = len(plane)
            for h in ((side//2,0),(0,1),(1,1)):
                exposure = defaultdict(int)
                for x,y in plane:
                    for edge in plaquette(x,y):
                        exposure[(1,edge)] += 4
                        exposure[(0,edge)] += 2
                    for edge in plaquette((x+h[0]) % side,(y+h[1]) % side):
                        exposure[(0,edge)] += 2
                assert max(exposure.values()) <= 8 and len(exposure) <= 12*m
                assert sum(n*n for n in exposure.values()) <= 12*m*8**2
                if m == side**2:
                    assert len(exposure) == 4*m
    beta, radius = F(1,10**32), F(1,4096)
    tail = (beta/radius)**5/(24*radius**2*(1-beta/radius))
    assert tail < beta**4/2048
    assert (F(128)*3)*beta/(1-beta) < 1
    print("plane label multiplicities, single-link bounds and strong-coupling tail verified")


if __name__ == "__main__":
    matched_walls()
    assert sum(test_transfer(c) for c in (4,200)) > 0
    print("two exact eight-state transfers, four cuts to the centre and staggered odd walls")
    plane_check()
