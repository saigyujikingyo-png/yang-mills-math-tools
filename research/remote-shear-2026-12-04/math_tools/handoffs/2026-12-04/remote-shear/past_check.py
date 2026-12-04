"""One-wall area price and an exact stationary short-past example. Read-only."""
import argparse
import hashlib
import json
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction as F
from itertools import product
from pathlib import Path


BETA = F("2.299188")
VACUUM_FLOOR = {4: F("7.32392e-19"), 6: F("9.40744e-19")}
REPORT = Path(__file__).resolve().parent.parent / "stratified-shear/report.json"
REPORT_HASH = "a11a52d09cd94b4178f7ade24e1d9313739cbf6cd74b9096658954dd235e1136"


def haar_bounds(x):
    term = total = F(1)
    for k in range(1, 73):
        term *= x*x / (4*k*(k+1))
        total += term
    ratio = x*x/(4*73*74)
    assert 0 < ratio < 1
    grid = 10**25
    return F(total*grid//1, grid), F(-(-(total+term*ratio/(1-ratio))*grid//1), grid)


def downward(q, digits=7):
    power = (Decimal(q.numerator)/Decimal(q.denominator)).adjusted()
    tick = F(10)**(power-digits+1)
    num = q//tick
    assert num*tick <= q < (num+1)*tick
    return f"{num//10**(digits-1)}.{num%10**(digits-1):0{digits-1}d}e{power:+d}"


def wilson(original):
    if original:
        payload = REPORT.read_bytes()
        assert hashlib.sha256(payload).hexdigest() == REPORT_HASH
        rows = json.loads(payload, parse_float=F)["time_bridge"]
        for side, floor in VACUUM_FLOOR.items():
            assert rows[str(side)]["vacuum_gram"] > floor
    out = {}
    for side, g in VACUUM_FLOOR.items():
        v = side**2
        p = F(v-1, 2*v)
        epsilon = haar_bounds(4*BETA)[0]**(v-2) / haar_bounds(4*BETA/p)[1]**(v-1)
        out[side] = {"one_wall_epsilon_lower": downward(epsilon),
                     "all_three_variance_fraction_lower": downward(epsilon*g/(18*side**3))}
    return out


def example():
    # Four spatial sites with independent copies of three temporal two-state coordinates.
    rates = (F(1,4),F(1,2),F(3,4))
    coeff = (F(1,8),-F(6,7),F(1))
    states = tuple(product((-1,1),repeat=3))
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def weights(i):
        return tuple(s**i for s in rates)
    modes = tuple(sum(a*s**j for j,a in enumerate(coeff,1)) for s in rates)
    assert modes == (F(-3,448),F(-3,112),F(15,448)) and sum(modes)==0
    d = dot(modes,modes)
    assert d == F(27,14336)
    transition = {}
    for x,y in product(states,repeat=2):
        q = F(1)
        for i,s in enumerate(rates):
            q *= (1+s*x[i]*y[i])/2
        transition[x,y] = q
    # Conditional numerator for S_c(X0) at the observed site. The other sites
    # have zero prediction given their present summed spins on this cancellation.
    groups, present = defaultdict(lambda:[F(),F()]), defaultdict(lambda:[F(),F()])
    raw_square = response = F()
    cross = [[F() for _ in coeff] for _ in coeff]
    for past3,past2,past1,now in product(states,repeat=4):
        history = (past1,past2,past3)
        prob = transition[past3,past2]*transition[past2,past1]*transition[past1,now]/8
        obs = tuple(sum(x) for x in history)
        source, reader = dot(modes,now), dot(coeff,obs)
        raw_square += prob*reader**2
        response += prob*source*reader/2  # M is normalized by sqrt(4).
        for i in range(3):
            for j in range(3):
                cross[i][j] += prob*dot(weights(i+1),now)*obs[j]/2
        for table,key in ((groups,(*obs,sum(now))),(present,sum(now))):
            table[key][0] += prob
            table[key][1] += prob*source
    assert sum(p for p,z in groups.values()) == 1
    assert cross == [[sum(weights(i+j))/2 for j in (1,2,3)] for i in (1,2,3)]
    assert all(z==0 for _,z in present.values()) and response==d/2
    toeplitz = sum(coeff[i]*coeff[j]*sum(weights(abs(i-j)))
                   for i in range(3) for j in range(3))
    assert raw_square == toeplitz
    past_fraction = sum(z*z/p for p,z in groups.values())/(4*d)
    witness_fraction = response**2/(raw_square*d)
    assert 0 < witness_fraction <= past_fraction <= 1
    return {"reflection_cross": str(response), "source_square": str(d),
            "past_reader_square": str(raw_square), "current_only_variance_fraction": 0,
            "current_only_residual_over_D_div_L": 4,
            "direct_reader_fraction": str(witness_fraction),
            "exact_past_projection_floor_to_six_decimals": str((past_fraction*10**6//1)/Decimal(10**6))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",action="store_true",help="also check the original vacuum Gram report")
    args = parser.parse_args()
    print(json.dumps({"wilson":wilson(args.source), "exact_example":example()},indent=2))
