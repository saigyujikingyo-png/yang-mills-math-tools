"""Replay the projected microstep identities and the published pure-time rectangles."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE_SHA = "82878e9d56ce5e7c285fc50c75fa5a5de08176f467c8cf0745adad47aabd32c0"
LAGS = (0,1,2,3,4,5,6,7,8,9,10,11,12,14,18)


def project(vector, direction):
    dot = sum(x*y for x,y in zip(vector,direction,strict=True))
    coefficient = dot/sum(y*y for y in direction)
    return [x-coefficient*y for x,y in zip(vector,direction,strict=True)]


def ray(values, vector):
    return sum(t*x*x for t,x in zip(values,vector,strict=True))/sum(x*x for x in vector)


def additive_budget(d):
    # Bound the denominator 1+x^2 below by 1, then maximize at x=d/(d+2).
    return 2*d*Q(d,d+2)**(2*d)*Q(2,d+2)**4


def ou(d):
    a = Q(1,4*d)
    p = [(1-a*m/2)/(1+a*m/2) for m in (1,2)]
    q = [x**d for x in p]
    t = [x**4 for x in q]
    w = [1-x*x for x in q]
    wp = [1-x for x in t]
    assert project([Q(1)]*2,wp)==project(t,wp)
    micro = [(1-x*x)/(1+x*x) for x in p]
    macro = [(1-x*x)/(1+x*x) for x in q]
    rescaled = [4*d*x*x*y for x,y in zip(q,micro)]
    for n in range(3):
        g = project([x**(4*n+1) for x in q],w)
        z = project([x**n for x in t],wp)
        first,second,third = ray(micro,g),ray(macro,g),ray(rescaled,z)
        assert 0<first<=2*a and second>=Q(9,41) and third>=Q(4,17)
    for x in p:
        excess = (3-4*x+x*x)/2-(1-x*x)/(1+x*x)
        assert excess==(1-x)**4/(2*(1+x*x))
        assert 0<=4*d*x**(2*d)*excess<=additive_budget(d)
    return {"d":d,"micro":float(first),"physical":float(second),"rescaled":float(third),
            "excess_upper":float(additive_budget(d))}


def angular_floor(cap, eta, epsilon):
    scale = 10**18
    def root_lower(x):
        return Q(isqrt((x*scale**2).__floor__()),scale)
    left = root_lower(eta*(1-epsilon**2))
    right = root_lower(cap-eta)+Q(1,scale)
    return max(0,left-epsilon*right)**2


def moment_test(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest()!=SOURCE_SHA:
        raise ValueError("expected the fixed spatial-word-gram sources.json")
    data = json.loads(raw)
    result = {}
    for box, values in data["boxes"].items():
        for j,(lo,hi) in zip(LAGS,values["joint_rect"][16:],strict=True):
            candidate = Q(11,200)*Q(13,500)**j
            assert Q.from_float(lo)<candidate<Q.from_float(hi)
        result[box] = len(LAGS)
    return result


def required_lags(n,d):
    # z uses time powers 0, 4d and 4nd. The denominator and the three
    # numerator terms all use the same Gram of this one source.
    powers = {0,4*d,4*n*d}
    sums = {i+j for i in powers for j in powers}
    return sums | {i+2*d+offset for i in sums for offset in (0,1,2)}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources",type=Path,default=HERE.parent/"source-bridge"/"sources.json")
    args = parser.parse_args()
    rows = [ou(d) for d in (1,2,4,8,16,32,64)]
    gap = angular_floor(Q(3,4),Q(1,4),Q(12,25))
    assert gap>Q(984520,10**8)
    missing = {n:sorted(required_lags(n,1)-set(LAGS)) for n in (0,1,2)}
    assert missing=={0:[],1:[],2:[15,16,19,20]}
    print(json.dumps({"OU":rows,"single_pole_compatible_pure_time_columns":moment_test(args.sources),
                      "missing_lags_d1":missing,"cutoff_example_certified_lower":"0.00984520"},indent=2))
