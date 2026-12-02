"""Signed one-link Wilson bounds on adjacent spatial sums and their cubic channels."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import ceil
import gzip
import json

from .dyadic_thermal_single_link import link_moments
from .energy_range_loop_bound import incident, links, round_up
from .ward_overlap_attack.adjacent import HERE, grouped
from .ward_overlap_attack.indirect import reader


ALPHA = F(1, 33) + F(1, 2000000)


def upper9(x):
    return F(ceil(x * 10**9), 10**9)


def plaquette(axes, origin, periods):
    a, b = (i+1 for i in axes)
    return {(tuple((y+z)%p for y,z,p in zip(site,origin,periods)),direction)
            for site,direction in links([a,b,-a,-b],periods)}


def orbit_edges(dataset):
    box = tuple(dataset["native_periods"])
    weights = {}
    for a,b,disp,c,selected in dataset["orbit_certificates"]:
        key = tuple(a),tuple(b),tuple(disp)
        assert key not in weights
        weights[key] = F(c)
        offset = [v+int(i in a)-int(i in b) for i,v in enumerate(disp)]
        assert all(n%2==0 for n in offset)
        p = plaquette(a,(0,)*4,box)
        q = plaquette(b,[v//2 for v in offset],box)
        if p == q:
            assert not selected
            continue
        edge,other = [(tuple(e[:4]),e[4]-1) for e in selected]
        assert (edge in p-q and other in q-p) or (other in p-q and edge in q-p)
        assert incident(edge,box).isdisjoint(incident(other,box))
    assert weights == grouped(dataset["channel"],box,1)
    return weights


def signed_amplitude(weights, beta):
    assert sum(weights.values()) == 0
    pos = upper9(link_moments(6*beta)[1])
    neg = upper9(link_moments(4*beta)[1])
    second = upper9(link_moments(6*beta)[3])
    center = (pos-neg)/2
    halfwidth = (pos+neg)/2
    assert 0 <= neg <= pos < 1
    distinct_l1 = same_positive = same_negative = F(0)
    for (a,b,disp),weight in weights.items():
        if a != b or any(disp):
            distinct_l1 += abs(weight)
        elif weight > 0:
            same_positive += weight
        else:
            same_negative -= weight
    # All coincident plaquettes are positive squares after the common shift.
    cap = distinct_l1*halfwidth**2 + same_positive*(second+2*center*neg+center**2)
    return cap, {"center":str(center),"conditional_radius":str(halfwidth),
                 "one_link_mean_upper":str(pos),"minus_one_link_mean_lower":str(neg),
                 "coincident_second_moment_upper":str(second),"distinct_l1":str(distinct_l1),
                 "coincident_positive":str(same_positive),"coincident_negative":str(same_negative)}


def cubic_reader(channel, permutation=(0,1,2)):
    terms = defaultdict(F)
    for item in reader(channel)["left"]:
        plane = [abs(x)-1 for x in item["path"][:2]]
        plane = tuple(sorted(permutation[i] if i<3 else 3 for i in plane))
        terms[plane,item["offset"][3]] += F(item["weight"])
    assert sum(terms.values()) == 0
    return terms


def verify_cubic_decomposition():
    target = cubic_reader("mixed")
    for perm in permutations(range(3)):
        for word,v in cubic_reader("mixed",perm).items():
            target[word] -= v/6
    assert {w:v for w,v in target.items() if v} == dict(cubic_reader("shear"))


def main():
    verify_cubic_decomposition()
    with gzip.open(HERE/"adjacent_face_certificates.json.gz","rt") as source:
        inputs=json.load(source)
    old=json.loads((HERE/"adjacent.json").read_text())
    results=[]
    small={}
    for dataset, previous in zip(inputs,old,strict=True):
        if dataset["side"] != 1:
            continue
        beta=F(previous["beta"])
        weights=orbit_edges(dataset)
        box=dataset["native_periods"]
        channel=dataset["channel"]
        cap,cert=signed_amplitude(weights,beta)
        assert cap < F(previous["W1_upper_exact"])
        costs={}
        for row in previous["signed_rows"]:
            envelope=F(row["moment_proof"]["upper_per_W1_exact"])
            if box[0] == 4:
                envelope=min(envelope,ALPHA)
            assert envelope >= 0 and envelope*cap < F(row["upper_exact"])
            costs[row["id"]]=round_up(envelope*cap)
        results.append(dict(channel=channel,periods=box,beta=str(beta),
                            W1_upper_exact=str(cap),bounds=costs,**cert))
        if box[0] == 4:
            small[channel]=weights
        print(channel,box,"W1",round_up(cap),"first L",next(iter(costs.values())),flush=True)
    for sign in (-1,1):
        weights=defaultdict(F,small["mixed"])
        for word,c in small["shear"].items():
            weights[word]+=sign*c
        cap,cert=signed_amplitude(weights,F("2.299188"))
        results.append(dict(channel="mixed"+("+" if sign>0 else "-")+"shear",
                            periods=[4,4,4,12],beta="574797/250000",
                            W1_upper_exact=str(cap),L_upper_exact=str(cap*ALPHA),**cert))
        print(results[-1]["channel"],"W1",round_up(cap),"L",round_up(cap*ALPHA),flush=True)
    common_keys = small["mixed"].keys() | small["shear"].keys()
    scalar = {k:small["mixed"].get(k,0)-small["shear"].get(k,0) for k in common_keys}
    breakpoints = {F(0)} | {-small["shear"].get(k,0)/a for k,a in scalar.items()
                            if a and -small["shear"].get(k,0)/a>0}
    assert breakpoints == {F(0),F(1,4)}
    weights = {k:small["shear"].get(k,0)+a/4 for k,a in scalar.items()}
    cap,cert = signed_amplitude(weights,F("2.299188"))
    assert cert["distinct_l1"] == "1023/4" and cert["coincident_positive"] == "1/4"
    results.append(dict(channel="shear+scalar/4",periods=[4,4,4,12],beta="574797/250000",
                        W1_upper_exact=str(cap),L_upper_exact=str(cap*ALPHA),**cert))
    print("E plus scalar/4","W1",round_up(cap),"shear L",round_up(cap*ALPHA),flush=True)
    (HERE/"signed_adjacent_bounds.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__ == "__main__":
    main()
