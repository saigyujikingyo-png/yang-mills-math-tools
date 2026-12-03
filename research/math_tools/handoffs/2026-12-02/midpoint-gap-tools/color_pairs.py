"""Certify the variance visible to a whole color from single and pair redraws."""
import argparse
from fractions import Fraction as Q
from itertools import combinations, product
import json


def linear_floor(single, pair, order):
    if order < 1 or single < 0 or pair < 0:
        raise ValueError("positive integer order and nonnegative influence bounds required")
    return max(Q(0), 2*(order*single-pair)/(order*(order+1)))


def best_order(single, pair):
    if single == 0:
        return 1
    ratio = 2*pair/single
    return max(1, -(-ratio.numerator//ratio.denominator))


def spectrum(components):
    v = sum(components.values())
    single = sum(k*w for k,w in components.items())
    pair = sum(k*(k-1)*w/2 for k,w in components.items())
    m = best_order(single, pair)
    floor = linear_floor(single, pair, m)
    assert all(linear_floor(single, pair, j) <= floor <= v for j in range(1,max(components)+3))
    return {"color_variance":v, "single":single, "pair":pair, "order":m, "floor":floor}


def hybrid_check():
    """A random exterior with nonuniform independent interior coordinates."""
    colors = list(product((-1,1),repeat=3))
    total_v = total_single = total_pair = Q(0)
    boundary_means = []
    for y,prob,odds in [(1,Q(2,5),(Q(1,3),Q(2,5),Q(4,7))),
                          (-1,Q(3,5),(Q(5,8),Q(1,4),Q(2,3)))]:
        def mass(x):
            v = Q(1)
            for a,p in zip(x,odds,strict=True):
                v *= p if a==1 else 1-p
            return v
        def f(x):
            a,b,c = x
            return 2*a+y*b*c+3*a*b*c
        def replace(x,u,inds):
            return tuple(u[j] if j in inds else t for j,t in enumerate(x))
        mean = sum(mass(x)*f(x) for x in colors)
        total_v += prob*sum(mass(x)*(f(x)-mean)**2 for x in colors)
        boundary_means.append((prob,mean))
        for x,u in product(colors,repeat=2):
            weight = prob*mass(x)*mass(u)
            for i in range(3):
                total_single += weight*(f(x)-f(replace(x,u,(i,))))**2/2
            for i,j in combinations(range(3),2):
                mixed = f(x)-f(replace(x,u,(i,)))-f(replace(x,u,(j,)))+f(replace(x,u,(i,j)))
                total_pair += weight*mixed**2/4
    m = best_order(total_single,total_pair)
    lower = linear_floor(total_single,total_pair,m)
    assert 0 < lower <= total_v
    overall_mean = sum(p*v for p,v in boundary_means)
    return {"true_bridge_seeing_no_exterior":total_v+sum(p*(v-overall_mean)**2 for p,v in boundary_means),
            "full_color_conditional_variance":total_v, "single_hybrids":total_single,
            "pair_hybrids":total_pair,"order":m,"certified_floor":lower}


def demo():
    additive = spectrum({1:Q(1)})
    product64 = spectrum({64:Q(1)})
    mixed = spectrum({3:Q(4,9),4:Q(1,9)})
    assert additive["floor"] == product64["floor"] == 1 and mixed["floor"]==Q(5,9)
    return {"additive_64_equal_links_each_1_over_64":additive,
            "one_product_of_64_links":product64,"adjacent_orders_sharp":mixed,
            "random_exterior_direct_hybrids":hybrid_check()}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--single-lower",type=Q)
    parser.add_argument("--pair-upper",type=Q)
    parser.add_argument("--order",type=int)
    args = parser.parse_args()
    if args.single_lower is None and args.pair_upper is None and args.order is None:
        result = demo()
    elif args.single_lower is None or args.pair_upper is None:
        parser.error("supply --single-lower and --pair-upper together")
    else:
        order = best_order(args.single_lower,args.pair_upper) if args.order is None else args.order
        result = {"order":order,"color_variance_lower":linear_floor(args.single_lower,args.pair_upper,order)}
    print(json.dumps(result,indent=2,default=str))
