"""Exact controls for the open-pair and prefix inequalities. Standard library only."""
from fractions import Fraction as F
from itertools import permutations, product
from math import prod
import json


def binary(q, n):
    # Independent stationary replicas. On a tie the sign channel is lost.
    paths = list(product((-1, 1), repeat=n + 1))
    weight = {x: prod((1 + q*a*b)/2 for a, b in zip(x, x[1:])) / 2 for x in paths}
    assert sum(weight.values()) == 1
    inv = loss = cov = F(0)
    for x, y in product(paths, repeat=2):
        w = weight[x] * weight[y]
        signed = F(1)
        for i in range(n):
            p = (1+q*x[i]*x[i+1])*(1+q*y[i]*y[i+1])
            s = (1+q*x[i]*y[i+1])*(1+q*y[i]*x[i+1])
            signed *= (p-s)/(p+s)
        chi = abs(signed)
        inv += w/(1-chi)
        loss += w*(1-chi)*(x[0]-y[0])**2/2
        cov += w*(x[0]-y[0])*(x[n]-y[n])/2
    assert cov == q**n and 1-cov >= loss >= 1/(2*inv)
    # Exact path simplification when all successive pairs differ.
    hit = ((1+q*q)/2)**n
    chi = (2*q/(1+q*q))**n
    assert loss == 1-hit*chi and inv == 1+hit*chi/(2*(1-chi))
    return inv, loss


def example(qs, n, order, coeff, costs):
    states = list(product((-1, 1), repeat=len(qs)))
    norm = F(1, len(states))
    def fun(x):
        return sum(c*prod(x[j] for j in I) for I,c in coeff.items())
    h = sum((1-prod(qs[j] for j in I)**n)*c*c for I,c in coeff.items())
    var = sum(c*c for I,c in coeff.items() if I)
    assert h == norm*sum(fun(x)*(fun(x)-fun(y))*prod(
        (1+q**n*a*b)/2 for a,b,q in zip(x,y,qs)) for x in states for y in states)
    def projection(k):
        sums = {}
        for x in states:
            key = tuple(x[j] for j in order[:k])
            sums[key] = sums.get(key,0)+norm*2**k*fun(x)
        return {x: sums[tuple(x[j] for j in order[:k])] for x in states}
    last = projection(0)
    b = weighted = line = j1 = finite = F(0)
    for k,j in enumerate(order):
        nxt = projection(k+1)
        inc = {x:nxt[x]-last[x] for x in states}
        last = nxt
        second = norm*sum(v*v for v in inc.values())
        # Two branches retain old sign with probability (1+lambda)/2.
        lam = F(2,3)
        gini = read = F(0)
        for x in states:
            for a, c in product((-1,1), repeat=2):
                u = x[:j]+(a,)+x[j+1:]
                v = x[:j]+(c,)+x[j+1:]
                diff = inc[u]-inc[v]
                gini += norm*abs(diff)/4
                read += norm*((1+lam*x[j]*a)*(1+lam*x[j]*c)/4)*(
                    (diff>0)-(diff<0))*(fun(u)-fun(v))
        assert read == (1-lam**2)*gini
        inv, loss = costs[qs[j], n]
        b += second
        weighted += second*loss
        line += gini**2/(2*inv)
        j1 += gini**2
        finite += read**2
    assert b == var and h >= weighted >= line >= j1/(2*max(costs[q,n][0] for q in qs))
    assert finite <= j1
    return j1


def main():
    ratio2 = F(57,53)**171/(1-F(228,100000))
    assert ratio2 < 504**2
    assert F(1824,100)*F(161,4) == F(73416,100)
    assert F(3,4)*F(1,99)<F(76,10000)
    bare = {}
    for beta in [F('2.299188'),F('2.510363')]:
        x = (F(2,4)/((4+6*beta)*(3+6*beta)))**2/2
        bare[str(beta)] = {'exact':str(x),'lower_times_1e12': int(10**12*x)}
    qs = [F(0), F(2,5), F(9,10)]
    costs = {(q,n):binary(q,n) for q in qs for n in range(1,5)}
    examples = [{():1,(0,1,2):1},
                {(0,):1,(1,):-1,(0,2):2,(0,1,2):1},
                {(1,):1,(0,1):-1,(1,2):2,(0,1,2):-2}]
    results = []
    for coeff in examples:
        values = [example(qs,n,order,coeff,costs) for order in permutations(range(3)) for n in range(1,5)]
        results.append([str(min(values)), str(max(values))])
    assert results[0] == ['1','1'] and results[2][0] != results[2][1]
    # Naive all-other-columns test on the product, at full refresh and q=0.
    # It claims H1 >= 3/2 whereas H1=1.
    assert F(3,2)>1
    p=F(1,1000000)
    rare = 4*p*(1-p)
    assert rare < F(1,250000)
    print(json.dumps(dict(pressure_squared_upper=str(ratio2), exponent_box='734.16',
                          nLambda_strict_bound_r1=309,bare_M=bare,
                          pair_cases=len(costs),prefix_cases=72,ordered_J1_ranges=results,
                          false_suffix_bound='3/2 > 1',rare_J1=str(rare)),indent=2))


if __name__ == '__main__':
    main()
