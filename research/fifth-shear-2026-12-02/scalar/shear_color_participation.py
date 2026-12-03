"""Exact independent-product controls and SU(2) bounds for spatial Wilson participation."""
import argparse
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import prod


def variance_budget(first_lower, pair_upper, links=None):
    """Lower-bound whole-color variance given joint outward bounds on I and K."""
    lower, upper = Q(first_lower), Q(pair_upper)
    if lower<0 or upper<0 or (links is not None and links<1):
        raise ValueError('nonnegative variance budgets and a positive number of links required')
    if lower==0:
        return {'order':1,'lower':'0','cauchy_lower':'0'}
    order = int(1+2*upper/lower)
    if links is not None:
        order = min(order,links)
    envelope = 2*(order*lower-upper)/(order*(order+1))
    count_lower = lower/links if links is not None else Q(0)
    return {'order':order, 'lower':str(max(envelope,count_lower)),
            'cauchy_lower':str(lower**2/(lower+2*upper))}


def neighboring_gram():
    N = 6
    probabilities = [Q(j+1, 2*j+3) for j in range(N)]
    mat = [[Q(0) for j in range(3)] for i in range(3)]
    sparse = [[Q(0) for j in range(3)] for i in range(3)]
    local = [Q(0)]*3
    for state in product((0,1),repeat=N):
        weight = prod(p if v else 1-p for p,v in zip(probabilities,state))
        centered = [v-p for v,p in zip(state,probabilities)]
        score = []
        for i, z in enumerate(centered):
            a = state[(i-1)%N]
            b = state[(i+1)%N]
            score.append((z,z*(a+b)/2,z*a*b))
        for a in range(3):
            local[a] += weight*sum(s[a]**2 for s in score)
            for b in range(3):
                mat[a][b] += weight*sum(s[a] for s in score)*sum(s[b] for s in score)
                sparse[a][b] += weight*sum(s[a]*(score[(i-1)%N][b]+s[b]+score[(i+1)%N][b])
                                            for i,s in enumerate(score))
    assert mat==sparse
    assert all(mat[k][k]<=(k+1)*local[k] for k in range(3))
    assert mat[1][1]>local[1] and mat[2][2]>local[2]
    return len(mat)**2


def rational_controls():
    # Resample in biased product measures, starting from ordinary function values rather than known components.
    tests = 0
    sharp_pairs = 0
    for N in (2, 3, 4, 5):
        states = list(product((0, 1), repeat=N))
        probs = [Q(i+1, 2*i+3) for i in range(N)]
        weights = [prod(p if v else 1-p for p, v in zip(probs, x)) for x in states]
        subsets = [s for k in range(N+1) for s in combinations(range(N), k)]
        for seed in (2, 5, 13, 19):
            data = [Q((seed*(i*i+3*i)+i**3+7) % 23-11, 7) for i in range(len(states))]
            components = {}
            by_order = [Q(0)]*(N+1)
            for s in subsets:
                cond = []
                for x in states:
                    indices = [i for i, y in enumerate(states) if all(x[e]==y[e] for e in s)]
                    val = sum(weights[i]*data[i] for i in indices)/sum(weights[i] for i in indices)
                    cond.append(val)
                smaller = [parts for w, parts in components.items() if set(w)<set(s)]
                parts = [v-sum(other[i] for other in smaller) for i, v in enumerate(cond)]
                components[s] = parts
                by_order[len(s)] += sum(w*a*a for w, a in zip(weights, parts))
            variance = sum(by_order[1:])
            I = sum(m*b for m, b in enumerate(by_order))
            K = sum(Q(m*(m-1), 2)*b for m, b in enumerate(by_order))
            def redraw(indices):
                answer = Q(0)
                for x, w in zip(states, weights):
                    for choices in product((0, 1), repeat=len(indices)):
                        probability = prod(probs[i] if bit else 1-probs[i] for i, bit in zip(indices, choices))
                        delta = Q(0)
                        for mask in product((0, 1), repeat=len(indices)):
                            corner = list(x)
                            for select, i, bit in zip(mask, indices, choices):
                                if select: corner[i] = bit
                            delta += (-1)**sum(mask)*data[states.index(tuple(corner))]
                        answer += w*probability*delta*delta
                return answer
            assert I == sum(redraw((i,)) for i in range(N))/2
            assert K == sum(redraw((i, j)) for i, j in combinations(range(N), 2))/4
            ratio = 1+2*K/I
            r = ratio.numerator//ratio.denominator
            envelope = 2*(r*I-K)/(r*(r+1))
            assert I**2/(I+2*K) <= envelope <= variance
            assert Q(variance_budget(I,K,N)['lower']) == envelope
            assert envelope == max(2*(j*I-K)/(j*(j+1)) for j in range(1,N+1))
            thin = Q(2, 5)
            direct = Q(0)
            for x, w, val in zip(states, weights, data):
                for y, val2 in zip(states, data):
                    transition = prod((1-thin)*(a==b)+thin*(p if b else 1-p)
                                      for a, b, p in zip(x, y, probs))
                    direct += w*transition*(val-val2)**2/2
            assert direct == sum((1-(1-thin)**m)*b for m, b in enumerate(by_order) if m)
            assert thin*variance <= direct <= variance
            tests += 1
        for r in range(1, N):
            for a, b in [(Q(1), Q(1, 3)), (Q(1, 7), Q(2)), (Q(3), Q(0))]:
                I = r*a+(r+1)*b
                K = (r*(r-1)*a+r*(r+1)*b)/2
                assert 2*(r*I-K)/(r*(r+1)) == a+b
                sharp_pairs += 1
    # If all scores equal the product of r unbiased signs, the r-times Gram cost is attained.
    for r in range(1, 9):
        scores = [[prod(x)]*r for x in product((-1, 1), repeat=r)]
        assert sum(sum(h)**2 for h in scores) == r*sum(sum(i*i for i in h) for h in scores)
    assert variance_budget('7/4','1',3)['lower']=='5/6'
    assert variance_budget('1','100',3)['lower']=='1/3'
    assert variance_budget(0,2,3)['lower']=='0'
    return {'biased_product_cases':tests, 'adjacent_order_sharp_cases':sharp_pairs,
            'neighbor_gram_entries_checked':neighboring_gram(),
            'score_multiplicity_sharp_cases':8}


def radial_series(x, v, depth=40):
    # sum x**j/(j! (j+v)!), with v=1 or 2. Monotone successive term ratios.
    term = Q(1, 1 if v==1 else 2)
    total = term
    for j in range(1, depth+1):
        term *= x/(j*(j+v))
        total += term
    ratio = x/((depth+1)*(depth+v+1))
    assert ratio < 1
    return total, total+term*ratio/(1-ratio)


def eigen_floors(s):
    zlo, zhi = radial_series(s*s/4, 1)
    nlo, nhi = radial_series(s*s/4, 2)
    transverse_lo, transverse_hi = nlo/(2*zhi), nhi/(2*zlo)
    parallel_lo = 1-3*transverse_hi-(s*transverse_hi)**2
    return min(transverse_lo, parallel_lo), 1-(s*transverse_hi)**2


def magnetic_floor(beta):
    t = 6*beta
    # Rotation fixes the tilt direction. From the left grid point s to s+1/32,
    # d mu_t / d mu_s >= exp(-2/32) >= 15/16, so every directional variance transfers.
    step = Q(1, 32)
    last = int(t/step)
    covariance = Q(15,16)*min(eigen_floors(k*step)[0] for k in range(last+1))
    # The mean axial coordinate A(t) increases, as A'(t) is its variance.
    trace = eigen_floors(t)[1]
    assert covariance>0 and trace>0
    def floor_str(x):
        scaled = int(x*10**12)
        return f'{scaled//10**12}.{scaled%10**12:012d}'
    return {'beta':str(beta), 'grid_intervals':last+1, 'minimum_covariance_lower':floor_str(covariance),
            'trace_covariance_lower':floor_str(trace),
            'volume_times_bare_magnetic_variance_lower':floor_str(covariance*trace/2)}


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--budget',nargs=2,metavar=('FIRST_LOWER','PAIR_UPPER'))
    parser.add_argument('--links',type=int)
    args=parser.parse_args()
    result=(variance_budget(*args.budget,links=args.links) if args.budget else
            {'product':rational_controls(),
             'bare_wilson':[magnetic_floor(Q(v)) for v in ('2.299188','2.510363')]})
    print(json.dumps(result,ensure_ascii=False,indent=2))
