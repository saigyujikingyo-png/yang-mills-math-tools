"""Finite controls for MF; exact Fraction algebra and labelled float checks."""
from fractions import Fraction as F
import itertools
import json
import math
import random


def eye(d):
    return [[F(i == j) for j in range(d)] for i in range(d)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def add(a, b):
    return [[x+y for x,y in zip(ar,br)] for ar,br in zip(a,b)]


def scale(c, a):
    return [[c*x for x in row] for row in a]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def norm2(a):
    return sum(x*x for row in a for x in row)


def sub(a, b):
    return add(a, scale(-1, b))


def signed_permutation(d, rng):
    order = list(range(d))
    rng.shuffle(order)
    a = [[F(0) for _ in range(d)] for _ in range(d)]
    for i,j in enumerate(order):
        a[i][j] = F(rng.choice((-1,1)))
    return a


def prod(matrices, d):
    ans = eye(d)
    for a in matrices:
        ans = mul(ans, a)
    return ans


def mixture(matrices, weights):
    d = len(matrices[0])
    ans = scale(F(0), eye(d))
    for a,w in zip(matrices,weights):
        ans = add(ans,scale(w,a))
    return ans


def exact_controls():
    rng = random.Random(610206)
    d = 4
    weights = (F(1,2),F(1,3),F(1,6))
    identities = 0
    holonomy_cases = 0
    for length in (2,3,5,7):
        for _ in range(12):
            transports = [signed_permutation(d,rng) for _ in range(length)]
            maps = [[signed_permutation(d,rng) for _ in range(length)]
                    for _ in weights]
            strengths = [F(rng.randrange(1,5)) for _ in range(length)]
            signs = [1]*(length-1)+[-1]
            energy = F(0)
            for j in range(length):
                target = scale(signs[j],transports[j])
                transformed = [mul(mul(transpose(q[j]),transports[j]),
                                   q[(j+1)%length]) for q in maps]
                mean = mixture(transformed,weights)
                mean_sq = sum(w*norm2(sub(o,target)) for o,w in
                              zip(transformed,weights))
                deficit = -trace(mul(transpose(target),sub(mean,target)))
                assert deficit == mean_sq/2
                assert deficit >= 0
                energy += strengths[j]*mean_sq
                identities += 1
            h = prod(transports,d)
            resistance = sum(1/j for j in strengths)
            lower = F(4,d)*trace(h)**2/resistance
            assert energy >= lower
            holonomy_cases += 1

    # No complete vertex field on this trivial cycle can realize all targets.
    length = 4
    targets = [eye(d)]*(length-1)+[scale(-1,eye(d))]
    assert prod(targets,d) == scale(-1,eye(d))
    q = [signed_permutation(d,rng) for _ in range(length)]
    telescoped = [mul(transpose(q[j]),q[(j+1)%length]) for j in range(length)]
    assert prod(telescoped,d) == eye(d)

    # d=1: enumerate all fields and mix the unsatisfied-edge location.
    signs = [1,1,1,-1]
    scalar_fields = list(itertools.product((-1,1),repeat=4))
    energies = [sum((q[j]*q[(j+1)%4]-signs[j])**2 for j in range(4))
                for q in scalar_fields]
    assert min(energies) == 4
    chosen = []
    for bad in range(4):
        q = next(q for q in scalar_fields
                 if all(q[j]*q[(j+1)%4] == signs[j]*(-1 if j==bad else 1)
                        for j in range(4)))
        chosen.append(q)
    means = [sum(F(q[j]*q[(j+1)%4],4) for q in chosen) for j in range(4)]
    scalar_cost = sum(abs(means[j]-signs[j]) for j in range(4))
    assert scalar_cost == 2

    # d=4, L=2: exact inverse-complex-structure pair attains C*=2 beta.
    jmat = [[F(0),F(-1),F(0),F(0)],
            [F(1),F(0),F(0),F(0)],
            [F(0),F(0),F(0),F(-1)],
            [F(0),F(0),F(1),F(0)]]
    assert mul(jmat,jmat) == scale(-1,eye(4))
    assert transpose(jmat) == scale(-1,jmat)
    maps = [[eye(4),jmat],[eye(4),scale(-1,jmat)]]
    exact_cost = 0
    for edge,sign in enumerate((1,-1)):
        matrices = [mul(transpose(q[edge]),q[1-edge]) for q in maps]
        mean = mixture(matrices,(F(1,2),F(1,2)))
        assert mean == scale(0,eye(4))
        # Residual is -sign I, whose operator norm is exactly one.
        exact_cost += 1
    assert exact_cost == 2
    return {
        "fraction_trace_identities": identities,
        "fraction_weighted_holonomy_energy_cases": holonomy_cases,
        "incompatible_edgewise_target_control": "PASS: -I target product, I map product",
        "d1_L4_exact_optimal_mixed_cost_over_beta": str(scalar_cost),
        "d4_L2_exact_attaining_mixed_cost_over_beta": exact_cost,
    }


def float_attainment():
    j = [[0.,-1.,0.,0.],[1.,0.,0.,0.],
         [0.,0.,0.,-1.],[0.,0.,1.,0.]]
    identity = [[float(i == k) for k in range(4)] for i in range(4)]
    def rotation(theta):
        return add(scale(math.cos(theta),identity),scale(math.sin(theta),j))
    records = []
    max_error = 0.
    for length in (2,3,4,6,8,16,32):
        maps = [[rotation(sign*math.pi*x/length) for x in range(length)]
                for sign in (1,-1)]
        cost = 0.
        squared_energy = 0.
        for x in range(length):
            sign = -1 if x == length-1 else 1
            matrices = [mul(transpose(q[x]),q[(x+1)%length]) for q in maps]
            mean = mixture(matrices,(.5,.5))
            target_mean = scale(sign*math.cos(math.pi/length),identity)
            err = math.sqrt(norm2(sub(mean,target_mean)))
            max_error = max(max_error,err)
            assert err < 2e-14
            residual = sub(mean,scale(sign,identity))
            # The exact mean is scalar I, so Frobenius/sqrt(d)=operator norm.
            cost += math.sqrt(norm2(residual))/2
            squared_energy += sum(.5*norm2(sub(o,scale(sign,identity)))
                                  for o in matrices)
        optimum = length*(1-math.cos(math.pi/length))
        assert abs(cost-optimum) < 2e-13
        assert abs(squared_energy-8*optimum) < 3e-12
        records.append({"length":length,"attaining_cost_over_beta":cost,
                        "formula":optimum})
    return {"status":"NUMERICAL-DIAGNOSTIC, not interval arithmetic",
            "max_matrix_identity_error":max_error,
            "lengths":records}


if __name__ == "__main__":
    result={"baseline":"52a56fa0f82c8cab32da432da231fa4862b282c2",
            "exact":exact_controls(),"floating":float_attainment(),
            "claims_not_checked":["Wilson background typicality",
                                  "physical continuum gap",
                                  "actual free-energy lower bound"]}
    print(json.dumps(result,indent=2,ensure_ascii=False))
