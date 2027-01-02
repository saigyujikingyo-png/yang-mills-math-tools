"""SC: one fixed spatial section. All probabilities refer to the full trace at s."""
from fractions import Fraction as Q
from math import isqrt
from itertools import product

CHARGES = tuple(format(c, "03b") for c in range(8))
B = Q(23, 1000)


def prob(x):
    if type(x) not in (int, Q) or not 0 <= x <= 1:
        raise ValueError("use Fraction or integer in [0,1]")
    return Q(x)


def root_lower(x):
    scale = 10**24
    return Q(isqrt(x.numerator*scale**2//x.denominator), scale)


def top_lower(u, d):
    if 2*d <= u*u:
        return d/u
    return (u+root_lower(2*d-u*u))/2


def certify(*, s, k, space, common_action_id, joint_enclosure, neutral_top,
            mass_upper, neutral_collision_lower):
    if type(s) is not int or s < 4 or type(k) is not int or k < 1:
        raise ValueError("require s>=4, k>=1, both integers")
    if type(space) is not list or space != [2*k*s]*3 or any(type(x) is not int for x in space):
        raise ValueError("require one (2ks)^3 spatial section")
    if type(common_action_id) is not str or not common_action_id.strip():
        raise ValueError("missing action id")
    if joint_enclosure is not True or neutral_top is not True:
        raise ValueError("require simultaneous bounds and a neutral top eigenvector")
    if type(mass_upper) is not dict or set(mass_upper) != set(CHARGES):
        raise ValueError("need exactly eight binary labels 000 through 111")
    upper = [prob(mass_upper[c]) for c in CHARGES]
    u, d = upper[0], prob(neutral_collision_lower)
    if not u or sum(upper) < 1 or d > u*u:
        raise ValueError("inconsistent bounds")
    ell = top_lower(u, d)
    if not ell:
        return {"status": "inconclusive"}
    # Allocate the total residual mass against the largest caps first.
    budget, numerator = 1-ell, Q(0)
    for cap in sorted([u-ell, *upper[1:]], reverse=True):
        amount = min(budget, cap)
        budget -= amount
        numerator += amount**k
    x = numerator/ell**k
    a = x*(2+x)/(1+x)
    status = "conditional_finite_pass" if a < B else "inconclusive"
    return dict(status=status, p0_lower=ell, tail_ratio_upper=x,
                A_upper=a, j=k*s, common_action_id=common_action_id)


def purity(weights, k):
    return Q(sum(w**(2*k) for w in weights), sum(w**k for w in weights)**2)


def tests():
    good, bad = [12]+[1]*8, [71, 3]+[3]*6+[68]
    assert purity(good, 1) == purity(bad, 1) == Q(19, 50)
    assert 1-purity(bad, 3) > Q(49, 100)
    assert 1/purity([71]+[3]*7, 3)-1 < B
    assert 1/purity(good, 3)-1 < B
    args = dict(s=4, k=3, space=[24]*3, common_action_id="synthetic",
                joint_enclosure=True, neutral_top=True,
                mass_upper=dict(zip(CHARGES, [Q(651,1000)]+[Q(51,1000)]*7)),
                neutral_collision_lower=Q(362,1000))

    def run(**changes):
        return certify(**{**args, **changes})

    result = run()
    assert result["A_upper"] < Q(94, 10000)
    assert result["p0_lower"] <= Q(3, 5)
    exact = run(mass_upper=dict(zip(CHARGES, [Q(13,20)]+[Q(1,20)]*7)),
                neutral_collision_lower=Q(145,400))
    assert exact["p0_lower"] == Q(3,5) and exact["tail_ratio_upper"] == Q(1,216)
    assert run(mass_upper=dict(zip(CHARGES, [Q(74,160)]+[Q(3,160)]*6+[Q(68,160)])),
               neutral_collision_lower=Q(5050,160**2))["status"] == "inconclusive"
    assert run(neutral_collision_lower=0)["status"] == "inconclusive"
    count = 0
    for weights in product(range(1, 6), repeat=4):
        m = Q(sum(weights), 30)
        collision = Q(sum(w*w for w in weights), 30**2)
        for u, d in [(m, collision), (m+Q(1,100), collision*Q(99,100))]:
            assert top_lower(u,d) <= Q(max(weights), 30)
            count += 1
    caps = args["mass_upper"]
    invalid = [dict(s=3), dict(k=True), dict(k=0), dict(space=[24,24,24.0]),
               dict(common_action_id=" "), dict(joint_enclosure=1), dict(neutral_top=False),
               dict(mass_upper={key: caps[key] for key in CHARGES[:-1]}),
               dict(mass_upper={**caps, "111": 0.05}),
               dict(mass_upper={**caps, "010": False}),
               dict(mass_upper={**caps, "000": 0}),
               dict(mass_upper={**caps, "111": 0}),
               dict(neutral_collision_lower=Q(1,2)), dict(neutral_collision_lower=-1)]
    for changed in invalid:
        try:
            run(**changed)
        except ValueError:
            continue
        raise AssertionError("invalid data accepted")
    print(f"SC: {count} neutral checks, {len(invalid)} rejections, same P=19/50, "
          "joint good A<0.0094, bad A>0.49")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run tests without -O")
    tests()
