"""Noninteger Rényi aspect on ordinary rectangular Wilson boxes. No simulation."""

from decimal import Decimal
from itertools import permutations, product
import json
from pathlib import Path

if __package__:
    from .mixed_paired_fractional_scale import Interval as I, odds
else:
    from mixed_paired_fractional_scale import Interval as I, odds


HERE = Path(__file__).parent
HALF = I("0.5")
ALPHA = I("1.5")


def moment(order, r):
    return ((1 + r.power(order)).ln() - order * (1 + r).ln()).exp()


def cost(order, r):
    y = r.power(order - 1)
    return (1 + r) * ((1 + r * y) * (1 + r).ln() / r - y * r.ln()) / (1 - y)


def micro_threshold(order, low, high):
    lo, hi = I(low), I(high)
    assert (-lo.ln() - 3 * cost(order, lo)).low > 0
    assert (-hi.ln() - 3 * cost(order, hi)).high < 0
    return I(moment(order, hi).low, moment(order, lo).high)


def moment_three_halves(r):
    return (1 + r * r.sqrt()) / ((1 + r) * (1 + r).sqrt())


def odds_three_halves_upper(p):
    # Binary search a decreasing function using only outward operations.
    lo, hi = Decimal(0), Decimal(1)
    assert moment_three_halves(I(1)).high < p.low <= 1
    for _ in range(96):
        mid = (lo + hi) / 2
        f = moment_three_halves(I(mid))
        if f.high < p.low:
            hi = mid
        elif f.low > p.low:
            lo = mid
        else:
            break
    return I(hi)


def integer_seed(p, end=64):
    # n=2j, L=3j. Actual seed n=4 has j=2.
    r = odds_three_halves_upper(p)
    for j in range(2, end):
        b = I(j + 1) / j
        for _ in range(3):
            r = odds_three_halves_upper(moment(ALPHA*b, r))
        r = I(r.power(b).high)
    rho = r * (I(7) / end).exp()
    c = 3 * cost(ALPHA, rho)
    assert rho.high < Decimal(1) / 16 and c.high < 7
    rate = (-r.ln() - c * (1 + I(1)/end)) * 2 / end
    assert rate.low > 0
    return rate


def four_step_upper(p6_upper):
    return moment_three_halves(odds(p6_upper).power(I(2)/3))


def four_step_lower(p3_lower, p6_lower):
    a = (1 + (2*p6_lower - 1).sqrt())/2
    B = 1 / p3_lower.sqrt()
    assert B.low > a.sqrt().high and (B*a.sqrt()).low >= 1
    moment_upper = a.power(I(2)/3) + (B-a.sqrt()).power(I(2)/3)*(1-a).power(I(1)/3)
    return moment_upper.power(-ALPHA)


def three_circle_check():
    for levels in ((5,4), (6,4,3,2), (12,9,7,5,3,1)):
        z3, z4, z6, z12 = (sum(level**t for level in levels) for t in (3,4,6,12))
        p3, p6 = I(z6)/(z3*z3), I(z12)/(z6*z6)
        actual = I(z6)/(I(z4)*I(z4).sqrt())
        lower, upper = four_step_lower(p3, p6), four_step_upper(p6)
        if len(levels) == 2:
            for bound in (lower, upper):
                assert bound.low <= actual.high and actual.low <= bound.high
        else:
            assert lower.high < actual.low and actual.high < upper.low


def sewn_check():
    a = (1, 0, 3, 2, 5, 4)
    b = (1, 2, 0, 4, 5, 3)
    tx = ((3, 1), (1, 2))
    piece = [[sum(tx[i][j]*tx[j][k] for j in range(2)) for k in range(2)]
             for i in range(2)]
    def trace_circles(perm):
        total = 0
        for state in product(range(2), repeat=len(perm)):
            term = 1
            for i,j in enumerate(perm):
                term *= piece[state[i]][state[j]]
            total += term
        return total
    tr4, tr6 = trace_circles((1,0)), trace_circles((1,2,0))
    assert trace_circles(a) == tr4**3 and trace_circles(b) == tr6**2
    def cycles(perm):
        seen, lengths = set(), []
        for i in range(len(perm)):
            if i in seen:
                continue
            k, length = i, 0
            while k not in seen:
                seen.add(k)
                length += 1
                k = perm[k]
            lengths.append(length)
        return sorted(lengths)
    assert min(sum(i != j for i,j in zip(a, perm)) for perm in permutations(range(6))
               if cycles(perm) == [3, 3]) == 4


def archived():
    data = json.loads((HERE/"mixed_paired_expansion_data"/"sewn.json").read_text(),
                      parse_float=Decimal)
    assert data["L"] == data["T"] == 6 and data["beta"] == Decimal("2.299188")
    upper6 = I(data["physical_purity_interval"][1])
    print("physical beta, four-step 3/2-moment upper", four_step_upper(upper6).high)
    print("physical beta, five-step 6/5-moment upper",
          moment(I("1.2"), odds(upper6).power(I(5)/6)).high)
    # Retain the original BAR fit and its conservative error.
    directory = HERE/"mixed_paired_half_box_data"
    if (directory/"ordinary3.json").exists():
        newer = json.loads((directory/"ordinary3.json").read_text(), parse_float=Decimal)
    elif (directory/"analysis.json").exists():
        newer = json.loads((directory/"analysis.json").read_text(), parse_float=Decimal)["ordinary3"]
    else:
        print("the registered ordinary-three fit has not been written")
        return
    from scipy.stats import t
    assert newer["L"] == 6 and newer["T"] == 3 and newer["beta"] == data["beta"]
    def lower125(d):
        # Only the statistical Student cut uses floating point (as in the archive).
        cutoff = I(str(t.ppf(.9875, int(d["df"]))))
        return (I(d["log_ratio"]) - cutoff*I(d["se_working"])).exp()
    lo3, lo6 = lower125(newer), lower125(data)
    if lo6.low <= HALF.high:
        print("joint lower from the three-step endpoint alone", lo3.sqrt().low)
    else:
        print("joint lower using three and six time steps", four_step_lower(lo3, lo6).low)
    print("source lower bounds at tail .0125 each", lo3.low, lo6.low)


if __name__ == "__main__":
    sewn_check()
    three_circle_check()
    for alpha, lo, hi in (("2", ".03064221046", ".03064221048"),
                          ("1.75", ".02047288970", ".02047288973"),
                          ("1.5", ".00840763124", ".00840763126"),
                          ("1.25", ".00051709855", ".00051709857"),
                          ("1.2", ".00012738129", ".00012738130")):
        p = micro_threshold(I(alpha),lo,hi)
        print(f"alpha={alpha} limiting moment in [{p.low:.12f}, {p.high:.12f}]")
    for p in (".98712", ".99"):
        print("four-step integer seed", p, "lower m*a*4", integer_seed(I(p)).low)
    # At q=exp(-L), L=10 is the worst endpoint of the uniform logarithmic-aspect bound.
    log_ratio = (I(6000)/64).ln()
    rate_factor = log_ratio - (3*10 + (I(64)*10).ln())/9
    assert rate_factor.low > Decimal("0.48") and (I(4).exp()*64/6000).high < 1
    q = I(352)/999
    lo3, lo6 = 1-324*q.power(12), 1-648*q.power(24)
    print("small-beta, four-step 3/2-moment lower", four_step_lower(lo3, lo6).low)
    archived()
