"""PA finite-sample sufficient checks under PA1-3. No Wilson data supplied.

Usage: python3 -I -B paired.py < record.json
       python3 -I -B paired.py --test
Rows are U. Use the FULL alphabet, including unobserved labels.
One prespecified trial only. Sampling assumptions cannot be checked from totals.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt, prod
import json
import sys


def require(ok, why):
    if not ok:
        raise ValueError(why)


def integer(n, minimum=0):
    require(type(n) is int and n >= minimum, "integer out of range")
    return n


def empirical_lower(table, n):
    # Downward rational enclosure of ||sqrt(table/n)||_4^4.
    scale = 10**12
    rows = [[isqrt((v*scale**2)//n) for v in row] for row in table]
    return Q(sum(sum(x*y for x,y in zip(a,b))**2 for a in rows for b in rows),
             scale**4)


def test_record(obj):
    require(type(obj) is dict and set(obj) == {"j","inner","labels","table","successes"},
            "need j, inner, labels, table, successes")
    j = integer(obj["j"],4)
    require(j%2 == 0, "j must be even")
    k = integer(obj["inner"],2)
    L = integer(obj["labels"],1)
    table = obj["table"]
    require(type(table) is list and len(table)==L and
            all(type(row) is list and len(row)==L for row in table), "full square table")
    counts = [sum(integer(v) for v in row) for row in table]
    n = integer(sum(counts),1)
    pairs = sum(count//2 for count in counts)
    good = integer(obj["successes"])
    require(good <= pairs, "too many successes for within-row pairs")
    m = 2*(2*j)**3+1
    a = Q(m,2*k)
    gamma_hi = 1/sum(a**i/factorial(i) for i in range(13))
    p = gamma_hi*(1-Q(1,2048))
    x = Q(2*good,n)
    # n+1 <= 2^bit_length(n), log 2 < .694
    power_ok = Q(n,16384) >= 7+(L*L-1)*n.bit_length()*Q(694,1000)
    table_ok = empirical_lower(table,n) >= Q(993,1000)
    matched_ok = x > p and n*(x-p)**2 >= 28*x*(1-p)
    return {"n":n, "pairs":pairs, "unpaired":n-2*pairs, "m":m,
            "type_bound":power_ok, "empirical_purity":table_ok,
            "matched_affinity":matched_ok,
            "sufficient_under_PA_assumptions":power_ok and table_ok and matched_ok,
            "scope":"one prespecified iid experiment, exact CH or dominated successes, PA.md"}


def unique(pairs):
    result = {}
    for key,value in pairs:
        require(key not in result, "duplicate field")
        result[key] = value
    return result


def controls():
    assert sum(Q(7)**i/factorial(i) for i in range(17)) > 1000
    assert sum(Q(".694")**i/factorial(i) for i in range(8)) > 2
    assert Q(".99824")**4 < Q(".993") and 1-Q(".99824")**2 < Q(".06")**2
    assert (Q(".99824")*(1-Q(1,32768))-Q(".06")/128)**4 > Q(".99")
    cnt = 0
    # Exact mgf over ordered iid label strings including odd counts.
    for n in range(1,9):
        for probs,aff in [([Q(1,4),Q(3,4)],[Q(1,9),Q(2,3)]),
                          ([Q(1,2),Q(1,2)],[Q(1),Q(0)])]:
            for z in [Q(11,10),Q(5),Q(40)]:
                mean = sum(p*h for p,h in zip(probs,aff))
                lhs = sum(prod(probs[i] for i in seq) *
                          prod((1+(z-1)*aff[i])**(seq.count(i)//2) for i in (0,1))
                          for seq in product((0,1),repeat=n))
                assert lhs**2 <= (1+(z-1)*mean)**n
                cnt += 1
    # Invented counts for arithmetic tests only.
    base = dict(j=4,inner=1025*1024,labels=2,
                table=[[500000,500000],[500000,500000]],successes=999520)
    key = "sufficient_under_PA_assumptions"
    assert test_record(base)[key]
    assert not test_record(dict(base,successes=999020))[key]
    assert not test_record(dict(base,table=[[1000000,0],[0,1000000]]))[key]
    assert not test_record(dict(base,table=[[20,0],[0,0]],successes=10))[key]
    assert test_record(dict(base,table=[[499999,500000],[500000,500001]]))["unpaired"]==2
    invalid = [dict(j=5),dict(inner=1),dict(successes=1000001),dict(labels=1),
               dict(table=[[0,0],[0,0]]),dict(table=[[-2,1],[0,0]]),
               dict(successes=True),dict(successes=1.0),dict(extra=1),
               dict(successes=1000000,table=[[499999,500000],[500000,500001]])]
    for edit in invalid:
        try:
            test_record(dict(base,**edit))
        except ValueError:
            continue
        raise AssertionError(edit)
    print(f"PA: {cnt} exact label-mgf cases, 5 synthetic decisions/count checks, {len(invalid)} malformed inputs rejected.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--test"]:
        require(__debug__, "assertions disabled")
        controls()
    else:
        require(len(sys.argv)==1, "expected stdin or --test")
        print(json.dumps(test_record(json.load(sys.stdin,object_pairs_hook=unique)),sort_keys=True))
