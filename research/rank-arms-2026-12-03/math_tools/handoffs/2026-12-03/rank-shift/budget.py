"""Rational upper budgets for one thermal circle. No noisy fits or inference."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json


def q(n):
    if isinstance(n,float):
        raise ValueError("use integers or strings for exact input")
    return F(n)


def budget(obj, detail=False):
    """Each kernel has rank <= k and an upper squared error R. See DICTIONARY."""
    M, Q = int(obj["M"]), q(obj["Q"])
    r = 2*int(obj.get("h",1))
    low, high = int(obj["low"]),int(obj["high"])
    if M < 2 or M != obj["M"] or Q < 1 or low >= high or r < 2 or r != 2*obj.get("h",1):
        raise ValueError("invalid degree, factor, or dyadic range")
    def pair(line):
        k,R = line
        if not isinstance(k,int) or k < 0 or q(R) < 0:
            raise ValueError("rank and error must be nonnegative")
        return k,q(R)
    tails = [pair(row) for row in obj["tails"]]+[(0,F(1))]
    trials = [pair(row) for row in obj["trials"]]+[(0,F(1))]
    # The zero kernel has squared error at most 1, since Tr gamma=1.
    zero = min(R for k,R in trials if not k)
    d = F(2)**low
    left = F(r,r-1)*min(d*k+s for k,s in tails)
    right = min(1,Q**r/M)*zero*(F(2)**high)**(1-r)/(r-1)
    total = left+right
    schedule = []
    for j in range(low,high):
        u=F(2)**j
        integral=(u**(1-r)-(2*u)**(1-r))/(r-1)
        best,source,kernel = min(
            ((k*u+R*integral*power)/den,source,index)
            for index,(k,R) in enumerate(trials)
            for source,power,den in (("near",F(1),1),("shifted",Q**r,M)))
        total+=best
        if detail:
            schedule.append([j,source,kernel,str(best)])
    return dict(bad_probability_cap=str(min(F(1),total)),total=str(total),
                left=str(left),right=str(right),schedule=schedule)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("json",type=Path)
    parser.add_argument("--detail",action="store_true")
    args=parser.parse_args()
    print(json.dumps(budget(json.loads(args.json.read_bytes()),args.detail),indent=2))
