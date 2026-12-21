"""Evaluate WS514, WS516 and WS522 on a finite score profile.
Run python3 score_profile.py --help. No dependencies outside Python.
Numbers are diagnostics only unless the inputs have rigorous bounds.
"""
import argparse
import csv
import json
import math


def profile(rows, beta, s, b, eps=None, K=None):
    """Rows (j, d_j) or (j, d_j, mse_j). mse_j predicts S_j from X_(j-1).
    The first row has no preceding jump. Missing mse uses the score predictor.
    Values are population moments, not individual sample scores.
    """
    if b < 1 or not all(math.isfinite(x) and x > 0 for x in (beta, s)):
        raise ValueError("require b >= 1, beta > 0 and s > 0")
    if len(rows) < 2 or any(len(r) not in (2,3) for r in rows):
        raise ValueError("need >=2 consecutive rows (j,d[,mse])")
    m = b+1+len(rows)
    if b > m//8 or any(r[0] != i for i,r in enumerate(rows,b+2)):
        raise ValueError("require b <= m/8 and j = b+2,...,m")
    d = [r[1] for r in rows]
    if any(not math.isfinite(x) or x <= 0 for x in d):
        raise ValueError("all d_j must be finite and positive")
    H = [d[-1]/x for x in d]
    delta = [y-x for x,y in zip(H,H[1:])]
    if min(delta) <= 0:
        raise ValueError("need strictly decreasing d_j; check noise and precision")
    J = delta.copy()
    for i,row in enumerate(rows[1:]):
        if len(row)==3 and row[2] is not None:
            if not math.isfinite(row[2]) or row[2]<=0:
                raise ValueError("mse must be positive or omitted")
            J[i]=min(J[i], H[i+1]**2*row[2]/d[-1])
    if min(J)<=0:
        raise ValueError("prediction error underflow")
    pressure = 1.5*beta*s
    def solve(cost):
        P = math.inf
        for dh,c in zip(reversed(delta),reversed(cost)):
            P=dh+1/(1/P+1/(pressure*c))
        return 1/(H[0]+P)
    tau=(m-1)**2/(64*beta)
    a=s/tau
    R=math.fsum(1/x for x in delta)/m**2
    RJ=math.fsum(1/x for x in J)/m**2
    out=dict(m=m, s_over_tau=a, R=R, R_single_prediction=RJ,
             WS514=1/(1+pressure/(m*m*R)), WS522=solve(delta),
             WS522_prediction=solve(J))
    if eps is not None or K is not None:
        if (a<1 or eps is None or K is None or
            not all(math.isfinite(x) and x>0 for x in (eps,K))):
            raise ValueError("for the low band require s/tau >= 1, eps,K > 0")
        out["Q_tau_low_over_d_m"]=max(0.,out["WS522_prediction"]-K*(1+eps)/(1+a*eps))
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv",help="CSV header j,d with optional mse column, in layer order")
    p.add_argument("--b",type=int,required=True)
    p.add_argument("--beta",type=float,required=True)
    p.add_argument("--s-over-tau",type=float,default=1.)
    p.add_argument("--eps",type=float,help="threshold for tau*L")
    p.add_argument("--K",type=float,help="independent upper bound for Q_tau/d_m")
    args=p.parse_args()
    with open(args.csv, newline="",encoding="utf-8-sig") as f:
        rows=[(int(r["j"]),float(r["d"]),float(r["mse"]) if r.get("mse") else None)
              for r in csv.DictReader(f)]
    m=args.b+1+len(rows)
    if args.beta<=0:
        p.error("beta must be positive")
    s=args.s_over_tau*(m-1)**2/(64*args.beta)
    print(json.dumps(profile(rows,args.beta,s,args.b,args.eps,args.K),
                     indent=2,allow_nan=False))

if __name__=="__main__":
    main()
