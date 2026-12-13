"""Single ordinary heat circle. Rational algebra only, no sampled Wilson inputs."""
import argparse
import json
from fractions import Fraction as Q
from itertools import product


def require(condition, message):
    if not condition:
        raise ValueError(message)


def receipt(k,d,h,m=4):
    require(k>=1 and 1<=k*d<=k and 0<=h<=1,'incompatible input envelope')
    require(4<=m<=8192,'integer clock from 4 to 8192')
    good=h<1 and 4096*(k*d+h-1)**m<=(1-h)**m
    return dict(K=k,m=m,d_up=str(d),cost_up=str(h),aux_total_up=str(k*d/(1-h)) if h<1 else "unbounded",
                sufficient=good,requires="common physical shapes, complete conditional prefixes")


def audit():
    cases=0
    for k,l,m in product((1,2,3,4,8,16), range(1,11), range(1,8)):
        # Take entrywise sqrt of joint law, up to one normalizer.
        row=[[l,m],[m,l]]
        norm=l*l+m*m
        b=Q(1,k)
        # Nonnegative symmetric matrix, constant row sum is the operator norm.
        p1=Q(max(map(sum,row))**2,2*k*norm)
        lv=Q((l+m)**2,2*norm)
        roots=sum(Q(row[x][i]*row[y][i],4*norm)
                  for x,y,i in product(range(2),repeat=3))
        cost=Q(1,2)*(1-Q(2*l*m,norm))
        require(roots==lv==1-cost and p1==b*lv,"hard condition equality")
        require(1-lv==Q((l-m)**2,2*norm),"dropped coordinates")
        if k>1:
            require(p1<lv and p1>b*p1,"proper conditioning and independent path coin")
        # Positive fully correlated labels test the soft KL variational optimizer.
        # log(joint ratio) = log(L) + 2 log(tilt/mu), compared without logs.
        for i in range(2):
            mu=Q(row[0][i]**2,2*norm)
            tilted=Q(row[0][i],2*(l+m))
            require(tilted**2==mu/4/lv, "equal marginal Gibbs recovery")
        cases+=1
    d=Q(16,125)
    threshold=Q(101,1125)
    require(8*d==Q(9,8)*(1-threshold),"joint boundary")
    eps=Q(9,100)
    exp_bound=1+eps+eps**2/(2*(1-eps/3))
    require(8*d*exp_bound<Q(9,8),"mutual information")
    p0=receipt(8,d,threshold)
    p1=receipt(8,d,Q(1,26))
    p2=receipt(8,d,Q(1,5))
    require(p0['sufficient'] and p1['sufficient'] and not p2['sufficient'],"classification")
    table=[]
    for clock,a,rr,dd,ch in [(4,Q(11,90),Q(11,10),d,threshold),
                              (9,Q(1,10),Q(11,10),Q(14,100),Q(19,100)),
                              (12,Q(3,32),Q(9,8),Q(3,20),Q(1,5)),
                              (24,Q(2,25),Q(109,100),Q(4,25),Q(1,4))]:
        tau=rr/(8*a)-1
        criterion=receipt(8,dd,ch,clock)
        require(tau>=0 and 4096*tau**clock<=1 and criterion["sufficient"],"clock table")
        table.append(dict(two_lengths_tail_up=str(tau),single=criterion))
    return dict(cases=cases,table=table,boundary=p0,l3_m2=p1,l3_m1=p2,coarsening_hides_strict_failure=True,
                mutual_info='9/100',k_d_times_exp_up=str(8*d*exp_bound))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--test',nargs=3,metavar=('K','D_UP','C_UP'),help='use exact fractions')
    cli.add_argument('--m',type=int,default=4,help='T/s, integer at least 4')
    a=cli.parse_args()
    if a.test:
        k,d,h=a.test
        out=receipt(int(k),Q(d),Q(h),a.m)
    else:
        out=audit()
    print(json.dumps(out,sort_keys=True,indent=2))
