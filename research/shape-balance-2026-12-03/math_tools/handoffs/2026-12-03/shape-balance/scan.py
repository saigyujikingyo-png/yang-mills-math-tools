"""Finite-scan KL residuals. Sampling an actual conditional equilibrium state is an input."""
from fractions import Fraction as Q
from math import exp,log,log1p,sqrt
import json

def parameter(rng,R):
    """One continuous mixing point, without clipping the endpoints.
    For extreme R use extended precision near 0 and 1.
    """
    R=max(log(2),float(R))
    total=1+R-log(2)
    # On [0,1/2] the symmetrized law has constant area 1 and log area R-log(2).
    y=total*rng.random()
    r=exp(-R)*(y if y<=1 else exp(y-1))
    s=r if rng.random()<1-r else 1-r
    if not 0<s<1:raise ArithmeticError('increase precision for endpoint')
    return s,total,min(exp(R),1/min(s,1-s))

def signed_path(s,total,cap,profiles,coeff,odd=False):
    """x drawn from the initial average of two normalized profiles.
    profiles[j]=(k_j(x),l_j(x)) from a stationary-weighted conditional kernel,
    advanced with x and s fixed. Here g=0. No stationarity is tested by this call.
    """
    if not 0<s<1 or total<=0 or cap<1 or not coeff or abs(sum(coeff)-1)>1e-10:
        raise ValueError('invalid mixing law or polynomial')
    k,l=profiles[0]
    if min(k,l)<=0 or len(profiles)<2*len(coeff)-1+int(odd):raise ValueError('path')
    cost=0.
    for i,a in enumerate(coeff):
        for j,b in enumerate(coeff):
            p,q=profiles[i+j+int(odd)]
            if min(p,q)<=0:raise ValueError('positive profiles required')
            cost+=a*b*(p-q)/(s*p+(1-s)*q)
    return 2*total*((k-l)/(k+l))*(cost/cap)

def rule(r):
    """Positive piecewise secant rule, all point density ratios in [1/r,r]."""
    m=1
    while 2**m<r:m+=1
    left=[Q()]+[Q(1,2**i) for i in range(m,0,-1)]
    grid=left+[1-x for x in reversed(left[:-1])]
    w={u:Q() for u in grid}
    for u,v in zip(grid,grid[1:]):
        w[u]+=(v-u)*(3-2*u-v)/6
        w[v]+=(v-u)*(3-u-2*v)/6
    assert sum(w.values())==Q(1,2)
    return w

def predicted(weights,rows,s):
    """Rational comparison at one observed value. Reversible lazy independence MH."""
    d=[u-v for u,v in rows]
    w=[s*u+(1-s)*v for u,v in rows]
    lam=[p*v for p,v in zip(weights,w)]
    f=[a/b for a,b in zip(d,w)]
    truth=sum(a*b for a,b in zip(lam,f))**2/sum(lam)
    K=[[b*min(Q(1),v/u)/2 for b,v in zip(weights,w)] for u in w]
    for i,row in enumerate(K):row[i]+=1-sum(row)
    assert all(a*K[i][j]==b*K[j][i] for i,a in enumerate(lam) for j,b in enumerate(lam))
    def step(z):return [sum(a*b for a,b in zip(z,row)) for row in K]
    z=f;mom=[]
    for _ in range(6):
        mom.append(sum(a*b*c for a,b,c in zip(lam,f,z)))
        z=step(z)
    assert all(a>=b>=truth for a,b in zip(mom,mom[1:]))
    def fit(j):
        a,b,c=mom[j:j+3];dd=a-2*b+c
        assert dd>=0
        if dd==0:
            assert a==b==c
            return c
        x=(c-b)/dd
        ans=x*x*a+2*x*(1-x)*b+(1-x)**2*c
        assert truth<=ans<=c
        return ans
    ev,od=fit(0),fit(1)
    assert truth<=od<=ev
    if len(rows)==2:assert od==ev==truth
    return (truth,mom[0],mom[1],ev,od)

def run():
    from random import Random
    rng=Random(8129)
    tests=0;peak=Q();display=None;wrong=0;ratios=0
    for i in range(1,40):
        for j in range(1,40):
            u,v=Q(i,40),Q(j,40)
            if i==j:continue
            est=Q()
            for s,c in rule(max(u/v,v/u)).items():
                est+=c*(u-v)**2/(s*u+(1-s)*v)
            exact=float(u)*log(float(u/v))-float(u-v)
            assert exact-1e-14<=float(est)<=9/8*exact+1e-14
            ratios+=1
    for d in (2,3,5):
        for case in range(16):
            weights=[Q(rng.randrange(1,8)) for _ in range(d)]
            weights=[q/sum(weights) for q in weights]
            rows=[(Q(rng.randrange(1,20),20),Q(rng.randrange(1,20),20)) for _ in range(d)]
            rev=[(1-u,1-v) for u,v in rows]
            if case==0 and d==2:
                weights=[Q(1,2)]*2;rows=[(Q(9,10),Q(1,10)),(Q(1,10),Q(9,10))];rev=rows[::-1]
            tally=[Q()]*5
            for s,c in rule(20).items():
                for panel in (rows,rev):
                    res=predicted(weights,panel,s)
                    tally=[x+c*y for x,y in zip(tally,res)]
                    tests+=1
                    if s and s<1:
                        # Replacing the stationary tilted law by the base law can miss the target.
                        alt=sum(z*(a-b)/(s*a+(1-s)*b) for z,(a,b) in zip(weights,panel))**2
                        wrong+=int(alt*sum(z*(s*a+(1-s)*b) for z,(a,b) in zip(weights,panel))<res[0])
            if case==0 and d==2:
                assert tally[0]==tally[3]==tally[4]==0 and tally[1]>tally[2]>0
                display=[float('%.10g'%float(t)) for t in tally]
            if tally[1]>tally[0]:
                peak=max(peak,(tally[1]-tally[4])/(tally[1]-tally[0]))
    assert peak==1 and wrong>0
    draws=0
    for beta in (0.,.3,2.299188,2.510363):
        for j in range(120):
            s,z,cap=parameter(rng,12*beta)
            pairs=[(exp(rng.uniform(-6*beta,6*beta)),exp(rng.uniform(-6*beta,6*beta))) for _ in range(4)]
            for flag in (False,True):
                v=signed_path(s,z,cap,pairs,[-.5,1.5],flag)
                assert abs(v)<=8*z*(1+2e-12)
                draws+=1
    return dict(rational_conditional_tests=tests,grid_tests=ratios,incorrect_unweighted_shortfalls=wrong,
                equal_marginals=[*display],path_bounds=draws,
                fields=['exact_grid','unrefreshed','lag_one','even_degree_one','odd_degree_one'],
                integer_coarse_nodes=[len(rule(2**e)) for e in [40,44]],
                note='Stationary finite controls only. No original thermal growth rate.')
if __name__=='__main__':print(json.dumps(run(),sort_keys=True,indent=2))
