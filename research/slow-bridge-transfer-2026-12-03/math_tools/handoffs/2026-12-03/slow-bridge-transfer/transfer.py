"""Rational replay of a fixed physical thickness, an exact cutoff, and a refinement test."""
from fractions import Fraction as F
from math import ceil, comb, floor
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/"column-wall-confirm"
k=F(1,4)
b=1-k
alpha=F(3,4)
xi=F(1,10)
tau=F(1,64)
R=[F(x,9) for x in [9,-18,105,-448,864,-768,256]]
# Coefficients of the central bridge probe (1+Y)U_5(Y)/6 in Y=exp(-h H/2).
C=[F(i,3) for i in (0,3,3,-16,-16,16,16)]
WEIGHT=[F(1),F(-4,3),F(124,9),F(-48),F(64),F(-256,9)]


def sparse(s,threshold=k):
    """R_s in T, and the bridge vector in Y before the common 1/s energy factor."""
    c=(1-threshold)**s
    assert 0<c<=F(1,4)
    denom=s*(1-c)**2
    def collect(terms):
        out={}
        for i,x in terms:
            out[i]=out.get(i,F(0))+x
        return {i:v for i,v in out.items() if v}
    time=collect([(0,1-c*c/denom),(1,-1),(s,(2*c+c*c)/denom),
                  (2*s,-(1+2*c)/denom),(3*s,1/denom)])
    probe=collect([(j*s,x/(1-c)) for j,x in enumerate((-c,-c,1,1))])
    loss=4*(1-c)/(27*s)
    assert c*c/denom<=loss<=4*threshold/27
    assert c*(2+c)<=(1-c)**2
    return time,probe,loss


def sparse_time(t,s=5):
    c=b**s
    return 1-t-(1-t**s)*(t**s-c)**2/(s*(1-c)**2)


def sparse_report():
    row,probe,loss=sparse(5)
    n=0
    for threshold,s in ((F(1,4),5),(F(1,2),2),(F(1,10),14),(F(1,100),138)):
        time,arm,peak=sparse(s,threshold)
        assert sum(v*(1-threshold)**i for i,v in time.items())==threshold
        assert sum(abs(a) for a in time.values())<=2+F(16,3*s)
        for j in range(65):
            y=F(j,64)
            t=y*y
            paid=sum(v*t**i for i,v in time.items())
            probe_value=sum(v*y**i for i,v in arm.items())
            assert paid+probe_value**2*(1-y**s)/(1+y**s)/s==1-t
            assert 0<=1-t-paid<=peak
            assert (paid>=threshold)==(t<=1-threshold)
            n+=1
    assert loss<F(1,36) and sum(map(abs,row.values()))<F(1507,500)
    cut=1-k-tau-loss
    return dict(time_in_T={str(i):str(v) for i,v in row.items()},
                bridge_in_Y={str(i):str(v) for i,v in probe.items()},variance_factor="1/5",
                moment_l1=str(sum(map(abs,row.values()))),moment_l1_upper=up(sum(map(abs,row.values()))),
                max_bridge_charge=str(loss),charge_upper=up(loss),
                slow_rayleigh_cutoff=str(cut),slow_rayleigh_cutoff_lower=down(cut),
                weight_above_half_lower=down(2*cut-1),rational_controls=n)


def value(coeff,t):
    a=F(0)
    for u in reversed(coeff):
        a=a*t+u
    return a


def down(x,d=12):
    return floor(x*10**d)/10**d


def up(x,d=12):
    return ceil(x*10**d)/10**d


def interval_upper(predicate,digits=12):
    # predicate is true to the right of the root.
    s=10**digits
    lo,hi=0,s
    assert predicate(F(1)) and not predicate(F(0))
    while hi-lo>1:
        m=(hi+lo)//2
        if predicate(F(m,s)):hi=m
        else:lo=m
    return F(hi,s)


def bernstein(p,a,c):
    """Coefficients on [a,c] via the affine change to [0,1]."""
    n=len(p)-1
    q=[sum(p[i]*comb(i,j)*a**(i-j)*(c-a)**j for i in range(j,n+1)) for j in range(n+1)]
    return [sum(q[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]


def polynomials():
    # The identities have degree <=12 in y. More points than degree suffice.
    for i in range(33):
        y=F(i,32)
        t=y*y
        a,r=F(1),y
        for _ in range(5):a,r=r,2*y*r-a
        u,v=F(1),2*y
        for _ in range(4):u,v=v,2*y*v-u
        assert value(C,y)==(1+y)*v/6
        assert value(R,t)==(1-t)*(1-(v/6)**2)==1-t-(1-r*r)/36
        assert value(R,t)-k==(b-t)*value(WEIGHT,t)
    bounds=[]
    for i in range(64):
        bounds.extend(bernstein(WEIGHT,F(i,64),F(i+1,64)))
    assert min(bounds)>F(87,100) and max(bounds)<F(117,100)
    cutoff=1-(k+tau)-F(1,36)
    assert cutoff==F(407,576)
    sparse=next(n for n in range(1,100) if F(n**n,(n+1)**(n+1))<=F(1,36))
    return dict(bridge_in_Y=list(map(str,C)),time_in_T=list(map(str,R)),
                weight_in_T=list(map(str,WEIGHT)),weight_bernstein_boxes=64,
                certified_weight=[down(min(bounds)),up(max(bounds))],
                moment_l1=str(sum(map(abs,R))),sparse_equal_tolerance_power=sparse,
                rayleigh_cutoff=str(cutoff),minimum_weight_T_above_half=str(2*cutoff-1))


def bound(p,n,d):
    # q is the neutral shear upper bound on P^n. T=P^(4d) always uses h=1/Tc.
    q=interval_upper(lambda z:1+2*z*z<=p*(1+2*z)**2)
    B=interval_upper(lambda z:z**n>=q**(4*d))
    micro=interval_upper(lambda z:z**n>=q)
    x=micro**2
    prior=1-x**(2*d)-2*d*x**d*(1-x)
    return B,dict(purity=str(p),period=n,d=d,short_ratio_upper=str(q),physical_T_upper=str(B),
                  T_upper_out=up(B,9),microstep_P_upper=up(micro,9),
                  prior_Rd_lower=down(prior),D_square_lower=down((1-B)**2),
                  R6_lower=down(value(R,B)),five_time_lower=down(sparse_time(B)),loss_lower=down(1-B))


def certificates():
    matched=json.loads((HERE/"neutral.json").read_text())
    rows={}
    for s in (3,6):
        p=F(matched[str(s)]["neutral_lower_billionths"],10**9)
        B,rows[str(s)]=bound(p,s,s//3)
        assert value(R,B)>k+tau
    # The last B is the fine box. Any equally sized trial spaces work.
    allowance=(1-alpha)*b-xi
    assert B<allowance and B**2/4<xi*tau
    bridge=value(R,B)-k-tau
    assert bridge>0 and sparse_time(B)>k+tau
    matched_slack=dict(A_upper_limit=str(allowance),A_slack_lower=down(allowance-B),
                        cross_square_upper=up(B**2/4),cross_square_limit=str(xi*tau),
                        R6_omitted_slack_lower=down(bridge),
                        five_time_omitted_slack_lower=down(sparse_time(B)-k-tau),
                        Dsquare_omitted_slack_lower=down((1-B)**2-k-tau))
    # Audit the independently archived one-circle reconstruction and the broader
    # fourteen-input event of the original two-circle experiment separately.
    data=HERE.parents[3]/"scalar"
    other=json.loads((data/"mixed_paired_center_temper_data/replication.json").read_text(),parse_float=F)
    controls={}
    for method in ("single_14","sewn_14"):
        tab={}
        for s in (3,6):
            if method=="single_14":
                p=other["geometries"][str(s)]["families"]["primary_14"]["purity_lower"]
            else:
                seq=json.loads((data/f"mixed_paired_center_sewn_data/l{s}.json").read_text(),parse_float=F)
                p=seq["joint"]["purity_lower"]
            B1,tab[str(s)]=bound(F(floor(p*10**9),10**9),s,s//3)
        passes=B1<=allowance and B1*B1/4<=xi*tau and sparse_time(B1)>=k+tau
        assert passes==(method=="single_14")
        # The unsplit positive block uses B1 on the entire fine space.
        retained=(1-alpha)*b-B1
        omitted=b-B1-F(781,34560)
        assert min(retained,omitted)>0
        controls[method]=dict(boxes=tab,split_uniform_test=passes,
            unsplit_slack_lower=down(min(retained,omitted)))
    # B=(q^4)^(1/3), B^2/4<=1/640 exactly if q^8<=1/160^3.
    P2=lambda q:(1+2*q*q)/(1+2*q)**2
    qcrit=interval_upper(lambda q:q**8*160**3>=1)
    matched_slack["split_purity_threshold_upper"]=up(P2(qcrit-F(1,10**12)))
    prior=json.loads((OLD/"two-arm-report.json").read_text())["wall_screen"]
    fixed={}
    for s,n in (("4",8),("6",6)):
        _,fixed[s]=bound(F(prior[s]["purity_lower"]),n,1)
        assert fixed[s]["D_square_lower"]>.25 and fixed[s]["R6_lower"]>.25
    return dict(neutral_matched=rows,one_step_slack=matched_slack,other_events=controls,
                ordinary_separate=fixed)


def controls():
    # Gaussian OU on the linear invariant sector, in a basis rotated relative to the modes.
    A=alpha*b+(1-alpha)*b-xi
    discarded=b-tau
    off2=xi*tau
    assert (b-A)*(b-discarded)==off2
    low=A+discarded-b
    assert 0<low<b and A*discarded-off2==low*b
    share=(discarded-low)/(b-low)
    cost=share*value(R,b)+(1-share)*value(R,low)
    five=share*sparse_time(b)+(1-share)*sparse_time(low)
    full=1-discarded
    assert cost<k+tau==full and five<full
    worse=off2+F(1,10000)
    assert A*discarded>worse and (1-A)*(1-discarded)>worse
    assert (b-A)*(b-discarded)-worse<0
    # A product of two independent sign chains. The second direction is not retained.
    hidden=F(15,16)**4
    observed=F(1,2)**4
    assert hidden>b and observed-alpha*observed<((1-alpha)*b-xi)
    assert 1-hidden<k+tau
    # A sequence of positive transitions with exact matches on the old modes and no uniform gap.
    example=[]
    for j in range(5,13):
        top=(1-F(1,2**j))**4
        assert top>b and 1-top<4*F(1,2**j)
        example.append(str(1-top))
    # The retained inequality is separately necessary for this block criterion.
    assert hidden-alpha*observed>(1-alpha)*b-xi and value(R,observed)>k+tau
    # Direct conditional means with each pair of endpoints. No formula for V enters this sum.
    count=0
    for q in (F(1,3),F(1,2),F(7,8),F(15,16),F(63,64)):
        t=q**4
        g=(t**5-b**5)/(1-b**5)
        def bridge(s):
            ans=F(0)
            for u in (-1,1):
                for v in (-1,1):
                    weights=[(1+x*u*q**s)*(1+x*v*q**s)/8 for x in (-1,1)]
                    ans+=4*weights[0]*weights[1]/sum(weights)
            return ans
        long=bridge(5)*(1+q**10)**2*g*g/5
        short=bridge(1)*(1+q**2)**2*g*g*sum(t**j for j in range(5))/5
        assert long==short==1-t-sparse_time(t)
        count+=1
    return dict(direct_sign_bridges=count,gaussian_sharp={"T_eigenvalues":[str(b),str(low)],"T_retained":str(A),
                            "T_omitted":str(discarded),"squared_coupling":str(off2),
                            "omitted_time_only":str(cost),"omitted_with_bridge":str(full),
                            "five_time_only":str(five),"five_time_bridge_needed":str(full-five),
                            "bridge_needed":str(full-cost),"perturbed_determinant":str(off2-worse)},
                hidden_slow_sign={"observed_T":str(observed),"hidden_T":str(hidden),
                                  "defect_tail_examples":example})


def report():
    return dict(five_time=sparse_report(),polynomials=polynomials(),bounds=certificates(),controls=controls())


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
