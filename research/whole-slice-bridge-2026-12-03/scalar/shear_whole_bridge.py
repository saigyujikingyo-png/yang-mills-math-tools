"""Rational Wilson column and even/odd time-slice variance certificates."""
from fractions import Fraction as F
import json
from itertools import product
from math import log

from columns.certificate import endpoint_ratio, exp_upper, upper


def bridge_certificate(beta_t, beta_s, radius):
    cap, prefix = 20, 40
    coeff = [F(1)]
    for b in range(1,cap+1):
        ratio=endpoint_ratio(beta_t,b)*exp_upper(8*(b-1)*beta_s)
        coeff.append(upper((ratio-1)/(ratio+1)))
    tail_step=1
    for b in range(2,cap+1):
        if coeff[b]**tail_step < coeff[tail_step]**b:
            tail_step=b
    v=[F(1)]
    for d in range(1,prefix+tail_step+1):
        v.append(upper(min(v[d-b]*coeff[b] for b in range(1,min(cap,d)+1))))
    tail=coeff[tail_step]
    if tail*radius**tail_step >= 1:
        raise ValueError("the majorant needs a summable tail")
    total=F(1)
    for i in range(1,prefix+1):
        total += v[i]*(radius**i+radius**-i)
    for i in range(prefix+1,len(v)):
        total += v[i]*(radius**i/(1-tail*radius**tail_step)
                        +radius**-i/(1-tail*radius**-tail_step))
    alpha=upper(12*beta_s*total)
    if alpha >= 1:
        raise ValueError("the feedback did not close")
    c=upper(max(x*radius**i for i,x in enumerate(v)))
    s=1
    while 8*c*c >= (1-alpha)**2*radius**(2*s):
        s+=1
    rho=upper(2*c/((1-alpha)*radius**s))
    floor=1-rho*rho
    assert floor>F(1,2)
    return {"beta_t":str(beta_t),"beta_s_max":str(beta_s),"R":str(radius),
            "feedback_upper":str(alpha),"boundary_constant_upper":str(c),
            "arm_lattice_steps":s,"variance_floor":str(F((floor*10**9).__floor__(),10**9)),
            "uniform_gap_lattice_units_log_R":log(float(radius))}


def spin_circle_check(lam):
    masses={}
    for seq in product((-1,1),repeat=4):
        weight=F(1)
        for j in range(4):
            weight *= (1+lam*seq[j]*seq[(j+1)%4])/2
        masses[seq]=weight
    norm=sum(masses.values())
    total=sum(p*(x[0]+x[2])**2 for x,p in masses.items())/norm
    predicted=F(0)
    for odd in product((-1,1),repeat=2):
        subset={x:p for x,p in masses.items() if (x[1],x[3])==odd}
        predicted+=sum(p*(x[0]+x[2]) for x,p in subset.items())**2/(norm*sum(subset.values()))
    rho=2*lam/(1+lam**2)
    assert predicted/total==rho**2
    return str(1-predicted/total)


def time_refinement():
    # b=4N, beta_t=N, beta_s<=1/(500N), R^b=2, s=4b.
    q=F(16,625)
    deviation=(1+q)/(1-q)**3-1
    ratio=exp_upper(F(8,125))*(1+deviation)/(1-deviation)
    u=upper((ratio-1)/(ratio+1))
    assert u < F(1,6)
    alpha=upper(F(12,125)*(2/(1-2*u)+1/(1-u/2)))
    rho=upper(1/(4*(1-alpha)))
    floor=1-rho**2
    assert floor>F(4,5)
    return {"u_upper":str(u),"feedback_upper":str(alpha),"arm_in_tau":16,
            "variance_floor":str(F((floor*10**9).__floor__(),10**9)),"tau_gap_lower":"log(2)/4"}


def report():
    rows=[]
    choices=(("2.299188","1/200","6/5"),("2.299188","1/100","101/100"),
             ("2.510363","1/200","6/5"),("2.510363","1/110","51/50"))
    for t,s,r in choices:
        rows.append(bridge_certificate(F(t),F(s),F(r)))
    beta=F(31,400)
    rho=beta/(1-6*beta)
    return {"entire_bridge":rows, "temporal_refinement":time_refinement(),"four_slice_exact_variance_floors":[
            spin_circle_check(z) for z in (F(1,5),F(1,2),F(3,4))],"isotropic_one_step":{
            "beta":str(beta),"rho":str(rho),"variance_floor":str(1-rho*rho)}}


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
