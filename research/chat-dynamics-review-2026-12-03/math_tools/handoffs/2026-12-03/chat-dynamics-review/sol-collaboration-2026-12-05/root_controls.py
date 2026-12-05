"""Exact Gaussian-pair controls for the observed physical variance and drift.

This is a solvable non-Wilson model, not a sampling program or proof of any
uniform Wilson production bound. Python 3 standard library only.
"""
from fractions import Fraction as F
import json


def quantities(lam, t):
    den = 1 + 2*t*(1+lam)
    r = t*(1+lam)**2/den
    v = 1-r*r
    response = 2*t*(1+lam)**4/den**3
    production = 2*(1+lam)**4/den**4
    damping = 2*(1+lam)*response/den
    response_prime = 2*(1+lam)**4*(1-4*t*(1+lam))/den**4
    d = 1-lam*lam
    plus = v-d/2
    ell = 1-(1+lam)**2/4
    return v, response, production, damping, response_prime, d, plus, ell


def check():
    counts = {"physical_endpoint": 0, "swap_drift": 0, "sum_loss": 0,
              "geometry_constants": 0}
    negative_drift = negative_net_production = 0
    def require(group, condition):
        if not condition:
            raise AssertionError((group, counts[group]))
        counts[group] += 1
    for k in range(1, 9):
        lam=F(k,9)
        beta=lam/(1-lam*lam)
        v,r,prod,damp,rp,d,plus,ell=quantities(lam,beta)
        require("physical_endpoint", v==d and plus==d/2)
        require("sum_loss", d/2 <= ell <= d)
        for j in range(17):
            t=beta*F(j,16)
            v,r,prod,damp,rp,d,plus,ell=quantities(lam,t)
            require("swap_drift", plus>0 and v>=d)
            require("swap_drift", rp==prod-2*damp)
            require("swap_drift", damp>=r*r/plus)
            require("sum_loss", v-ell>0)
            # g=R/V_+, with V_+'=-R.
            gprime=rp/plus+r*r/(plus*plus)
            net=prod-2*(damp-r*r/plus)
            require("swap_drift", gprime+(r/plus)**2==net/plus)
            negative_drift+=int(rp<0)
            negative_net_production+=int(net<0)
    old_B2=6144**2
    new_B2=48
    require("geometry_constants", old_B2//new_B2==786432 and old_B2%new_B2==0)
    require("geometry_constants", 3*(2*2)**2==48)
    require("geometry_constants", 48*4**2==768)
    require("geometry_constants", 6*32*2==384 and 6*384*2==4608)
    require("swap_drift", negative_drift>0 and negative_net_production>0)
    v,r,prod,damp,rp,d,plus,ell=quantities(F(1,2),F(2,3))
    example={"lambda": "1/2", "beta": "2/3", "V":str(v),
             "V_plus":str(plus), "R":str(r), "production":str(prod),
             "damping":str(damp), "net_production":str(prod-2*(damp-r*r/plus)),
             "full_sum_loss":str(ell)}
    return {"counts":counts,"total":sum(counts.values()),"failures":0,
            "negative_R_prime_cases":negative_drift,
            "negative_net_production_cases":negative_net_production,
            "example":example,
            "scope":"Exact positive reversible Gaussian-pair quadratic-source model, with beta fixed by endpoint conditional independence. Does not test Wilson equilibrium, Ward-Hardy analytic domains, or a uniform mass gap."}


if __name__ == "__main__":
    print(json.dumps(check(),ensure_ascii=False,indent=2))
