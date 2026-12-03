"""Independent rational Gini bounds by symmetrising reciprocal likelihoods."""
from fractions import Fraction as F
from math import factorial
from itertools import product
import json
from floors import HERE

def down(x,k=18):
    return F(x*10**k//1,10**k)
def up(x,k=18):
    return -down(-x,k)

def sphere(q):
    x=q/4
    assert 0<x<60
    term=total=F(1)
    for j in range(1,49):
        term*=x/(j*(j+1)); total+=term
    rem=term*x/(49*50)/(1-x/(50*51))
    return down(total,22),up(total+rem,22)

def exp_upper(x):
    assert 0<x<=16
    a=s=F(1)
    for i in range(1,83):
        a*=x/i;s+=a
    return up(s+a*x/83/(1-x/84),22)

def cap(beta):
    Mmin,Mmax=sphere(4*beta**2)
    density=up(2*exp_upper(6*beta)/(F('3.14159')*sphere(36*beta**2)[0]))
    # sqrt(1-s^2/4) <= 1-s^2/8. Degree 20 exponential upper.
    coeff=[(-3*beta)**k/factorial(k) for k in range(21)]
    def p(s):
        rad=sum(v*s**(2*k+3)*(F(1,2*k+3)-s*s/(8*(2*k+5))) for k,v in enumerate(coeff))
        return max(F(0),down(1-density*rad))
    a=up(1/Mmin)
    gain=0
    n=0
    for i in range(1,385):
        s=F(i,512)
        lo,hi=sphere(beta**2*(4-s*s))
        l,h=down(1/hi),up(1/lo)
        assert h>=l>a and h<1
        q=max(F(0),p(s)-up(h/(1+h)))
        gain+=down(2*(l-a)*q*q,22)
        a=h
        if q>0:n+=1
    c=down(2/(Mmax+1)+gain,12)
    rho=1-c
    old=json.loads((HERE.parent/"wall-refresh/gini.json").read_text())['certificates'][
        '2.299188' if beta==F('2.299188') else '2.510363']
    vals=dict(two=c,two_extra=rho*c,four=1-rho**2,four_extra=rho**2*(1-rho**2),
        physical_B=4*c/(1+rho),physical_T_extra=4*((1-rho**2)/(1+rho**2)-c/(1+rho)))
    out={k+"_lower_1e9":int(10**9*x) for k,x in vals.items()}
    assert all(out[k]>old[k] for k in out)
    out.update(used_shells=n,base_gain_floor_1e12=int(gain*10**12),
               old_last_cap_recheck_floor_1e9=int(p(F(old['shells'],100))*10**9))
    assert out['old_last_cap_recheck_floor_1e9']>=old['last_survival_lower_1e9']
    return out

def laws():
    count=0
    for M in (F(2),F(4),F(9)):
        grid=[1/M,F(3,4),F(1),F(4,3),M]
        for row in product((1,2,3),repeat=5):
            mu=dict(zip(grid,[F(y,sum(row)) for y in row]))
            u=sum(x*w for x,w in mu.items())
            nu={x:mu[1/x]/(x*u) for x in grid}
            bar={x:(mu[x]+u*nu[x])/(1+u) for x in grid}
            assert sum(nu.values())==1 and sum(x*w for x,w in bar.items())==1
            assert all(bar[1/x]==x*bar[x] for x in grid)
            def ab(p):return sum(p[x]*p[y]*abs(x-y) for x in grid for y in grid)/2
            g=ab(mu)/u
            assert ab(nu)*u==g and ab(bar)>=g
            y=[1/M,F(3,4),F(1)]
            h={x:bar[x]*(1+x) if x<1 else bar[x] for x in y}
            assert sum(h.values())==1
            exact=sum(h[x]*h[z]*2*min(x,z)/(1+min(x,z)) for x in y for z in y)
            assert exact==1-ab(bar)
            lower=2/(M+1)
            for a,b in zip(y,y[1:]):
                p=min(sum(v[x] for x in grid if x>=b) for v in (mu,nu))
                lower+=2*(b-a)*max(0,p-b/(1+b))**2
            assert 1-g>=exact>=lower
            count+=1
    return count
def report():
    bounds={b:cap(F(b)) for b in ('2.299188','2.510363')}
    data=json.loads((HERE.parent/"z2-color-paths/confirmation.json").read_text())
    assert data["confirm_sha256"]=="8e742267693728248afff24fed86afd823ff981e5a0cfa44578570654a278476"
    c=F(bounds["2.299188"]["two_lower_1e9"],10**9)
    rows={}
    for n,obj in data['boxes'].items():
        rows[n]={w:int(10**12*c*F(str(obj["words"][w]["true_color"][0]))) for w in ("PM","PR","sum","diff")}
        assert obj["true_source"]["true_color"][0]==0
        rows[n]["Pz2"]=0
    return {"row_laws":laws(),"shell_grid":"1/512","bounds":bounds,"archived_working_lower_1e12":rows}
if __name__=='__main__':print(json.dumps(report(),indent=2,sort_keys=True))
