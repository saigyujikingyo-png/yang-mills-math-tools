#!/usr/bin/env python3
"""Exact rational enclosures for the original two-link Wilson star.
No NumPy, Monte Carlo, fitted coupling or finite-spin substitution.
Decimal strings are displays of outward-rounded rational endpoints.
"""
from fractions import Fraction as Q
from math import factorial, isqrt
import json
from pathlib import Path

DIGITS=12
SCALE=10**DIGITS

def out(q, upper=False, digits=10):
    scale=10**digits
    n=q.numerator*scale//q.denominator
    if upper and Q(n,scale)<q: n+=1
    sign='-' if n<0 else ''
    n=abs(n)
    return f'{sign}{n//scale}.{n%scale:0{digits}d}'

def interval(a,b):
    assert a<=b
    return {'lo':out(a),'hi':out(b,True)}

def sqrt_pair(x):
    assert x>=0
    n=isqrt(x.numerator*SCALE*SCALE//x.denominator)
    lo=Q(n,SCALE)
    assert lo*lo<=x<(lo+Q(1,SCALE))**2
    return lo,lo+Q(1,SCALE)

def f_pair(q, deriv=0, n=30):
    """f(q)=sum q^k/(4^k k!(k+1)!), d^deriv/dq^deriv.
    Positive tail after term n has ratio <= q/[4(n+2)(n+deriv+3)].
    """
    assert q>=0
    term=Q(1,4**deriv*factorial(deriv+1))
    total=term
    for k in range(1,n+1):
        term*=q/Q(4*k*(k+deriv+1))
        total+=term
    nxt=term*q/Q(4*(n+1)*(n+deriv+2))
    ratio=q/Q(4*(n+2)*(n+deriv+3))
    assert ratio<1
    return total,total+nxt/(1-ratio)

def F_pair(r): return f_pair(r*r)
def a_pair(r):
    if not r:return Q(0),Q(0)
    fl,fu=f_pair(r*r)
    dl,du=f_pair(r*r,1)
    return 2*r*dl/fu,2*r*du/fl

def om1(beta):
    flo,fhi=F_pair(3*beta)
    glo,ghi=F_pair(5*beta)
    alo,ahi=a_pair(3*beta)
    blo,bhi=a_pair(5*beta)
    lb2=beta*(blo-ahi)/2
    ub2=beta*(bhi-alo)/2
    bmin=(glo-fhi)/(glo+fhi)
    bmax=(ghi-flo)/(ghi+flo)
    midlo,midhi=F_pair(4*beta)
    denlo,denhi=sqrt_pair(flo*glo)[0],sqrt_pair(fhi*ghi)[1]
    Hlo,Hhi=midlo/denhi,midhi/denlo
    Alo,Ahi=2*midlo/(fhi+ghi),2*midhi/(flo+glo)
    assert ub2<Q(1,4)
    return {'beta':str(beta),
      'original_endpoint_half_moment_difference':interval(lb2,ub2),
      'half_Fisher_full_upper':out(sqrt_pair(ub2)[1],True),
      'sector_bias_b':interval(bmin,bmax),
      'normalized_full_affinity':interval(Hlo,Hhi),
      'common_full_affinity':interval(Alo,Ahi),
      'accept_half_length_less_than_one_half':True,
      'reject_bias_less_than_1_over_40000':bmin>Q(1,40000)}

# All interval sums below are integer/rational operations. Bounds on pi
# 333/106 < pi < 355/113 are independently checked via Machin arctan.
def atan_pair(x,n=30):
    assert 0<=x<1
    s=sum(((-1)**k*x**(2*k+1)/Q(2*k+1) for k in range(n)),Q(0))
    nxt=x**(2*n+1)/Q(2*n+1)
    return (s,s+nxt) if n%2==0 else (s-nxt,s)

def pi_check():
    al,au=atan_pair(Q(1,5)); bl,bu=atan_pair(Q(1,239))
    lo,hi=16*al-4*bu,16*au-4*bl
    assert Q(333,106)<lo<hi<Q(355,113)
    return lo,hi

PI_LO,PI_HI=pi_check()

def haar_cell(l,u):
    # 2/pi sqrt(1-w^2), normalized Haar trace-coordinate density.
    near=Q(0) if l<=0<=u else min(abs(l),abs(u))
    far=max(abs(l),abs(u))
    low=sqrt_pair(1-far*far)[0]
    high=sqrt_pair(1-near*near)[1]
    return 2*(u-l)*low/PI_HI,2*(u-l)*high/PI_LO

def square_interval(lo,hi):
    assert lo<=hi
    lower=Q(0) if lo<=0<=hi else min(lo*lo,hi*hi)
    return lower,max(lo*lo,hi*hi)

def om2_information(beta,c,ncells=512):
    # Original path c=5-2t, S_t=-2 beta u0. Positive fiber M0=f(q).
    # Center by its exact original-law mean, not an estimated regression.
    z1,z2=F_pair(beta); z3,z4=F_pair(c*beta)
    Zlo,Zhi=z1*z3,z2*z4
    a1,a2=a_pair(c*beta)
    meanlo,meanhi=-2*beta*a2,-2*beta*a1
    lower=Q(0); upper=Q(0)
    for j in range(ncells):
        l=Q(2*j,ncells)-1; u=Q(2*(j+1),ncells)-1
        ql=beta*beta*(c*c+1+2*c*l)
        qu=beta*beta*(c*c+1+2*c*u)
        fll,flu=f_pair(ql); ful,fuu=f_pair(qu)
        dll,dlu=f_pair(ql,1); dul,duu=f_pair(qu,1)
        # Strict positivity avoids division by sampled/zero fiber estimates.
        mlo=-4*beta*beta*(c+u)*duu/fll
        mhi=-4*beta*beta*(c+l)*dll/fuu
        dlow,dhigh=square_interval(mlo-meanhi,mhi-meanlo)
        hlow,hhigh=haar_cell(l,u)
        lower+=hlow*fll*dlow
        upper+=hhigh*fuu*dhigh
    ilo,ihi=lower/Zhi,upper/Zlo
    return {'beta':str(beta),'c':str(c),'cells':ncells,
            'I_Y_original_t_score':interval(ilo,ihi),
            'I_Y_X_score':interval(ilo/4,ihi/4)}

def om2_affinity(beta,ncells=512):
    z0l,z0u=F_pair(beta)
    zml,zmu=F_pair(3*beta); zpl,zpu=F_pair(5*beta)
    Zml,Zmu=z0l*zml,z0u*zmu
    Zpl,Zpu=z0l*zpl,z0u*zpu
    nlo=Q(0); nhi=Q(0)
    for j in range(ncells):
        l=Q(2*j,ncells)-1; u=Q(2*(j+1),ncells)-1
        vals=[]
        for c in (Q(3),Q(5)):
            lo=f_pair(beta*beta*(c*c+1+2*c*l))[0]
            hi=f_pair(beta*beta*(c*c+1+2*c*u))[1]
            vals.append((lo,hi))
        low=sqrt_pair(vals[0][0]*vals[1][0])[0]
        high=sqrt_pair(vals[0][1]*vals[1][1])[1]
        hl,hh=haar_cell(l,u)
        nlo+=hl*low; nhi+=hh*high
    Hlo=nlo/sqrt_pair(Zmu*Zpu)[1]
    Hhi=nhi/sqrt_pair(Zml*Zpl)[0]
    Alo=2*nlo/(Zmu+Zpu); Ahi=2*nhi/(Zml+Zpl)
    return {'beta':str(beta),'cells':ncells,
        'normalized_coarse_affinity':interval(max(Q(0),Hlo),min(Q(1),Hhi)),
        'common_coarse_affinity':interval(max(Q(0),Alo),min(Q(1),Ahi))}

def om3(m):
    K=2**(8*m); beta=Q(1,2**(3*m))
    # Strictly rational exact powers of the endpoint positive enclosures.
    lo0,hi0=F_pair(3*beta); lo1,hi1=F_pair(5*beta)
    # Avoid giant Fraction powers: certified exponential lower bound suffices.
    # log(Zplus/Zminus)>=2 beta^2/3, so b>=tanh(K beta^2/3).
    x=K*beta*beta/Q(3)
    # exp(2x) >= positive Taylor sum, sufficient for tanh lower bound.
    y=2*x
    e_lower=sum((y**k/Q(factorial(k)) for k in range(120)),Q(0))
    b_lower=(e_lower-1)/(e_lower+1)
    Lupper=Q(3,4)*Q(1,2**(2*m))
    assert Lupper<Q(1,2)
    return {'m':m,'copies':K,'beta':str(beta),
        'normalized_coarse_half_length_upper':out(Lupper,True),
        'common_sector_bias_lower':out(b_lower),
        'common_affinity_upper_from_prior':out(sqrt_pair(1-b_lower*b_lower)[1],True)}

def u1_control(beta,n=30):
    def f(q,d=0):
        term=Q(1,4**d*factorial(d)); tot=term
        for k in range(1,n+1):
            term*=q/Q(4*k*(k+d));tot+=term
        nxt=term*q/Q(4*(n+1)*(n+d+1))
        ratio=q/Q(4*(n+2)*(n+d+2))
        assert ratio<1
        return tot,tot+nxt/(1-ratio)
    def a(r):
        lo,hi=f(r*r);dl,du=f(r*r,1)
        return 2*r*dl/hi,2*r*du/lo
    fl,fu=f(9*beta*beta);gl,gu=f(25*beta*beta)
    al,au=a(3*beta);bl,bu=a(5*beta)
    return {'beta':str(beta),'group':'U1','b':interval((gl-fu)/(gl+fu),(gu-fl)/(gu+fl)),
       'endpoint_half_moment_difference':interval(beta*(bl-au)/2,beta*(bu-al)/2)}

def exp_pair(x,n=48):
    if x<0:
        lo,hi=exp_pair(-x,n)
        return 1/hi,1/lo
    term=Q(1); total=term
    for k in range(1,n+1):
        term*=x/Q(k); total+=term
    nxt=term*x/Q(n+1); ratio=x/Q(n+2)
    assert ratio<1
    return total,total+nxt/(1-ratio)

def grid_down(x):
    den=10**20
    return Q(x.numerator*den//x.denominator,den)

def grid_up(x):return -grid_down(-x)

def environment_cells(beta,c,ncells=1024):
    """Actual 11-face Wilson conditional: h(v)=exp(5 beta v0).
    All other links Dirichlet identity, two free parallel links share one face.
    """
    cells=[]; Zlo=Q(0);Zhi=Q(0);Nlo=Q(0);Nhi=Q(0)
    for j in range(ncells):
        l=Q(2*j,ncells)-1; u=Q(2*(j+1),ncells)-1
        ql=beta*beta*(c*c+1+2*c*l); qu=beta*beta*(c*c+1+2*c*u)
        flo=f_pair(ql)[0]; fhi=f_pair(qu)[1]
        dlo=f_pair(ql,1)[0]; dhi=f_pair(qu,1)[1]
        mlo=grid_down(-4*beta*beta*(c+u)*dhi/flo)
        mhi=grid_up(-4*beta*beta*(c+l)*dlo/fhi)
        hl,hu=haar_cell(l,u)
        slo=exp_pair(5*beta*l)[0];shi=exp_pair(5*beta*u)[1]
        wlo=grid_down(hl*slo*flo);whi=grid_up(hu*shi*fhi)
        assert mlo<=mhi<=0 and 0<=wlo<=whi
        Zlo+=wlo;Zhi+=whi;Nlo+=whi*mlo;Nhi+=wlo*mhi
        cells.append((wlo,whi,mlo,mhi))
    meanlo=Nlo/Zlo;meanhi=Nhi/Zhi # negative numerator ordering!
    assert meanlo<=meanhi
    g=grid_down((meanlo+meanhi)/2)
    rlo=Q(0);rhi=Q(0)
    for wl,wu,ml,mu in cells:
        a,b=square_interval(ml-g,mu-g);rlo+=wl*a;rhi+=wu*b
    mean_err=max((meanlo-g)**2,(meanhi-g)**2)
    ilo=max(Q(0),rlo/Zhi-mean_err);ihi=rhi/Zlo
    return {'Z':(Zlo,Zhi),'mean':(meanlo,meanhi),'I':(ilo,ihi),'center':g}

def om2_environment(beta,ncells=1024):
    results={c:environment_cells(beta,Q(c),ncells) for c in [3,4,5]}
    zmlo,zmhi=results[3]['Z'];zplo,zphi=results[5]['Z']
    bmin=(zplo-zmhi)/(zplo+zmhi);bmax=(zphi-zmlo)/(zphi+zmlo)
    exmlo,exmhi=(-results[3]['mean'][1]/2,-results[3]['mean'][0]/2)
    expl,expu=(-results[5]['mean'][1]/2,-results[5]['mean'][0]/2)
    l2lo=max(Q(0),(expl-exmhi)/2);l2hi=(expu-exmlo)/2
    assert l2hi<Q(1,4) and bmin>Q(1,40000)
    return {'beta':str(beta),'cells':ncells,'plaquettes':11,'boundary_source':'exp(5 beta v0), fixed in t',
      'half_endpoint_original_moment_difference':interval(l2lo,l2hi),
      'full_half_Fisher_upper':out(sqrt_pair(l2hi)[1],True),
      'sector_bias':interval(bmin,bmax),
      'path_samples':[{'c':c,'Z':interval(*results[c]['Z']),
          'EX':interval(-results[c]['mean'][1]/2,-results[c]['mean'][0]/2),
          'I_Y_original_t_score':interval(*results[c]['I']),
          'I_Y_X_score':interval(results[c]['I'][0]/4,results[c]['I'][1]/4)} for c in [3,4,5]]}

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--cycle',choices=['OM1','OM2','OM2-ENV','OM3','all'],default='all');p.add_argument('--cells',type=int,default=512);p.add_argument('--output');args=p.parse_args()
    data={'arithmetic':'exact Fraction + integer sqrt; decimal endpoints outward rounded','scope':'original six-face open star and 11-face Dirichlet two-link conditional; neither is a global magnetic twist'}
    if args.cycle in ['OM1','all']:
        data['OM1']=[om1(Q(1,2)),om1(Q(1))]
        data['U1_control']=[u1_control(Q(1,2)),u1_control(Q(1))]
    if args.cycle in ['OM2','all']:
        data['OM2_information']=[om2_information(b,Q(c),args.cells) for b in [Q(1,2),Q(1)] for c in [3,4,5]]
        data['OM2_affinity']=[om2_affinity(b,args.cells) for b in [Q(1,2),Q(1)]]
    if args.cycle in ['OM2-ENV','all']:data['OM2_environment']=[om2_environment(b,args.cells) for b in [Q(1,2),Q(1)]]
    if args.cycle in ['OM3','all']:data['OM3']=[om3(1),om3(2)]
    s=json.dumps(data,indent=2,ensure_ascii=False)+'\n'
    if args.output:Path(args.output).write_text(s)
    print(s)
