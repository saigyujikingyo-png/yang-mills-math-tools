"""One-sided threshold audit, four-step multiplicity reserve, and the original r0 event."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from math import prod
import json
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'math_tools/handoffs/2026-12-03/masked-r0-response'


def read(name):
    return json.loads((SRC/(name+'.json')).read_text(),parse_float=Q)


def down(q):
    return Q((q*10**12).__floor__(),10**12)


def bounds(beta,record,orig):
    low,high=record['baseline_q']
    lam=record['uniform_extra_lower']
    M=Q(19,1000)*(16-Q(1,64))
    # Rational outward exp(2 beta), independent of the upstream tanh helper.
    x=2*Q(beta)
    s=t=Q(1)
    for j in range(1,78):
        t*=x/j
        s+=t
    e=s+t*x/78/(1-x/79)
    tau=(e-1)/(e+1)
    assert 0<lam<M<low<high<tau<1
    check={}
    extra=Q(0)
    for i in range(1,9):
        u2=tau*tau*high**(2*i-2)
        a=1-u2
        extra=(low-M+(M-lam)*a)*extra+low**(i-1)*lam*a
        k=str(2*i)
        if k in orig:
            coefficient=down(1-high**i+down(extra))
            assert coefficient==orig[k]['total_lower']
            check[k]=float(coefficient)
    l1=1-tau**2
    l2=1-tau**2*high**2
    # Lower bound on 1-u_i^k for k>=2, minus the retained base l_i.
    # We use l_i as the declared retention coefficient, also in the differences.
    h1=l1*(1-l1)
    h2=l2*(1-l2)
    two=1-high+lam*l1
    gain2=(low-M)*(1-high)+lam*h1
    four=1-high**2+(low-lam*l2)*lam*l1+low*lam*l2
    loss=M*M*(1-l2)
    direct=(low-M)**2*(1-high**2)
    reserve=direct-loss+(low-lam*l2)*lam*h1+lam*(low-M)*h2
    assert four>orig['4']['total_lower'] and 0<reserve<1-four and 0<gain2<1-two
    # Both directions of the four-link experiment. The common worst parameter
    # may be the certified HIGH value throughout the channel comparison.
    r=high**4
    assert 0<r<Q(1,2)
    c=(1-r)/(1+r)
    h=1-c
    K=c*r
    cap=1-(1-M/low)**2
    delta=c*h-2*c*K*cap-K*K*cap**2
    assert delta>c*r*r>0
    # u = high^2 >= true q^2. In particular the measured fractional
    # improvement relative to u is >= the one relative to true q^2.
    inc=(low-lam*l2)*lam*l1+low*lam*l2
    net=reserve-direct
    assert net<0
    bridge=c+2*K*inc/high**2
    multi=delta+2*K*net/low**2
    assert 0<multi<1-bridge and bridge>c
    inherited=c+2*K*(orig['4']['total_lower']-1+low**2)/high**2
    assert c<inherited<bridge
    return dict(recovered=check,lambda_lower=float(lam),cap=float(M),
                retention=list(map(float,(l1,l2))),
                two=float(down(two)),two_order_bonus=float(down(gain2)),
                four=float(down(four)),four_order_bonus=float(down(reserve)),
                four_increment_over_original=float(down(four-orig['4']['total_lower'])),
                multiplicity_floor=float(down(direct)),conditional_leak_ceiling=float(-down(-loss)),
                bridge_from_1b=float(down(inherited)),bridge=float(down(bridge)),
                bridge_order_bonus=float(down(multi)),bridge_comparison_floor=float(down(c)),
                bridge_merge_reserve=float(down(delta)))


def tensor_stress():
    # The endpoint separates each coordinate into a visible part and a residual.
    # These are diagonal test spectra of the tensor factors, not resampled fields.
    count=0
    M=Q(19,1000)*(16-Q(1,64))
    for q in (Q(3,4),Q(4,5)):
        for z in (Q(1,10),Q(3,5),Q(9,10)):
            for k in range(1,5):
                for tags in product(range(4),repeat=k):
                    c=[M*((t&1)+1)/2 for t in tags]
                    g=[M*((t>>1)+1)/2 for t in tags]
                    visible=[z*Q(t+1,4) for t in tags]
                    mx,my=max(c),max(g)
                    gross=q**2-prod((q-a)*(q-b) for a,b in zip(c,g))
                    base=q*mx+(q-mx)*my
                    assert gross>=base+(q-M)**2*(1-q**(2*(k-1)))
                    retained=post=Q(0)
                    for mask in range(1,1<<k):
                        J=[i for i in range(k) if mask>>i&1]
                        mass=prod((1-v if mask>>i&1 else v) for i,v in enumerate(visible))
                        retained+=mass
                        post+=mass*(q-max(c[i] for i in J))*max(g[i] for i in J)
                    assert retained>=1-z**k
                    assert post<=(q-mx)*my+M**2*z*int(k>=2)
                    count+=1
    # A two-column example where forgetting the old maximizing edge raises the integrand.
    a=b=Q(1,4)
    q=Q(3,4)
    assert q*b>(q-a)*b
    return count


def old_event(data):
    source=read('results')
    ranks=read('r1-results')
    assert sum(source['risks_per_box'].values())==Q(7,100)
    out={}
    for side,d in source['boxes'].items():
        b=d['old_Bwall_lower']
        score=min(Q(0),d['score']['upper'])
        old=d['dirichlet_by_steps']['4']
        lower=old['old_wall_base']+score**2/d['inverse_cost_both']['upper']
        assert abs(lower-old['joint_lower'])<Q(1,10**17)
        rhs=Q(str(data['2.299188']['four']))*b
        assert 0<rhs<lower and ranks['boxes'][side]['Bx_lower']==0
        out[side]=dict(old_r0_working=float(lower),r0_threshold_only=float(rhs),r1_from_held_word=0,
                       comparator='maximum, not sum',risk_per_box=.070)
    return out


if __name__=='__main__':
    certified=subprocess.check_output([sys.executable,'-B',str(SRC/'pin_bounds.py'),'certify'])
    assert json.loads(certified,parse_float=Q)==read('pin-certificate')
    source=read('one-sided-results')['couplings']
    table={b:bounds(b,r,source[b]['wall_by_microsteps']) for b,r in read('pin-certificate').items()}
    print(json.dumps(dict(coefficients=table,checks=tensor_stress(),r0=old_event(table)),indent=2))
