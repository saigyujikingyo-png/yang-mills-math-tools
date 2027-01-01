"""Tests of heat inequalities including multiplicity; not a fit of a gauge theory."""
from math import exp, log, log1p, ceil
from random import Random

def hf(states,t=1):
    terms=[(log(g)-t*e,t*e) for e,g in states]
    b=max(z for z,_ in terms)
    a=sum(exp(z-b) for z,_ in terms)
    f=b+log(a)
    return f,f+sum(exp(z-b)*e for z,e in terms)/a

rng=Random(550)
trials=0
for rep in range(100):
    levels=sorted([rng.random()*12 for _ in range(9)])+[0.0] if rep%4==0 else [rng.random()*12 for _ in range(9)]
    states=[(0,1)]+[(v,rng.randrange(1,200)) for v in sorted(levels)]
    F,S=hf(states)
    x=states[1][0]
    assert exp(-x)/2<=F+1e-12 and F<=S+1e-12
    for eps in (0.02,0.1,0.2,0.5,0.7,0.9):
        d=(1-eps)/3
        f,_=hf(states,eps)
        assert (1-eps)*S<=f-eps*F+1e-11
        assert log(S)<=log(1+1/d)+f-(1-eps-d)*x+1e-12
        trials+=1
for R in (5,20,40,100,200,500):
    _,soft=hf([(0,1),(1/R,1)])
    _,massive=hf([(0,1),(R,1)])
    _,crowded=hf([(0,1),(R,ceil(exp(R)))])
    assert abs(soft-log(2))<0.13/R**2
    assert abs(crowded-log(2)-R/2)<0.02
    assert exp(-R)*R*0.99 <= massive <= exp(-R)*(1+R)*1.01
# Two envelopes with unequal rates, limsup switches to the slower branch.
for R in (1,3,15,30):
    for m in (0.1,0.5,1.0):
        # Q=e^(-mR)/R^4 gives exact integrated derivative and lightest scale.
        q=lambda v:exp(-m*v)/v**4
        S=lambda v:exp(-m*v)*(1+m*v/4)
        h=1e-6
        assert abs((q(R-h)-q(R+h))*R**5/(8*h)/S(R)-1)<1e-7
    assert max(q(R),exp(-0.1*R)/R**4)==exp(-0.1*R)/R**4
print("entropy bounds",trials,"soft, massive and crowded checks 6 each; pressure identity 12")
