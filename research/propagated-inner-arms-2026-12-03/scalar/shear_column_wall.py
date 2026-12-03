"""Conditional Wilson column memory, field geometry and old signed-row replay."""

import json
from fractions import Fraction as F
from itertools import product
from math import comb

import numpy as np
from scipy.stats import t

from .column_elimination import column_colour, spatial_check
from .strong_layers import edges_of_face
from . import shear_propagated_inner as inner


def haar_upper(r):
    term = total = F(1)
    for n in range(1, 41):
        term *= r*r/(4*n*(n+1))
        total += term
    ratio = r*r/(4*41*42)
    assert ratio < 1
    return total + term*ratio/(1-ratio)


def outward(x, up, digits=9):
    scale = 10**digits
    n = -((-x.numerator*scale)//x.denominator) if up else (x.numerator*scale)//x.denominator
    return f"{n//scale}.{n%scale:0{digits}d}"


def column_bounds(beta):
    z=haar_upper(2*beta)
    q=(z-1)/(z+1)
    result=[]
    for s in (2,4,8,12,16,24,32):
        arm=q**(s//2)
        keep=(1-arm**2)**2
        result.append({"arm_lattice_steps":s,"one_arm_corr_upper":outward(arm,True),
                       "two_end_retained_lower":outward(keep,False),
                       "one_end_dirichlet_factor_lower":outward(1-arm,False)})
    return result


def emission(odds,mid,outer):
    # Two time bonds and arbitrary positive midpoint and end weights.
    K=[[odds,F(1)],[F(1),odds]]
    rows=[]
    for x in (0,1):
        w=[outer[y]*sum(K[x][i]*mid[i]*K[i][y] for i in (0,1)) for y in (0,1)]
        rows.append([v/sum(w) for v in w])
    return rows


def column_case(odds,p,mid,outer):
    left=emission(odds,mid,outer)
    right=emission(odds,tuple(reversed(outer)),tuple(reversed(mid)))
    probs={}
    for obs in product((0,1),repeat=2):
        w=[prior*left[x][obs[0]]*right[x][obs[1]] for x,prior in enumerate((1-p,p))]
        probs[obs]=(sum(w),w[1]/sum(w))
    v=sum(w*(m-p)**2 for w,m in probs.values())/(p*(1-p))
    arm=((odds-1)/(odds+1))**2
    upper=1-(1-arm**2)**2
    assert F(0)<=v<=upper and sum(w for w,_ in probs.values())==1
    return probs,v,upper


def exact_controls():
    cases=0
    for odds,p,a,b in product((F(2),F(3),F(5,2)),(F(1,7),F(1,2),F(5,6)),
                              (F(1),F(13,4)),(F(1,8),F(7))):
        p2=1-p
        first,r1,u1=column_case(odds,p,(a,1),(1,b))
        second,r2,u2=column_case(odds,p2,(1,b),(a,1))
        for coef in [(1,0,0),(0,1,0),(0,0,1),(1,-2,3)]:
            A,B,C=coef
            observed=sum(w*v*(A*(m-p)+B*(n-p2)+C*(m-p)*(n-p2))**2
                         for w,m in first.values() for v,n in second.values())
            s1,s2=p*(1-p),p2*(1-p2)
            assert observed==A*A*s1*r1+B*B*s2*r2+C*C*s1*s2*r1*r2
            assert observed<=A*A*s1*u1+B*B*s2*u2+C*C*s1*s2*u1*u2
            cases+=1
    # A positive soft prior that correlates separate columns. The majority
    # predictor beats the product-prior conditional variance lower bound.
    flip=F(1,4)
    wrong=sum(comb(9,j)*flip**j*(1-flip)**(9-j) for j in range(5,10))
    mse=4*(F(99,100)*wrong+F(1,200))
    assert mse<(1-F(1,4))**2
    geometric={}
    for L in (4,6,8):
        count=spatial_check(L)
        faces=[set(edges_of_face((0,0,0),(0,1),L)),
               set(edges_of_face((L-1,0,0),(0,1),L))]
        shared=faces[0]&faces[1]
        assert len(shared)==1
        colour=column_colour(*next(iter(shared)))
        assert all(column_colour(*edge)!=colour for edge in faces[0]^faces[1])
        geometric[str(L)]={"released":count,"retained_rectangle_edges":len(faces[0]^faces[1])}
    return {"exact_two_column_rows":cases,"soft_prior_mse_upper":str(mse),
            "inapplicable_product_lower":"9/16","four_colour_geometry":geometric}


def rejected_direction():
    original=inner.report()
    assert original["fresh_sha256"]==inner.digest(inner.FRAMES)
    saved=json.loads((inner.STAGE/"analysis.json").read_text())
    assert saved==original and F(9,10)**8>F(43,100)
    with np.load(inner.FRAMES,allow_pickle=False) as data:
        x=data["frames"].mean(axis=1)[:,1,:]
    w=np.array(inner.coefficients(),dtype=float)
    line=x[:,:4]@w[:4]
    cost=-(x[:,4:10]@w[4:10])
    crit=t.isf(.035/3,len(x)-1)
    heat=.43**27+.43**28
    def half(data,coef,cap):
        return (crit*data.std(ddof=1)/np.sqrt(len(data))+sum(abs(coef))*cap*heat
                +(1+sum(abs(coef)))*1e-11)
    llo,lhi=line.mean()-half(line,w[:4],1024),line.mean()+half(line,w[:4],1024)
    clo=cost.mean()-half(cost,w[4:10],256)
    assert clo>0 and llo<0<lhi
    return {"fresh_archive":original["fresh_sha256"],
            "original_primary":original["single_primary_working_interval"],
            "missing_square_additive_lower":2.54339e-5,"W3_extra_coefficient":"3/80",
            "separate_retrospective_scale_event":{"linear_interval":[llo,lhi],"cost_lower":clo,
                "only_possible_positive_scales":[llo/clo,lhi/clo],
                "max_unnormalized_score_upper":max(abs(llo),lhi)**2/(4*clo)}}


def report():
    return {"actual_Wilson_bounds":{str(beta):column_bounds(beta)
                                    for beta in (F("2.299188"),F("2.510363"))},
            "controls":exact_controls(),"independent_archive_replay":rejected_direction()}


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
