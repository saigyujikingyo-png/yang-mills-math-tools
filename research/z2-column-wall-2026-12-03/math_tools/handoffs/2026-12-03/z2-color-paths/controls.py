"""Exact positive/negative controls, using only the Python standard library."""
from fractions import Fraction as F
from itertools import product
import json


def controls():
    # Central colour A contains one of two binary coordinates in this fixture.
    states=list(product((-1,1), repeat=2))
    def mean(xs): return sum(xs,F(0))/len(xs)
    def h(x): return F(2*x[0]+x[1],3)
    def trial(x): return h(x)+F(x[0]-2*x[1],7)
    def ds(fun,x): return fun(x)-mean([fun((k,x[1])) for k in (-1,1)])
    true_b=mean([ds(h,x)**2 for x in states])
    assert true_b==F(4,9)
    bt=mean([ds(trial,x)**2 for x in states])
    error=mean([(trial(x)-h(x))**2 for x in states])
    raw=[]
    normbias=[]
    bad=[]
    for x,v in product(states,(-1,1)):
        y=(v,x[1])
        for n1,n2,m1,m2,am,ap in product((-1,1),repeat=6):
            d1=trial(x)+n1-trial(y)-m1
            d2=trial(x)+n2-trial(y)-m2
            raw.append(d1*d2/2)
            bad.append(d1*d1/2)
            normbias.append((trial(x)+n1-h(x)-am)*(trial(x)+n2-h(x)-ap))
    assert mean(raw)==bt and mean(bad)==bt+1 and mean(normbias)==error
    # Single-spin full two-sided bridge, via direct rational enumeration of the arms.
    def bridge(x):
        total=F(0)
        for l,r in product((-1,1),repeat=2):
            probs=[(1+l*c*x)*(1+r*c*x)/8 for c in (-1,1)]
            Z=sum(probs)
            total+=Z-(probs[1]-probs[0])**2/Z
        assert total==(1-x*x)/(1+x*x)
        return total
    atoms=[F(1,4),F(2,3)]
    T=[x**4 for x in atoms]
    w=[1-t for t in T]
    u=sum(wi*t*t for wi,t in zip(w,T))/sum(a*a for a in w)
    z=[t*t-u*wi for t,wi in zip(T,w)]
    assert sum(zi*wi for zi,wi in zip(z,w))==0
    N=sum(zi*zi for zi in z)
    br=sum(x*x*zi*zi*bridge(x) for x,zi in zip(atoms,z))
    assert 4*br/N>F(1,4) and N>0
    # Place both source spins outside the refreshed colour or give it these spins.
    # In either product chain the two independent ruler spins stay active.
    obs=[x*x*bridge(x) for x in (F(1,3),F(2,3))]
    assert min(obs)>0
    # Conditional product I2 per pair: normalized linear and product functions
    # have identical unit colour variances and different interaction.
    def i2(fn):
        return mean([(fn(a,b)-fn(c,b)-fn(a,d)+fn(c,d))**2
                     for a,b,c,d in product((-1,1),repeat=4)])/4
    assert i2(lambda a,b:a)==0 and i2(lambda a,b:a*b)==1
    # t=0 coefficient kept at one. For g=5, c=-2 the harmonic cost is 3.
    costs=[]
    for n in range(21):
        a=[F(1,2)**abs(k) for k in range(-n,n+1)]
        cost=5*sum(q*q for q in a)-4*sum(q*p for q,p in zip(a,a[1:]))
        assert cost==3+2*F(1,4)**n
        costs.append(cost)
    shifts=[(0,0,0),(0,1,1),(1,0,1),(1,1,0)]
    def colour(site,axis):
        matches=[]
        for k,sh in enumerate(shifts):
            x,y,z=[(v-d)%2 for v,d in zip(site,sh)]
            if ((axis==0 and (y,z)==(0,1)) or (axis==1 and (x,z)==(0,0))
                    or (axis==2 and (x,y)==(1,1))):
                matches.append(k)
        assert len(matches)==1
        return matches[0]
    faces=0
    for x in product(range(2),repeat=3):
        for a,b in ((0,1),(0,2),(1,2)):
            xa=list(x);xa[a]+=1
            xb=list(x);xb[b]+=1
            assert {colour(x,a),colour(x,b),colour(xa,b),colour(xb,a)}==set(range(4))
            faces+=1
    def logs(n):
        z=F(n-1,n+1)
        low=sum(2*z**(2*j+1)/(2*j+1) for j in range(100))
        return low,low+2*z**201/(201*(1-z*z))
    assert logs(10)[0]>F(230258,100000) and logs(4)[1]<F(138630,100000)
    floor={s:1+int((18*F("2.299188")*s**3+F("1.38630"))/F("2.30258")) for s in (4,6)}
    eigen=F(7,8); q=eigen**2
    spin_wall_fraction=2*(1-q)*eigen**2
    assert spin_wall_fraction==2*q*(1-q)>F(1,4)
    return dict(independent_fold_colour=str(bt),true_colour=str(true_b),
                raw_selfsquare=str(mean(bad)),true_inner_error=str(error),
                two_active_rulers=list(map(str,obs)),target_norm=str(N),
                invisible_scaled_fraction="0",visible_scaled_fraction=str(4*br/N),
                visible_decimal=float(4*br/N),same_variance_pair_I2=[0,1],
                column_time_costs_0_1_2_infinity=[str(q) for q in costs[:3]]+["3"],
                four_translate_face_types=faces,quarter_column_fraction_gt_10_to_minus=floor,
                Jensen_saturating_spin={"P":str(eigen),"q":str(q),"scaled":str(spin_wall_fraction)})


if __name__=="__main__":
    print(json.dumps(controls(),indent=2))
