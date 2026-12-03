"""Conditional projection of the doubly differenced physical source. All finite laws are rational."""
from fractions import Fraction as R
from itertools import product
import json
I=range(3)
f=(1,-2,1)
odd=(-1,0,1)
delta=R(1,16)
slow=R(1,4)
def T(x,y,n):
    # n counts half time intervals. Spectral projections, independent of any matrix powering.
    return R(1,3)+R(odd[x]*odd[y],2)*R(1,2)**n+R(f[x]*f[y],6)*slow**n
def joint(n,r):
    for l,x,g in product(I,repeat=3):
        yield l,x,g,T(l,x,2*r)*T(x,g,n)/3
def xi(n,r,collapse):
    bins={}
    for l,x,g,q in joint(n,r):
        k=l,(abs(odd[g]) if collapse else g)
        w,z=bins.get(k,(0,0))
        bins[k]=(w+q,z+q*(f[x]-delta**r*f[l]))
    return sum(z*z/w for w,z in bins.values())
def pair(n,r,tau):
    # The left arm consists of X_{-2r}, L=X_{-r}, X_0. The right wave is integrated exactly.
    left=R(0);j=R(0);upper=R(0);one=R(0);den=R(0)
    for l in I:
        V=sum(T(l,x,2*r)*(f[x]-delta**r*f[l])**2 for x in I)
        B=0
        for x,y in product(I,repeat=2):
            a=f[x]-f[y];w=tau+R(a*a,2)
            prob=T(l,x,2*r)*T(l,y,2*r)
            g=sum(T(x,z,2*n)*(f[z]-delta**(2*r)*f[z]) for z in I)
            B+=prob*a*g
            den+=prob*w/3
            upper+=prob*(a*g)**2/(3*w)
            one+=prob*a*g/3
        assert B==delta**n*(1-delta**(2*r))*V
        left+=B*B/(3*(tau+V))
        j+=V**2/(3*(tau+V))
    assert j*delta**(2*n)*(1-delta**(2*r))**2==left
    actual=2*delta**n*(1-delta**(2*r))**2
    assert den==tau+2*(1-delta**(2*r)) and actual==one
    bound=2*delta**(2*n)*(1-delta**(2*r))**3
    assert actual**2/den<=left<=bound
    assert left<=upper<=4*delta**(2*n)*(1-delta**(2*r))**2
    return [actual**2/den/left,upper/left,den*upper/actual**2]
def negative():
    # Weight must be measurable at the common start or have an appropriate conditional contract.
    # iid redraw to Y=1 or 3. The illicit denominator uses the first branch only.
    outcomes=(R(1),R(3))
    mean=sum(outcomes)/2
    wrong=sum(u*v/(1+u*u) for u,v in product(outcomes,repeat=2))/4
    paid=mean**2/(1+sum(x*x for x in outcomes)/2)
    assert wrong>paid
    # A second example where using the first branch destroys the bound.
    v=(R(-2),R(1))
    wrong=sum(u*t/(1+u*u) for u,t in product(v,repeat=2))/4
    paid=(sum(v)/2)**2/(1+sum(x*x for x in v)/2)
    assert wrong<0<paid
    # In both cases a denominator frozen at the start is legal.
    good=sum(u*t/(1+x*x) for u,t,x in product(v,repeat=3))/8
    assert good>=paid
    return {'illegal':str(wrong),'target':str(paid),'common_start':str(good)}
def checks():
    cols=[];ncheck=0
    for x,y in product(I,repeat=2):
        assert T(x,y,2)==sum(T(x,g,1)*T(g,y,1) for g in I)
    for r in (1,2,4):
        ratios=[]
        for n in (1,3,7,11,21,41):
            actual=2*(1-delta**(2*r))**2*delta**n
            fine=xi(n,r,False);coarse=xi(n,r,True)
            assert fine>=coarse>=actual>0
            for tau in (R(1,4),R(1),R(3)):
                a,b,c=pair(n,r,tau)
                if tau==1:ratios.append(c)
                ncheck+=1
            if r==1:
                cols.append(dict(n=n,full=float(fine/actual),folded=float(coarse/actual),
                            folded_limit='579/578',pair_upper_over_signal_sq=str(ratios[-1])))
        assert len(set(ratios))==1
        assert abs(coarse/actual-(1+delta**(2*r)/(2*(1+delta**r)**2)))<R(1,10**27)
    return dict(models=ncheck,finite=cols,wrong_branch=negative())
if __name__=='__main__':print(json.dumps(checks(),indent=2))
