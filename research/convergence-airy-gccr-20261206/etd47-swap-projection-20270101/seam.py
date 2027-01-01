"""SE1--5. Standard-library exact SU(2) coordinate reader + outward scalar intervals.
read(replica, (t,x,y,z), mu) -> 4 ints/Fractions, scalar-first unit quaternion.
mu=0 time. Positive oriented links. Quaternions i*j=k. Only touched links read.
No independence or equilibrium check. A single pair is not an ensemble bound.
"""
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from random import Random


def check(ok, label):
    if not ok:
        raise ValueError(label)


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def conj(q):
    return (q[0],-q[1],-q[2],-q[3])


def mul(q,r):
    a,b,c,d=q
    e,f,g,h=r
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def diff(a,b):
    return tuple(x-y for x,y in zip(a,b))


def shift(z,mu,step,shape):
    return z[:mu]+((z[mu]+step)%shape[mu],)+z[mu+1:]


def selected(x,y,z,mu):
    return ((y%2,z%2)==(0,0) if mu==1 else
            (x%2,z%2)==(0,1) if mu==2 else (x%2,y%2)==(1,1))


def exact_beta(beta):
    check(type(beta) in (int,F,str), "beta: exact integer, rational or decimal string")
    beta=F(beta)
    check(beta>=0,"negative beta")
    return beta


def constants(beta):
    b=exact_beta(beta)
    c=b*b/(2*((5+6*b)*(4+6*b)/2+F(11,18)*b*b))
    return {"per_pair":c, "per_site_even":3*c/4}


@lru_cache(maxsize=16384)
def log_f(q):
    """Enclose log F(sqrt(q)). Directed positive series, then correctly rounded ln."""
    check(q>=0,"square")
    ans=[]
    for up in (False,True):
        with localcontext() as c:
            c.prec=46
            c.rounding=ROUND_CEILING if up else ROUND_FLOOR
            x=D(q.numerator)/D(q.denominator)
            term=total=D(1)
            n=0
            while True:
                n+=1
                r=x/(4*n*(n+1))
                term*=r
                total+=term
                if r<=D('0.5') and term<=total*D('1e-42'):
                    # Future terms sum to at most the last included term.
                    if up:
                        total+=term
                    break
            val=total.ln()
            # Decimal ln rounds to nearest, irrespective of context rounding.
            ans.append(F(val.next_plus() if up else val.next_minus()) if total!=1 else F(0))
    return tuple(ans)


def exp_neg(x,up):
    check(x<=0,"nonpositive exponent")
    with localcontext() as c:
        c.prec=40
        c.rounding=ROUND_CEILING if up else ROUND_FLOOR
        e=(D(x.numerator)/D(x.denominator)).exp()
        return F(e.next_plus() if up else max(D(0),e.next_minus()))


def scores(lo,hi):
    check(lo<=hi,"interval order")
    near=F(0) if lo<=0<=hi else min(abs(lo),abs(hi))
    far=max(abs(lo),abs(hi))
    def sech(x,up):
        e=min(F(1),exp_neg(-x/2,up))
        return 2*e/(1+e*e)
    return {"log_Q_over_P":(lo,hi),
            "accept":(exp_neg(min(F(0),lo),False),min(F(1),exp_neg(min(F(0),hi),True))),
            "sech":(sech(far,False),sech(near,True))}


def pair(shape, time, beta, read):
    """Intervals for raw and both-neighbour marginal scores on this one pair."""
    shape=tuple(shape)
    check(len(shape)==4 and all(type(k) is int and k>=4 for k in shape),"four periods >=4")
    check(all(k%2==0 for k in shape[1:]),"even spatial periods required by mask")
    check(type(time) is int and 0<=time<shape[0],"time")
    beta=exact_beta(beta)

    @lru_cache(maxsize=65536)
    def link(rep,z,mu):
        q=tuple(read(rep,z,mu))
        check(len(q)==4 and all(type(a) in (int,F) for a in q) and dot(q,q)==1,
              "exact unit quaternions required")
        return q

    def cross(rep,z,mu,step,swapped):
        # The only changed staple for a link on either adjacent layer.
        z1=shift(z,0,step,shape)
        mid=link(rep^swapped,z1,mu)
        base=z if step==1 else z1
        a=link(rep,base,0)
        b=link(rep,shift(base,mu,1,shape),0)
        if step<0:
            a,b=conj(a),conj(b)
        return mul(mul(a,mid),conj(b))

    def staple(rep,z,mu,nu,step):
        z1=shift(z,nu,step,shape)
        a=z if step==1 else z1
        l=link(rep,a,nu)
        r=link(rep,shift(a,mu,1,shape),nu)
        if step<0:
            l,r=conj(l),conj(r)
        return mul(mul(l,link(rep,z1,mu)),conj(r))

    raw=lo=hi=F(0)
    integrated=0
    for xyz in product(*(range(k) for k in shape[1:])):
        for mu,step,rep in product((1,2,3),(-1,1),(0,1)):
            z=((time-step)%shape[0],)+xyz
            a=cross(rep,z,mu,step,0)
            b=cross(rep,z,mu,step,1)
            delta=beta*dot(link(rep,z,mu),diff(b,a))
            raw+=delta
            if not selected(*xyz,mu):
                lo+=delta
                hi+=delta
                continue
            integrated+=1
            rest=[staple(rep,z,mu,nu,h) for nu in range(4) if nu!=mu
                  for h in (-1,1) if (nu,h)!=(0,step)]
            def value(q):
                field=tuple(sum(col) for col in zip(q,*rest))
                return log_f(beta**2*dot(field,field))
            al,ah=value(a)
            bl,bh=value(b)
            lo+=bl-ah
            hi+=bh-al
    return dict(raw=scores(raw,raw),marginal=scores(lo,hi),integrated=integrated)



def from_numeric(shape,time,beta,read):
    """Enclose scores for links interpreted as the direction of the supplied
    numeric four-vector (converted to binary64). Does not cover uncertainty
    between the stored trajectory and the desired Gibbs ensemble.
    """
    from math import hypot, isfinite
    b=exact_beta(beta)
    errors={}
    def snap(k,z,mu):
        vals=tuple(map(float,read(k,z,mu)))
        norm=hypot(*vals)
        check(len(vals)==4 and isfinite(norm) and 0.5<=norm<=2,"finite near-unit links")
        # Stereographic chart on the hemisphere containing the input.
        p=max(range(4),key=lambda j:abs(vals[j]))
        den=norm+abs(vals[p])
        chart=[F(v/den) if j!=p else F(0) for j,v in enumerate(vals)]
        s=dot(chart,chart)
        q=[2*u/(1+s) for u in chart]
        q[p]=(1-s)/(1+s)*(1 if vals[p]>=0 else -1)
        a=tuple(map(F,vals))
        # ||q-a/|a||| <= ||q-a||_1 + |1-|a|^2|.
        errors[k,z,mu]=sum(map(abs,diff(q,a)))+abs(1-dot(a,a))
        return tuple(q)
    result=pair(shape,time,b,snap)
    radius=12*b*sum(errors.values(),F(0))
    for tag in ("raw","marginal"):
        lo,hi=result[tag]["log_Q_over_P"]
        result[tag]=scores(lo-radius,hi+radius)
    result["chart_error"]=radius
    return result



def test():
    shape=(4,4,4,4)
    sites=list(product(*(range(n) for n in shape)))
    for x in sites[:64]:
        for i,j in ((1,2),(1,3),(2,3)):
            edges=((x,i),(shift(x,i,1,shape),j),(shift(x,j,1,shape),i),(x,j))
            check(sum(selected(*z[1:],mu) for z,mu in edges)==1,"mask")
    b=F("2.299188")
    c=constants(b)["per_site_even"]
    check(F("0.011629")<c<F("0.011630"),"target price")
    check(exp_neg(-c*64,True)<F(476,1000) and
          exp_neg(-c*216,True)<F(82,1000),"small volumes")
    rng=Random(10371)
    group=[tuple(int(i==j)*s for j in range(4)) for i in range(4) for s in (-1,1)]
    group += [(F(3,5),F(4,5),0,0),(0,F(3,5),F(4,5),0)]
    data={(k,z,mu):rng.choice(group) for k,z,mu in product((0,1),sites,range(4))}
    def read(k,z,mu):
        return data[k,z,mu]
    def swapped(k,z,mu):
        return read(k^int(z[0]==0 and mu!=0),z,mu)
    def action(query):
        s=0
        for k,z,i,j in product((0,1),sites,range(4),range(4)):
            if i>=j:
                continue
            left=mul(query(k,z,i),query(k,shift(z,i,1,shape),j))
            right=mul(query(k,z,j),query(k,shift(z,j,1,shape),i))
            s+=dot(left,right)
        return b*s
    a=pair(shape,0,b,read)
    r=pair(shape,0,b,swapped)
    val=action(swapped)-action(read)
    check(a["raw"]["log_Q_over_P"]==(val,val) and val!=0,"full action")
    check(a["integrated"]==192,"two layers and replicas")
    lo,hi=a["marginal"]["log_Q_over_P"]
    check(hi-lo<F(1,10**35) and r["marginal"]["log_Q_over_P"]==(-hi,-lo),
          "integrated involution")
    def change(k,z,mu):
        if z[0] in (1,3) and mu and selected(*z[1:],mu):
            return group[0]
        return read(k,z,mu)
    alt=pair(shape,0,b,change)
    check(alt["marginal"]==a["marginal"] and alt["raw"]!=a["raw"],"discarded input")
    check(pair(shape,0,0,read)["marginal"]["log_Q_over_P"]==(0,0),"Haar")
    numeric=from_numeric(shape,0,b,read)
    check(0<numeric["chart_error"]<F(1,10**9),"chart budget")
    for label in ("raw","marginal"):
        u,v=numeric[label]["log_Q_over_P"]
        i,j=a[label]["log_Q_over_P"]
        check(u<=i<=j<=v,"numeric fixture enclosure")
    print("SE PASS | 192 faces, 192 eliminated links, full action, reverse and hidden changes")
    print("beta=2.299188: 0.011629 < exponent/site < 0.011630; raw upper < 0.476, 0.082")


if __name__=="__main__":
    test()
