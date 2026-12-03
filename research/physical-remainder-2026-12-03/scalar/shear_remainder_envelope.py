"""Sharp scalar moment bounds for the same-wave kinetic loss and its two-step payment."""
from fractions import Fraction as Q
from math import isqrt
import json

ZERO=Q(0)
ONE=Q(1)


def mul(a,b):
    v=[x*y for x in a for y in b]
    return min(v),max(v)


def root_bracket(x,d,bits=88):
    assert 0<=x<=1 and d>=1
    if d==1 or x==0 or x==1:
        return x,x
    n=1<<bits
    t=(x.numerator<<(d*bits))//x.denominator
    if d==2:
        l=isqrt(t)
    else:
        l,h=0,n
        while h-l>1:
            m=(l+h)//2
            if m**d<=t:l=m
            else:h=m
    lo,hi=Q(l,n),Q(l+1,n)
    assert lo**d<=x<hi**d
    return lo,hi


def log_bounds(x,bits=88):
    assert 0<x<=1
    k=0
    while x<Q(1,2):
        k+=1
        x*=2
    def series(t):
        v=(1-t)/(1+t)
        assert 0<=v<=Q(1,3)
        total=ZERO
        power=v
        j=1
        while True:
            total+=2*power/j
            power*=v*v
            j+=2
            tail=2*power/(j*(1-v*v))
            if tail<Q(1,1<<bits):
                return total,total+tail
    a,b=series(x)
    c,d=series(Q(1,2))
    return -b-k*d,-a-k*c


def h_bounds(span,d,bits=88):
    """d=None is the fixed-h limit. Independent interval products, not sampled values."""
    l,r=span
    assert 0<=l<=r<=1
    if r==0:
        return ZERO,ZERO
    if d is not None:
        lo=root_bracket(l,d,bits)[0]
        hi=root_bracket(r,d,bits)[1]
        return 2*d*l*(1-hi),2*d*r*(1-lo)
    if l==0:
        # -y log y <= 2 sqrt(y)/e
        return ZERO,2*root_bracket(r,2,bits)[1]
    return -2*l*log_bounds(r,bits)[1],-2*r*log_bounds(l,bits)[0]


def gauss(m,s,t,b):
    v=s-m*m
    assert v>0
    total=(t-m*s)/v
    constant=total*m-s
    disc=total*total-4*constant
    assert 0<disc<=b*b and 0<=total<=2*b and constant>=0
    assert b*b-total*b+constant>=0 and m*m-total*m+constant<0
    bits=88
    while True:
        dl,du=root_bracket(disc,2,bits)
        if dl>0 and du-dl<dl/(1<<65):
            break
        bits*=2
    x=(max(ZERO,(total-du)/2),min(b,(total-dl)/2))
    y=(max(ZERO,(total+dl)/2),min(b,(total+du)/2))
    left=(max(ZERO,(y[0]-m)/du),min(ONE,(y[1]-m)/dl))
    return [(x,left),(y,(1-left[1],1-left[0]))]


def quadrature(C,d,b=ONE):
    """Given exact C0..C3, bound the remainder and possible 2d D. All endpoints are rational."""
    C=list(map(Q,C))
    b=Q(b)
    assert len(C)==4 and C[0]>0 and 0<b<=1 and (d is None or (isinstance(d,int) and d>=1))
    norm=C[0]
    m,s,t=(a/norm for a in C[1:])
    assert 0<=m<=b and m*m<=s<=b*m and 0<=t<=b*s
    assert m*t>=s*s and (b-m)*(b*s-t)>=(b*m-s)**2
    if s==m*m:
        assert t==m**3
        G=L=[((m,m),(ONE,ONE))]
    elif s==b*m:
        assert t==b*s
        G=L=[((ZERO,ZERO),(1-m/b,1-m/b)),((b,b),(m/b,m/b))]
    else:
        u=(b*s-t)/(b*m-s)
        assert 0<u<b
        mid=(b*m-s)/(u*(b-u))
        right=(s-u*m)/(b*(b-u))
        weights=(1-mid-right,mid,right)
        assert min(weights)>=0
        nodes=(ZERO,u,b)
        assert all(sum(a*x**k for a,x in zip(weights,nodes))==z for k,z in enumerate((ONE,m,s,t)))
        L=[((x,x),(a,a)) for x,a in zip(nodes,weights)]
        G=gauss(m,s,t,b)
    def payment(rule):
        values=[mul(p,h_bounds(x,d)) for x,p in rule]
        return tuple(norm*sum(v[k] for v in values) for k in (0,1))
    hi=payment(G)
    lo=payment(L)
    loss=norm-C[2]
    assert lo[0]<=hi[1] and hi[0]<=loss
    if d==1:
        q=2*(C[1]-C[2])
        assert lo[0]<=q<=lo[1] and hi[0]<=q<=hi[1]
        hi=lo=(q,q)
    rlow=max(ZERO,loss-hi[1])
    rupp=min(loss,loss-lo[0])
    tau=ZERO if d is None else Q(1,d)
    truncated=tau*(norm-2*C[1]+C[2])+(1-tau*tau)*(norm-3*C[1]+3*C[2]-C[3])/3
    assert truncated<=rupp
    return {"time_lower":max(rlow,truncated),"time_upper":rupp,"old_four":truncated,
            "two_d_D_upper":min(loss,hi[1]),"two_step_budget_lower":lo[0],"loss":loss}


def hermite_row(t,d,B=ONE):
    """Exact scalar witness: a=t^d, b=B^d. Applied to C0,C1,2d D in that order."""
    t,B=Q(t),Q(B)
    assert 0<t<B<=1 and isinstance(d,int) and d>=1
    a,b=t**d,B**d
    H=2*d*a*(1-t)
    Hb=2*d*b*(1-B)
    derivative=2*(d-(d+1)*t)
    cost=(H+derivative*(b-a)-Hb)/(b-a)**2
    assert cost>0
    return (1+a*a-(H-a*derivative)/cost, -2*a-derivative/cost, 1/cost)


def exact_threshold(m,kappa,d,b=ONE):
    """Infimum sufficient normalized 2dD input on the nontrivial branch."""
    m,kappa,b=map(Q,(m,kappa,b))
    assert 0<=m<=b<=1 and 0<kappa<1
    if b*m<=1-kappa:
        return "already",ZERO,ZERO
    if m*m>1-kappa:
        return "impossible",None,None
    assert m<b
    a=(b*m-1+kappa)/(b-m)
    assert 0<a<=m
    wa=(b-m)/(b-a)
    H=h_bounds((a,a),d)
    Hb=h_bounds((b,b),d)
    return "threshold",*(wa*H[j]+(1-wa)*Hb[j] for j in (0,1))


def verify():
    cases=0
    examples=[]
    for d in (1,2,3,4,8,32,None):
        for spectrum in ([(Q(1),Q(0))],[(Q(1),Q(1))],[(Q(1,3),Q(0)),(Q(2,3),Q(1))],
                         [(Q(1,4),Q(1,5)),(Q(3,4),Q(4,5))],
                         [(Q(1,8),Q(0)),(Q(3,4),Q(3,5)),(Q(1,8),Q(1))],
                         [(Q(1,4),Q(1,20)),(Q(1,2),Q(1,2)),(Q(1,4),Q(9,10))]):
            C=[sum(p*y**i for p,y in spectrum) for i in range(4)]
            bounds=quadrature(C,d)
            H=[sum(p*h_bounds((y,y),d)[j] for p,y in spectrum) for j in (0,1)]
            assert bounds["time_lower"]<=1-C[2]-H[0]
            assert bounds["time_upper"]>=1-C[2]-H[1]
            if len(spectrum)==2:
                assert 1-C[2]-H[0]-bounds["time_lower"]<Q(1,10**18)
            if spectrum[0][1]==0 and spectrum[-1][1]==1:
                assert bounds["time_upper"]-(1-C[2]-H[1])<Q(1,10**18)
            if d is not None:
                for t in (Q(1,5),Q(1,2),Q(4,5)):
                    coeff=hermite_row(t,d)
                    assert coeff[0]+coeff[1]*C[1]+coeff[2]*H[0]<=1-C[2]
            cases+=1
        examples.append({"d":str(d) if d else "limit",
                         "three_atoms":{k:float(v) for k,v in bounds.items()},
                         "m_4_over_5_threshold_ceiling":float(exact_threshold(Q(4,5),Q(1,4),d)[2])})
    sharp=0
    for d in (1,2,3,5,12):
        for t in (Q(1,4),Q(1,2),Q(3,4)):
            for B in (Q(9,10),ONE):
                c=hermite_row(t,d,B)
                a,b=t**d,B**d
                for p in (Q(1,10),Q(1,2),Q(9,10)):
                    m=p*a+(1-p)*b
                    ell=2*d*(p*a*(1-t)+(1-p)*b*(1-B))
                    loss=1-p*a*a-(1-p)*b*b
                    assert c[0]+c[1]*m+c[2]*ell==loss
                    branch,lo,hi=exact_threshold(m,loss,d,b)
                    assert branch=="threshold" and lo<=ell<=hi
                    sharp+=1
    assert hermite_row(Q(1,3),1)==(1,-1,Q(1,2))
    assert exact_threshold(Q(7,10),Q(1,4),2)[0]=="already"
    assert exact_threshold(Q(9,10),Q(1,4),2)[0]=="impossible"
    return {"quadrature_tests":cases,"exact_saturations":sharp,
            "spectrum_for_examples":"1/4 at 1/20, 1/2 at 1/2, 1/4 at 9/10","examples":examples}


if __name__=="__main__":
    print(json.dumps(verify(),indent=2))
