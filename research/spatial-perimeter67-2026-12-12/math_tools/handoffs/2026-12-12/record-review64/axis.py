"""Independent integer bounds for the four-axis comparison and uniform tail."""
from math import exp, expm1, log, log1p
from fractions import Fraction as F
from fixed import S, Box as I

EPS = I(0,".000001")
FLOOR = I("6.732")
MID = I("6.733")


def ell(x):
    return (1+(-x).exp()).log()


def prob(x):
    return (1+x.exp()).inv()


def entropy(x):
    return ell(x)+x*prob(x)


def h(u,x):
    return ell(u*x)-u*ell(x)


def initial(p,c,u):
    p = I(p)
    root = (2*p-1).sqrt()
    y = 2*((1+root)/(1-root)).log()
    if c:
        r=I(c)/(1-I(c))
        b=2*u
        assert b.a>S and b.b<2*S and ((b-1)*r**(b-2)-(1+r)).a>0
        y=I.raw(min(y.a,(-2*r.log()).a))
    return y.point_lo()


def bound_forever(n,y,aspect=I(".6")):
    assert n>=100
    plus=(aspect-I(1)/(2*n)).inv()
    minus=(aspect+I(1)/(2*n)).inv()
    x=y/plus-I(8)/n
    assert x.a>3*S and minus.low()>F("1.6") and plus.high()<F("1.8")
    r=(-x).exp()
    K=(1+r)*((1+r**minus)*(1+r).log()/r+x*r**(minus-1))/(1-r**(minus-1))
    assert 3*K.b<8*S
    y0=y-3*plus*K*I(F(n+1,n))
    assert y0.a>0
    return y0


def solve_increasing(f,a,b):
    # All uses below are proposals and are independently verified.
    assert f(b)>0 and f(a)<0
    for _ in range(46):
        u=(a+b)/2
        if f(u)>0:
            b=u
        else:
            a=u
    return (a+b)/2


def witness(E,C,r,r0,pad):
    E,C=E.point_lo(),C.point_hi()
    assert E.a>0 and C.a>0 and 0<r0.a<=r0.b<r.a<=r.b<S
    def score(t):
        d=1/(1+exp(t))
        y=expm1(float(C))-expm1(float(r0)*log1p(-d))
        return (1-float(r0))*log(float(E))-(1-float(r))*log(y)-(float(r)-float(r0))*log(d)
    t=I(format(solve_increasing(score,0.,60.)+pad,".12f"))
    d=prob(t)
    diff=C.exp()-(1-d)**r0
    slack=(1-r0)*E.log()-(1-r)*diff.log()-(r-r0)*d.log()
    assert slack.a>0 and t.a>0
    return t,slack.low()


def ny(L,L0):
    if 3*L<5*L0:
        return (142*L+125)//250
    return (6*L+5)//10


def run(L0,N,p,c):
    assert L0%2==0 and (not c or L0%4==0) and 3*N>=5*L0
    L=L0
    y=initial(p,c,I(F(ny(L,L0),L)))
    costs=[]
    saved={}
    paid=0
    step_slack=holder_slack=F(1)
    for L in range(L0,N):
        n=ny(L,L0)
        assert n < L and n<=ny(L+1,L0)<=L
        saved[L]=(n,y,len(costs))
        r=I(F((186*L+200)//400,L))
        u=I(F(n,L))
        g=I(F(L+1,L))
        sz=L**4
        for j in range(4):
            assert sz==L**(4-j)*(L+1)**j
            cost=entropy(y)/((L+1)*sz)
            if j<3:
                target=g*ell(u*y)-u*ell(g*y)
                if n in saved:
                    old,yold,start=saved[n]
                    r0=I(F(old,L))
                    if r0.b<r.a and r.b<u.a:
                        # Sum the entropy costs directly, including the fourth
                        # stretch for each completed cube.
                        delta=I.raw(0,n**4*sum(costs[start:])).point_hi()
                        yp=y+I(".11")/L
                        A=I(F(L**(2-j)*(L+1)**j,n*n))
                        cap=A*(h(I(F(old,n)),yold)+delta*I(F(old,n)))-r0*h(u,yp)
                        lo=(u*ell(r*yp)-r*ell(u*yp)).exp()-1
                        t,s=witness(lo,cap,r,r0,1.1e-6)
                        holder_slack=min(holder_slack,s)
                        paid+=1
                        # Equivalent formulation of (8) as a maximum.
                        t1=target+h(g,t)
                        t2=g*ell(u*yp)-u*ell(g*yp)
                        target=I.raw(max(t1.b,t2.b))
                a,b=float(target),float(u)
                def proposal(z):
                    return a-log1p(exp(-b*z))+b*log1p(exp(-z))
                nxt=I(format(solve_increasing(proposal,.01,24)-1.25e-10,".12f"))
                margin=h(u,nxt)-target
                assert nxt.a>0 and margin.a>0
                step_slack=min(step_slack,margin.low())
                y=nxt
            else:
                y=(g*y).point_lo()
            sz=(sz//L)*(L+1)
            costs.append(cost.b)
    out=bound_forever(N,y)*L0/N
    print("axis",L0,N,"paid",paid,"Y_N",float(y),"mass",float(out.low()),
          "slacks",float(holder_slack),float(step_slack))
    return out.low(),paid


def uniform_cell(late,y0,y1):
    d=I(F(y0,100000),F(y1,100000))
    g=1+EPS
    y=I.raw(d.a-9*EPS.b,d.b)
    assert y.a>FLOOR.b
    u=I(".6" if late else ".568")+I(-1,1)*EPS/2
    ycost=I(0)
    sslack=F(1)
    if late:
        ert=I(-1,1)*EPS/2
        r=I(".465")+ert
        u0=I(".6")+ert/u
        r0=u*u0
        A=I.raw(S,(g*g).b)/(u*u)
        assert r.b<u.a and r0.b<r.a
        # Use a grouped expression for the old entropy contribution.
        yp=y+I(".11")*EPS
        cap=A*h(u0,FLOOR)+u0*(A-u*u)*entropy(FLOOR)-r0*h(u,yp)
        E=(u*ell(r*yp)-r*ell(u*yp)).exp()-1
        t,sslack=witness(E,cap,r,r0,.001)
        gain=min((ell(t)+t*prob(g*t)).a,(I(".11")*u*(prob(u*yp)-prob(y))).a)
        ycost=I.raw(gain)
        desired=(I(".002")+I("1.25")*(d-MID))*g**F(1,4)
    else:
        desired=I("1.6")*(d-I("6.805"))
    shift=(ell(u*y)+u*y*prob(y)-ycost)/(u*(prob(u*y)-prob(y)))
    assert shift.a>0 and shift.b<3*S
    slack=d-3*g*shift-desired
    assert slack.a>0,(y0,slack)
    return slack.low(),sslack,ycost.low()


def uniform():
    initial_y=initial(".93672",".03271",I(".568")+I(-1,1)*EPS/2)
    length=I(F(5,3))+EPS
    assert initial_y.a>(I("6.805")-I(".0314")).b
    assert (I("6.805")-I(".0314")*length**F(8,5)).a>MID.b
    assert (MID+I(".0016")*(I(43)**F(5,4)-1)).a>I("6.9").b
    for late,end in ((False,677400),(True,690000)):
        vals=[uniform_cell(late,j,j+4) for j in range(673300,end,4)]
        v,s,p=map(min,zip(*vals))
        print("uniform",len(vals),"slack",float(v),"Holder",float(s),"payment",float(p))
        assert v>F(".00105" if late else ".00165") and s>F(".0000869")
    z=bound_forever(10**6,I("6.9"))/(43*length)
    assert z.low()>F(".00130") and 43*length.b<72*S
    print("uniform mass",float(z.low()))


def verify():
    examples=[(4,140,".94345",None,".03786",399),(6,208,".94012",None,".02112",594),
              (8,240,".93795",".03205",".02019",678),(12,512,".93724",".03243",".01082",1476)]
    for L,N,p,c,m,q in examples:
        a,b=run(L,N,p,c)
        assert a>F(m) and b==q
    uniform()


if __name__=="__main__":
    verify()
