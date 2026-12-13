"""Exact polynomial and scalar checks for the two-head criterion in TWO.md."""
from fractions import Fraction as Q
from math import factorial
from exterior import constants, bits

# Each monomial is indexed by the exponents of v,w.
def cons(c):
    return {(0,0): Q(c)} if c else {}

def add(*ps):
    out={}
    for p in ps:
        for i,v in p.items():
            out[i]=out.get(i,Q())+v
    return {i:v for i,v in out.items() if v}

def mul(*ps):
    ans=cons(1)
    for p in ps:
        out={}
        for (i,j),v in ans.items():
            for (k,l),w in p.items():
                n=(i+k,j+l)
                out[n]=out.get(n,Q())+v*w
        ans=out
    return {i:v for i,v in ans.items() if v}

def scale(c,p):return mul(cons(c),p)
def diff(p,q):return add(p,scale(-1,q))
def power(p,k):return mul(*([p]*k))
def P(a,b,n):
    ps=[cons(2),a]
    for _ in range(2,n+1):
        ps.append(diff(mul(a,ps[-1]),mul(b,ps[-2])))
    return ps[n]

def poly():
    v,w={(1,0):Q(1)},{(0,1):Q(1)}
    R=lambda i:add(cons(1),power(v,i))
    s=lambda j:scale(Q(1,2),diff(power(R(j),2),P(R(2),add(power(v,2),w),j)))
    D=lambda j:diff(P(R(3),s(3),j),P(R(j),s(j),3))
    L=diff(D(5),scale(Q(5,4),mul(R(1),R(2),D(4))))
    sq=mul(power(diff(cons(1),v),2),power(w,2))
    assert L==scale(Q(15,8),mul(R(1),power(R(2),2),sq))
    c=mul(power(v,3),power(diff(cons(1),v),2))
    assert D(4)==scale(Q(3,2),mul(w,diff(mul(add(R(4),scale(6,power(v,2))),w),scale(4,c))))
    q=diff(add(R(4),scale(4,power(v,2))),add(v,power(v,3)))
    assert D(5)==scale(Q(15,4),mul(R(1),R(2),w,diff(mul(q,w),scale(2,c))))
    dx,dy=0,0
    for n in range(1,6):
        p=P(v,w,n)
        dx=max(dx,sum(abs(q)*i*3**(i-1)*5**j for (i,j),q in p.items() if i))
        dy=max(dy,sum(abs(q)*j*3**i*5**(j-1) for (i,j),q in p.items() if j))
    assert max(dx,dy)<2**11
    print("double-trace polynomial identities",3,"derivative majorants",dx,dy)

def bounds():
    D,B,C=constants(2,True)
    assert D==9 and bits(2,True)==103028625
    s=Q(15,16)
    assert (2*s-1)/(10*s-1)==Q(7,67)
    assert 3072*7 >= (278+42)*67
    assert Q(129,64)<sum(Q(3,4)**i/factorial(i) for i in range(5))
    assert Q(9,4)**9*2<2**12 and 5*Q(9,4)**3<=2**6
    assert Q(36+2**8+6*2**11,2)<2**14
    assert 2*(2**8+2**11*(6+2**14))<2**27
    assert 6*2**27*8<15*2**29
    assert 2**(3*11)>2**30 and 2**(6*(6+40))<2**278
    r=1/(1-s**2)
    assert 2*(1+r+r**2)*100/(3*s*s*99)<64
    assert 2*C*17**312<=6*24**309*8**3
    assert Q(832**3,2**34)<Q(7,136)
    assert Q(69,100*1872)>Q(3685,10**7)
    print("one cube, third exterior probability divided by 6:",bits(2,True),"-> 3072 bits")

def wide():
    s=Q(15,16)
    rows=[(150,50,95,1300,29),(300,49,97,32,59),(500,45,98,8,99),
          (1000,40,99,3,199),(1450,Q(75,2),99,2,289),(3600,35,99,Q(4,3),719)]
    for m,t,x0,y,l in rows:
        p,x,b=Q(t,100),Q(x0,100),1/Q(y)
        assert (1-x)*(4*Q(m,7)-1)>=4+1/p-2
        assert 0<=1/p-1-x<1
        assert all(p*(1+u+b)**2>1+u*u+b*b for u in [x,1])
        assert s*(m-1)/(5*s-Q(1,m))>=l
        assert (s-Q(1,m))/(1-Q(1,m)) > (1-Q(1,m))/(5*s-Q(1,m))
        assert b**(l-1)*2**287<=1 and b**m<Q(1,64)
    assert Q(20,7)<sum(Q(5,4)**i/factorial(i) for i in range(4))
    assert Q(69,20800)>Q(331,100000)
    print("two-circle sufficient lengths",len(rows))

def run():
    poly()
    bounds()
    wide()

if __name__=="__main__":run()
