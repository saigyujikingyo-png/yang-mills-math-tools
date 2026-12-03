"""Independent exact endpoint kernels, signed costs, nested thresholds and coverage."""
from fractions import Fraction as F
from math import erf, sqrt, atanh, factorial
import numpy as np
import json

def pos(a):
    b=a.copy()
    while len(b):
        assert all(v>=0 for v in b.diagonal())
        i=next((j for j,x in enumerate(b.diagonal()) if x),None)
        if i is None:
            assert not b.any()
            break
        c=b[:,i]
        b=b-np.outer(c,c)/b[i,i]
        b=np.delete(np.delete(b,i,axis=0),i,axis=1)
    return 1

def exchange(j):
    m,n=j.shape
    a,b=[np.full((k,k),F(0)) for k in (m,n)]
    for x,y,z,w in np.ndindex((m,n,m,n)):
        f=j[x,y]*j[z,w]
        g=j[x,w]*j[z,y]
        h=f*(1-abs(f-g)/(f+g))/2
        for mat,i,k in [(a,x,z),(b,y,w)]:
            mat[i,i]+=h
            mat[k,k]+=h
            mat[i,k]-=h
            mat[k,i]-=h
    p,q=j.sum(1),j.sum(0)
    l,r=np.diag(p)-a,np.diag(q)-b
    t=pos(np.block([[l,j],[j.T,r]]))
    for v,op in [(p,a),(q,b)]:
        t+=pos(op)+pos(np.diag(v)-np.outer(v,v)-op)
    return a,b,t

def tensor():
    j=np.array([[3,1],[2,5],[1,3]],object)@np.array([[1,7,2],[5,1,4]],object)
    j=j*F(1,j.sum())
    a,b,checks=exchange(j)
    p=j.sum(1)
    u,v=[np.array(x,object)*F(1,4) for x in [[1,3,2],[2,1,3]]]
    ab,bb,tot=a*0,b*0,F(0)
    for s in [u,1-u]:
        for t in [v,1-v]:
            weighted=j*np.outer(s,t)
            mass=weighted.sum()
            aa,ba,h=exchange(weighted/mass)
            ab+=mass*aa
            bb+=mass*ba
            tot+=mass
            checks+=h
    assert tot==1
    c,C=F(9,16),F(5,3)**4
    for x,y in [(a,ab),(b,bb)]:
        checks+=pos(y-c*x)+pos(C*x-y)
    d=np.diag(p)
    def loss(op):return np.kron(d,d)-np.kron(d-op,d-op)
    l,z=loss(a),loss(ab)
    checks+=pos(z-c*l)+pos(C*l-z)+pos(l-np.kron(a,np.outer(p,p))-np.kron(d,a))
    assert (a@np.diag(1/p)@ab-ab@np.diag(1/p)@a).any()
    # Label averaging is not a bound per label. Use two strong opposing likelihoods.
    j2=np.array([[5,3],[3,5]],object)*F(1,16)
    a2,_,h=exchange(j2)
    checks+=h
    e=np.array([1,-1],object)
    rate=e@a2@e
    c0=F('.246142134')
    t=(rate-c0)/((2-c0)*rate)
    cost=(1-2*t*(rate-c0)+(2-c0)*t*t*rate)/c0
    assert c0<rate<1 and 1/rate<=cost<1/c0
    return dict(positive_matrices=checks,noncommuting=True,rate=str(rate),
                optimum_control=str(t),cost=str(cost),uncontrolled=str(1/c0))

def gaussian():
    beta=atanh(.5)
    tail=lambda z:(1+erf(z/sqrt(2)))/2
    levels=[-1.,0.,1.]
    gram=np.zeros((3,3))
    response=np.zeros(3)
    avg=np.zeros_like(gram)
    wrong=0.
    for y in [-1,1]:
        r=lambda x:np.array([tail(sqrt(beta)*(x+y)-l) for l in levels])
        m=.75*r(y)+.25*r(-y)
        avg+=(np.minimum.outer(m,m)-np.outer(m,m))/2
        for x in [-1,1]:
            for z in [-1,1]:
                w=(.5+.25*x*y)*(.5+.25*z*y)/2
                a,b=r(x),r(z)
                gram+=w*(np.minimum.outer(a,a)+np.minimum.outer(b,b)-np.outer(a,b)-np.outer(b,a))/2
                response+=w*x*(a-b)
                wrong+=w*(a[1]-b[1])**2/2
    assert abs(avg-gram).max()<1e-14
    assert abs(response[1]**2/wrong-.75)<1e-13
    nested=response@np.linalg.solve(gram,response)
    one=response[1]**2/gram[1,1]
    assert .25>nested>one>0
    return dict(single=round(one,12),nested=round(nested,12),omitted_variance="3/4",full="1/4")
def label():
    u,p=F(4,5),F(3,25)
    B=lambda j,t=F(0):(j+t*t+2*u*u)/(j+t+2*u)**2
    b=lambda x:2*(x-u*u)/(3*x)
    j=next(i for i in range(1,25) if B(i)<p)
    assert (j,b(7),B(7))==(7,F(106,175),F(207,1849))
    assert b(F(97,16))==F(1446,2425) and max(B(6,F(1,4)),B(7))<p
    lo,hi=F(0),F(1,4)
    for _ in range(30):
        m=(lo+hi)/2
        if B(6,m)<p:hi=m
        else:lo=m
    threshold=b(6+hi*hi)
    assert B(6,lo)>=p>B(6,hi)
    return dict(first=j,integer=str(b(j)),fractional=str(b(F(97,16))),candidate=str(B(6,F(1,4))),
                directed_upper=str(threshold),decimal_ceiling_nano=1+10**9*threshold.numerator//threshold.denominator)
def inheritance():
    T=np.array([[2,1],[1,2]],object)*F(1,4)
    v=np.array([F(1),F(0)])
    d=T@v-v/2
    r=T@d-d/2
    assert all(r==(T@T-T)@v+v/4)
    assert sum(r*r)==F(1,16)**2 and sum(d*d)==F(1,4)**2
    s=F(1,6000)
    # sinh(s) <= s/(1-s^2), e>2.7
    assert sum(F(1,factorial(i)) for i in range(6))>F(27,10)
    err=F('3e-8')
    assert (s/(1-s*s))**2+2*2592/F('2.7')**32<err
    bound=[]
    for l,v,a,b in [(4,F('7.8148e-6'),F('8.38e-7'),F('2.18e-9')),
                    (6,F('4.4644e-6'),F('4.66e-7'),F('9.43e-10'))]:
        m=3*l**3
        assert F('2.299188')*4*m*m/(20000*m)**2<s*s
        assert v/9-err>a and v**3>100*(b+err*v)**2
        bound.append(dict(L=l,z=str(a),Pz=str(b),axes=4*m,bins_per_axis=480000*m))
    return dict(unsigned="5/8",grouped="3/8",joint="1/16",grid=bound)
if __name__=='__main__':
    print(json.dumps(dict(tensor=tensor(),gaussian=gaussian(),seam=label(),transport=inheritance()),indent=2))
