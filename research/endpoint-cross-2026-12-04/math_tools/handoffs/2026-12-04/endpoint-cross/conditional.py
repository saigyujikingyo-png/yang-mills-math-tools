"""Conditional nonlinear endpoint estimate, with complete labels on finite chains."""
from fractions import Fraction as F
from itertools import product

def verify():
    ntests=0
    for size,mix,q in product((3,4,5),(F(1,4),F(3,5)),(1,2,4)):
        pi=[F(i+1,size*(size+1)//2) for i in range(size)]
        def k(i,j):return 1+mix**q*(F(i==j)/pi[j]-1)
        for labels in ([0]*size,[i%2 for i in range(size)],list(range(size))):
            for b in set(labels):
                p=sum(a for a,l in zip(pi,labels) if l==b)
                py=[a*(l==b)/p for a,l in zip(pi,labels)]
                px=[pi[x]*sum(py[y]*k(x,y) for y in range(size)) for x in range(size)]
                kernel=[[k(x,y)*pi[x]/px[x] for y in range(size)] for x in range(size)]
                raw=[F((2+i*i)%7-3) for i in range(size)]
                mean=sum(w*h for w,h in zip(py,raw))
                values=[h-mean for h in raw]
                sup=max(abs(v) for w,v in zip(py,values) if w)
                one=[sum(r*p*f for r,p,f in zip(row,py,values)) for row in kernel]
                chi=error=raw_pred=F(0)
                for x,z in product(range(size),repeat=2):
                    h=sum(w*kernel[x][y]*kernel[z][y] for y,w in enumerate(py))
                    num=sum(w*kernel[x][y]*kernel[z][y]*values[y] for y,w in enumerate(py))
                    d=sum(w*(kernel[x][y]-1)*(kernel[z][y]-1)*values[y] for y,w in enumerate(py))
                    weight=px[x]*px[z]
                    wave=num/h
                    a=one[x]+one[z]
                    assert wave-a==d-(h-1)*wave and h*(wave-a)==d-(h-1)*a
                    error+=weight*h*(wave-a)**2
                    raw_pred+=weight*h*wave**2
                    chi+=weight*(h-1)**2
                assert error<=6*sup*sup*chi
                if len(set(labels))==1:
                    assert chi==(size-1)*mix**(4*q)
                ntests+=1
    return ntests



def concentrated_prefix():
    rows={}
    for d in (2,3,5,8):
        s=F(1,d*d);n=2*d;t=s+(1-s)/d
        trans=lambda y,x:s*(x==y)+(1-s)/n
        mass=lambda x:(trans(0,x)+trans(1,x))/2
        chi=F(0)
        for x,z in product(range(n),repeat=2):
            co=(trans(0,x)*trans(0,z)+trans(1,x)*trans(1,z))/2
            chi+=(co-mass(x)*mass(z))**2/(mass(x)*mass(z))
        assert chi==s**4/t**2
        rows[d]=str(chi/((2*d-1)*s**4))
    for threshold in (1,10,100,10000):
        d=16*threshold;s=F(1,d*d);t=s+(1-s)/d
        assert 1/((2*d-1)*t*t)>threshold
    return rows
