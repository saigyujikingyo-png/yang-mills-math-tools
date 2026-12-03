"""Exact half-turn and odd-response controls, including a strictly positive tilted chain."""
from fractions import Fraction as Q
from itertools import product
import json


def seam_geometry(L):
    r=L//2
    d=lambda x,y:(x-y)%L
    def owner(x,y,axis):
        j=d(x,y)
        if axis==1:j=(j-1)%L
        if axis>=2 and j in (0,r):return 0
        return 1 if j<r else -1
    bridge=other=0
    for x,y in product(range(L),repeat=2):
        j=d(x,y)
        if j in (0,r):assert (y,x)==((x+j)%L,(y+j)%L)
        for k in range(4):
            a=owner(x,y,k)
            assert a==-owner(y,x,(1,0,2,3)[k])
            for h in range(k+1,4):
                xs,ys=x+(k==0),y+(k==1)
                xt,yt=x+(h==0),y+(h==1)
                b=owner(xs,ys,h)
                c=owner(xt,yt,k)
                e=owner(x,y,h)
                cross=1 in (a,b,c,e) and -1 in (a,b,c,e)
                assert cross==(k==0 and h==1 and j in (0,r))
                if cross:
                    assert a==b==-c==-e
                    bridge+=1
                else:other+=1
    assert bridge==2*L and bridge+other==6*L*L
    return bridge+other


def conv(a,b):
    n=len(a)
    return [sum(a[j]*b[(i-j)%n] for j in range(n)) for i in range(n)]


def chain(L,scale=1):
    # Increment 0 or -1 is cheap. Reflection after reversing order sends u to -1-u.
    r=L//2
    k=[Q(1) if u in (0,L-1) else Q(1,2**(3*L)) for u in range(L)]
    g=[Q(1)]+[Q(0)]*(L-2)+[Q(-1)]
    assert all(k[j]==k[-1-j] and g[j]==-g[-1-j] for j in range(L))
    powers=[[Q(1)]+[Q(0)]*(L-1)]
    for _ in range(L):powers.append(conv(powers[-1],k))
    A=[a*b for a,b in zip(k,g)]
    B=[a*b*b for a,b in zip(k,g)]
    h=conv(A,powers[r-1]);p=powers[r]
    assert all(p[(r-i)%L]==p[i] and h[(r-i)%L]==-h[i] for i in range(L))
    result={}
    for offset in (0,r):
        z=powers[L][offset]
        c0=conv(B,powers[L-1])[offset]/z
        cross=conv(conv(A,A),powers[L-2])[offset]/z
        c=[c0]+[cross]*(L-1)
        low=sum(c); high=sum((-1)**j*t for j,t in enumerate(c))
        even=odd=Q(0)
        for i in range(L):
            j=(i+r-offset)%L
            weight=p[i]*p[j]/z
            a,b=h[i]/p[i],h[j]/p[j]
            even+=weight*((a+b)/2)**2
            odd+=weight*((a-b)/2)**2
        assert low-high==2*r*(odd-even) and cross==odd-even
        if offset==r:assert odd==0 and low<=high
        else:assert cross>0 and low>high and low>Q(9,10)*L
        result['ordinary' if offset==0 else 'separated']=dict(
            low=str(low*scale) if L==4 else float(low*scale),
            alternating=str(high*scale) if L==4 else float(high*scale),
            seam_odd=float(odd*scale),seam_even=float(even*scale))
    return result


def many():
    # A non-homogeneous observable on a homogeneous cyclic state space. Exact half factorization.
    count=0
    for L in (4,6,8,10,12):
        r=L//2
        for seed in range(1,7):
            k=[Q(1+((i+seed)*(seed+3))%7) for i in range(r)]
            g=[Q(3*i-seed,seed+1) for i in range(r)]
            k=k+k[::-1];g=g+[-v for v in g[::-1]]
            A=[a*b for a,b in zip(k,g)]
            p=[[Q(1)]+[Q(0)]*(L-1)]
            for _ in range(L):p.append(conv(p[-1],k))
            for j in range(r):
                H=conv(conv(p[j],A),p[r-1-j])
                C=conv(conv(conv(A,p[2*j]),A),p[L-2-2*j])
                assert C[0]==-sum(H[i]*H[(i+r)%L] for i in range(L))
                assert C[r]==-sum(x*x for x in H)
                count+=2
    return count


def extra():
    # Noncommuting half-slab transitions. Auxiliary two-state label destroys circulation of the observable.
    import numpy as np
    count=0
    for L in (4,6,8):
        r=L//2
        ids=list(product(range(L),range(2)))
        def entry(i,j,obs):
            u=(j[0]-i[0])%L
            a,b=i[1],j[1]
            def weight(t,x,y):return 1+((2+t)*(3+x)+y)%5
            plus,minus=weight(u,a,b),weight(L-1-u,b,a)
            return plus-minus if obs else plus+minus
        k=np.array([[entry(i,j,False) for j in ids] for i in ids],dtype=object)
        w=np.array([[entry(i,j,True) for j in ids] for i in ids],dtype=object)
        assert np.max(abs(k@w-w@k))>0
        S=np.roll(np.eye(len(ids),dtype=object),2*r,axis=0)
        p=[np.eye(len(ids),dtype=object)]
        for _ in range(L):p.append(p[-1]@k)
        assert np.all(p[r].T==p[r]@S)
        for j in range(r):
            h=p[j]@w@p[r-1-j]
            c=w@p[2*j]@w@p[L-2-2*j]
            assert np.trace(c)==-np.trace(h@S@h.T)
            assert np.trace(c@S)==-np.trace(h@h.T)
            count+=2
    return count


if __name__=='__main__':
    out=dict(projected_faces=sum(seam_geometry(L) for L in range(4,34,2)),
             scalar_seam_checks=many(),noncommuting_checks=extra(),
             unscaled={str(n):chain(n) for n in (4,6,8,12,16)})
    print(json.dumps(out,indent=2))
