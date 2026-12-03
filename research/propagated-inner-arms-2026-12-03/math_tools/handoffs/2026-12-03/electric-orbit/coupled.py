"""Exact joint flip enumeration for a small set of interacting spatial edges.
Sites in the external interface are (x,y,z); a direction is 1, 2 or 3.
All face traces used in the action are half traces.
"""
from itertools import product
import numpy as np
from scipy.special import softmax
from orbit import adj,axes,dot,mul,parts,reflect,unit


def neighbor(s,mu,L):
    if mu not in (1,2,3):
        raise ValueError('spatial direction must be 1, 2 or 3')
    return tuple((x+(i+1==mu))%L for i,x in enumerate(s))


def face(s,i,j,L):
    return ((s,i),(neighbor(s,i,L),j),(neighbor(s,j,L),i),(s,j))


def half(a,b,c,d):
    return dot(mul(a,b),mul(d,c))


def rectangle(s,i,j,width,L):
    if width not in (1,2) or i==j:
        raise ValueError('need a simple 1x1 or 1x2 rectangle')
    top=neighbor(s,i,L)
    left=[]
    right=[]
    for _ in range(width):
        right.append((top,j))
        left.append((s,j))
        top=neighbor(top,j,L)
        s=neighbor(s,j,L)
    return (left[0][0],i),right,(s,i),left


def terms(loops,L):
    out=[]
    for coeff,s,i,j,w in loops:
        a,right,c,left=rectangle(s,i,j,w,L)
        out.append((float(coeff),a,right,c,left))
    return out


def support(loops,L):
    return sorted({e for _,a,r,c,l in terms(loops,L) for e in [a,*r,c,*l]})


def source(get,words):
    out=0.
    for coeff,a,r,c,l in words:
        u=get(a)
        v=get(l[0])
        for e in r:
            u=mul(u,get(e))
        for e in l[1:]:
            v=mul(v,get(e))
        out=out+2*coeff*dot(u,mul(v,get(c)))
    return out


def mapped(q,t0,m,edge,angles=None):
    nt,L=q.shape[:2]
    s,mu=edge
    j=neighbor(s,mu,L)
    read=lambda t,x,u:q[(t%nt,*x[::-1],u)]
    out=np.empty((2*m+1,4))
    out[m]=read(t0,s,mu)
    for sign in (-1,1):
        a=b=np.array([1.,0.,0.,0.])
        history=[]
        for l in range(1,m+1):
            k=t0+sign*l
            u,v=read(k-1 if sign>0 else k,s,0),read(k-1 if sign>0 else k,j,0)
            a=mul(a,u if sign>0 else adj(u))
            b=mul(b,v if sign>0 else adj(v))
            out[m+sign*l]=mul(mul(a,read(k,s,mu)),adj(b))
            history.append((a,b))
        if sign<0:
            back=history
    if angles is None:
        y=reflect(out,axes(out)[0])
    else:
        a,b,c=parts(out,*axes(out))
        angle=np.asarray(angles)[...,None,None]
        y=a+b*np.cos(angle)+c*np.sin(angle)
    for sign,rot in ((-1,back),(1,history)):
        for l,(a,b) in enumerate(rot,1):
            y[...,m+sign*l,:]=mul(mul(adj(a),y[...,m+sign*l,:]),b)
    return y


def flip(q,t0,m,edges):
    """Apply exactly one whole-column reversal on every listed edge."""
    if 2*m>=len(q) or m<1 or len(set(edges))!=len(edges):
        raise ValueError('need distinct endpoints and distinct spatial edges')
    out=q.copy()
    for e in edges:
        s,mu=e
        out[((np.arange(1-m,m)+t0)%len(q),*s[::-1],mu)]=mapped(q,t0,m,e)[1:-1]
    return out


def enumerate_orbit(q,t0,m,loops,beta_s):
    """The trial coefficients already include any desired propagation factors.
    Pay every changed magnetic plaquette once, including faces with several changed edges.
    """
    nt,L=q.shape[:2]
    if m<1 or 2*m>=nt or q.shape!=(nt,L,L,L,4,4) or L<4:
        raise ValueError('invalid box or endpoints')
    words=terms(loops,L)
    edges=support(loops,L)
    if not edges or len(edges)>12:
        raise ValueError('this reference enumerator expects between 1 and 12 distinct edges')
    mask=np.array(list(product((0,1),repeat=len(edges))))
    times=(np.arange(1-m,m)+t0)%nt
    def read(e):
        s,mu=e
        return q[(times,*s[::-1],mu)]
    choices={e:np.stack((read(e),mapped(q,t0,m,e)[1:-1]))[mask[:,j]] for j,e in enumerate(edges)}
    def value(e):
        return choices[e] if e in choices else read(e)[None]
    affected=set()
    for s,i in edges:
        for j in (1,2,3):
            if i==j:continue
            a,b=sorted((i,j))
            prev=tuple((k-(u+1==j))%L for u,k in enumerate(s))
            affected.update((face(s,a,b,L),face(prev,a,b,L)))
    lab=np.zeros(len(mask))
    for plaquette in sorted(affected):
        lab+=half(*(value(e) for e in plaquette)).sum(axis=1)
    z=source(lambda e:value(e)[:,m-1],words)
    weights=softmax(beta_s*(lab-lab[0]))
    mean=weights@z
    return dict(mean=mean,score=z[0]-mean,variance=weights@((z-mean)**2),
                masks=mask,log_weights=beta_s*(lab-lab[0]),values=z)
