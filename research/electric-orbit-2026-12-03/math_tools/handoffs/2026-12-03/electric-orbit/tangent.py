"""Joint rotation of two touching Wilson columns at fixed total magnetic action.
No Markov chains are sampled. Quadrature is numerical and is not an interval bound.
"""
import json
from pathlib import Path
import numpy as np
from scipy.special import softmax
from coupled import face,half,mapped,source,terms
from fixture import action,direct_word,transform
from orbit import unit,axes,parts

SITE=(0,0,0)
EDGES=((SITE,1),(SITE,3))
WORDS=((1/np.sqrt(2),SITE,1,3,1),(-1/np.sqrt(2),SITE,1,2,1))


def spectra(q,t,m):
    """The two trigonometric polynomials have degree at most one in each angle."""
    nt,L=q.shape[:2]
    assert 0<2*m<nt and L>=4
    time=(np.arange(1-m,m)+t)%nt
    grid=np.asarray([0.,np.pi,np.pi/2])
    theta=(np.repeat(grid,3),np.tile(grid,3))
    paths={e:mapped(q,t,m,e,a)[:,1:-1] for e,a in zip(EDGES,theta)}
    def get(e):
        if e in paths:return paths[e]
        s,i=e
        return q[(time,*s[::-1],i)][None]
    changed=set()
    for s,i in EDGES:
        for j in (1,2,3):
            if i!=j:
                a,b=sorted((i,j))
                prev=tuple((u-(k+1==j))%L for k,u in enumerate(s))
                changed.update((face(s,a,b,L),face(prev,a,b,L)))
    assert len(changed)==7
    M=sum(half(*(get(e) for e in f)).sum(axis=1) for f in sorted(changed))
    u=source(lambda e:get(e)[:,m-1],terms(WORDS,L))
    # [1,cos,sin] coefficients from values at [0,pi,pi/2].
    T=np.asarray([[.5,.5,0],[.5,-.5,0],[-.5,-.5,1.]])
    return tuple(T@f.reshape(3,3)@T.T for f in (M,u))


def basis(x):
    u,v=np.cos(x),np.sin(x)
    z=np.zeros_like(u)
    return (np.column_stack((z+1,u,v)),np.column_stack((z,-v,u)),np.column_stack((z,-u,-v)))


def derivatives(f,x,y):
    return tuple(x[i]@f@y[j].T for i,j in ((0,0),(1,0),(0,1),(2,0),(1,1),(0,2)))


def score(M,u):
    _,a,b,h,k,l=M
    _,v,w,p,r,s=u
    Tu=-b*v+a*w
    TTu=b*b*p-2*a*b*r+a*a*s+(b*k-a*l)*v+(a*k-b*h)*w
    return Tu,-TTu


def quad(pair,beta,n):
    x=basis(np.arange(n)*2*np.pi/n)
    M,u=[derivatives(p,x,x) for p in pair]
    Tu,S=score(M,u)
    null,null2=score(M,M)
    assert np.max(abs(null))==0 and np.max(abs(null2))<1e-9
    w=softmax(beta*(M[0]-M[0].max()))
    E=lambda f:float((w*f).sum())
    var=E((u[0]-E(u[0]))**2)
    response,cost=E(Tu**2),E(S**2)
    error=max(abs(E(S)),abs(E(u[0]*S)-response),abs(E(M[0]*S)))/(1+np.sqrt(cost)*(1+abs(E(M[0]))))
    assert error<1e-10,(error,n)
    fixed=response**2/cost if cost else 0.
    assert 0<=fixed<=var+1e-10
    return np.array([var,fixed,response,cost])


def fixture():
    rng=np.random.default_rng(47017)
    a,b,x=unit(rng.normal(size=(3,512,4)))
    p=rng.normal(size=x.shape)
    p-=x*(p*x).sum(axis=-1,keepdims=True)
    _,_,velocity=parts(x,*axes([a,b]))
    det=np.linalg.det(np.stack([a,b,x,p],axis=1))
    norm=1-(a*b).sum(axis=1)**2
    assert abs(((velocity*p).sum(axis=1))**2*norm-det**2).max()<5e-12
    q=unit(rng.normal(size=(11,4,4,4,4,4)))
    G=unit(rng.normal(size=q.shape[:-2]+(4,)))
    m,t=4,10
    pair=spectra(q,t,m)
    assert np.max(abs(np.array(pair)-spectra(transform(q,G),t,m)[0:2]))<5e-12
    old=action(q)
    for a,b in ((.19,-1.27),(.82,.63),(-3.,-.07),(-1.91,2.87)):
        y=q.copy()
        for e,h in zip(EDGES,(a,b)):
            s,i=e
            y[((np.arange(1-m,m)+t)%len(q),*s[::-1],i)]=mapped(q,t,m,e,h)[1:-1]
        act=action(y)-old
        x0=basis(0.)[0]
        v,w=basis(a)[0],basis(b)[0]
        assert abs(act[0])<1e-10
        assert abs(act[1]-(v@pair[0]@w.T-x0@pair[0]@x0.T).item())<1e-10
        assert abs(direct_word(y,t,WORDS)-(v@pair[1]@w.T).item())<1e-11
    for beta in (0.,2.299188,2.510363):
        u=quad(pair,beta,64)
        assert u[1]>1e-9 and np.allclose(u,quad(pair,beta,96),rtol=2e-12,atol=1e-11)
    # A translated fixed Wilson field with nonzero shear derivative at zero angles.
    E=np.eye(4)
    probe=np.broadcast_to(E[0],q.shape).copy()
    for s,i in EDGES:
        probe[(-m,*s[::-1],i)]=(E[0]+E[1])/np.sqrt(2)
        probe[( m,*s[::-1],i)]=(E[0]-E[1])/np.sqrt(2)
    probe[0,0,0,0,1]=E[2]
    probe[0,0,0,0,3]=E[3]
    probe[0,0,-1,0,1]=E[3]
    M,u=[derivatives(v,basis(0.),basis(0.)) for v in spectra(probe,0,m)]
    assert abs(score(M,u)[0].item()+np.sqrt(2))<1e-12
    return dict(mixed_faces=1,distinct_faces=7,full_actions=4,angle_grids=[64,96],
                determinant_checks=512,shear_example='-sqrt(2)',
                checks=['gauge','electric','magnetic','local shear','Ward','zero response to M'])


def read_all(folder):
    results={}
    for L in (4,6):
        for tag in (0,1):
            q=np.load(folder/f'pilot-{L}-{tag}.npy',allow_pickle=False)
            item={}
            for m in (4,8):
                rows=[]
                for t in range(0,288,12):
                    pair=spectra(q,t,m)
                    v=quad(pair,2.299188,96)
                    assert np.allclose(quad(pair,2.299188,128),v,rtol=5.e-10,atol=5.e-11)
                    rows.append(v)
                var,fixed,res,cost=np.mean(rows,axis=0)
                assert res**2/cost<=fixed+1e-10
                item[str(m)]=dict(orbit_variance=round(var,11),iso_score=round(fixed,11),
                                  single_coefficient=round(res**2/cost,11),origins=len(rows))
            results[f'{L}_{tag}']=item
    return results


if __name__=='__main__':
    print(json.dumps(fixture(),indent=2))
