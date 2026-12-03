"""Combine bare eight-corner data and a projection without adding two lower bounds."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import hashlib,json,sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'shear-corners'))
from frames3 import obs,scalar,legs,det,root,SHAPE,configs,AXIS,qs,wrap,expand,shift

normalizer=np.prod([1-q*q for q in qs])
s0=np.prod([1-q for q in qs])


def toy():
    # Orthogonal translates indexed by the 2^3 block.
    u=list(product((0,1),repeat=3))
    def coeff(k):return np.prod([(-q)**i for q,i in zip(qs,k)])
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    def Qmap(f):
        return [sum(coeff(tuple(i^j for i,j in zip(k,l)))*v for l,v in zip(u,f)) for k in u]
    def inv(f):
        c=[abs(coeff(i))/normalizer for i in u]
        return [sum(c[4*(k[0]^l[0])+2*(k[1]^l[1])+(k[2]^l[2])]*v for l,v in zip(u,f)) for k in u]
    g=[Q(1)]+[Q(0)]*7
    # With all periods two, Q=Q* and its inverse is rational.
    f=[Q(1),Q(1,3),Q(-1,5),Q(1,4),Q(3,7),Q(2,3),Q(-2,9),Q(-1,7)]
    v=Qmap(f); y=inv(g)
    assert Qmap(y)==g and dot(y,y)*normalizer==wrap((2,2,2))
    H,B,K=dot(f,f),dot(f,v),dot(y,y)
    b,L=dot(v,y),dot(f,y)
    separate=[B*B/H,b*b/K]
    joint=separate[0]+(b-B*L/H)**2/(K-L*L/H)
    truth=dot(v,v)
    assert max(separate)<joint<truth
    def eight(x,y):
        return (1-qs[0]*y)*(1-qs[1]*y)*(1-qs[1]*y+2*x*qs[1]*y)
    for i,j in product(range(13),range(17)):
        x,y=Q(i,48),Q(j,16)
        assert sum(coeff(k)*y**sum(k)*(1-x*(k[1]+k[2])) for k in u)==eight(x,y)
    end=eight(Q(1,4),Q(3894,5000))
    assert s0<end<Q(2,5)
    return dict(C=str(normalizer),s=str(s0),ratios=list(map(lambda x: str(x/truth),separate+[joint])),
                eight_upper_quarter=str(end),eight_checks=13*17)


def gram(x):
    o=obs(x); u=scalar(x)
    a,b=np.roll(o,1,0),np.roll(o,-1,0)
    h=(a+b)/2
    norm=float(normalizer)
    H=np.mean(a*b)
    def Qmap(y,R):
        for i,p in zip(AXIS[1:],qs):
            y=y-float(p)*np.roll(y,R,axis=i)
        return y
    rows=[]
    for l,k in configs:
        R=2*(l+1)
        g=np.sign(det(legs(u,l,k)))
        A,B=Qmap(a,R),Qmap(b,R)
        y=g.copy()
        for i,q in zip(AXIS[1:],qs):
            y=sum(float(q)**j*np.roll(y,-j*R,axis=i) for j in range(12//R))/float(1-q**(12//R))
        K=np.mean(y*y)
        raw=sum(float(c)*np.mean(a*shift(b,pos,R)) for pos,c in expand())
        assert abs(np.mean(A*B)/norm-raw)<2e-14
        D8=np.mean((A*b+B*a)/2)
        L=np.mean(h*y)
        bg=np.mean(h*g)
        E=np.mean((A+B)*g/2)
        assert abs(np.mean((A+B)*y/2)-bg)<2e-14
        for z in [-.02,.03]:
            for y0,cost,leg,cross in [(y,K,bg,L),(g,1.,E,bg)]:
                s=float(s0)
                left=np.mean((A-s*a-z*y0)*(B-s*b-z*y0))
                rhs=norm*raw-2*s*D8+s*s*H-2*z*(leg-s*cross)+z*z*cost
                assert abs(left-rhs)<2e-14
        rows.append([H,raw,D8,bg,L,K,E])
    return rows


def read():
    x1=json.loads((HERE.parent/'shear-corners'/'frames3.json').read_text())
    x2=json.loads((HERE.parent/'shear-aperture'/'fields.json').read_text())
    sha=hashlib.sha256();chains=[]
    for i in range(8):
        a=[]
        for j in [16,48]:
            r=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{j}.f32').read_bytes()
            sha.update(r)
            x=np.frombuffer(r,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            a.append(gram(x))
        chains.append(np.mean(a,axis=0))
    assert x1['sha256']==x2['sha256']==sha.hexdigest()
    chains=np.array(chains)
    out=[]
    C=float(normalizer);s=float(s0)
    for k,(l,shape) in enumerate(configs):
        H,D,B,b,L,K,E=chains[:,k].T
        W=float(wrap((12//(2*l+2),)*3))
        np.testing.assert_allclose(np.array([H,D,K*C/W]).T,np.array(x1['chains'])[:,[0,1 if not k else 3,5+k]],rtol=0,atol=2e-11)
        np.testing.assert_allclose(b,np.array(x2['chains'])[:,1+5*k],rtol=0,atol=1e-10)
        def stats(v):
            sel=v[4:]
            return [round(float(sel.mean()),12),round(float(sel.std(ddof=1)/2),12)]
        def fitted(S,signal,cost):
            z=round(4096*signal[:4].mean()/np.mean(cost[:4]))/4096
            score=(S+2*z*signal-z*z*cost)/C
            return dict(z4096=round(z*4096),score=stats(score),row=stats(score-.4*H))
        direct=2*s*B-s*s*H
        out.append(dict(config=[l,shape],D_row=stats(D-.4*H),B_row=stats(direct/C-.4*H),
                        dual=fitted(0,b,K),hybrid=fitted(direct,b-s*L,K),
                        compact=fitted(direct,E-s*b,np.ones(8))))
    return dict(sha256=sha.hexdigest(),columns=['H','D','B','b','L','K','E'],chains=chains.round(12).tolist(),diagnostics=out)


if __name__=='__main__':print(json.dumps(dict(rational=toy(),fields=read()),indent=2))
