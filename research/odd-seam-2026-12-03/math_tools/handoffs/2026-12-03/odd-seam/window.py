"""Weighted alternating spatial filter, exact coefficients, and finite-circle controls."""
from fractions import Fraction as Q
from pathlib import Path
import argparse, hashlib, json, sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'odd-curl'))
import frames as parent
import free
from row import evaluate


def coeffs(n):
    # For m=1 use the exact constant minimax approximant 3/4.
    a,b=[1],[1,2]
    for m in range(1,n+1):
        z=[1,3] if m==1 else [1225*y-420*h+36*k for y,h,k in zip(b,a+[0],old+[0,0])]
        assert min(z)>0
        if m>1:assert Q(841*sum(b),sum(z))<Q(731,1000)
        yield m,z,b
        c=[0]*(m+2)
        for i,w in enumerate(b):
            c[i]+=2*w
            c[i+1]+=4*w
        for i,w in enumerate(a):c[i]-=w
        old,a,b=a,b,c


def row(n):
    if n<1:raise ValueError('n>=1')
    for _,z,b in coeffs(n):pass
    total=sum(z)
    w=[];tail=total
    for k,t in enumerate(z):
        w.append(Q((-1)**k*tail,total));tail-=t
    assert tail==0
    pairs={(n,2*k):w[abs(k)] for k in range(-n,n+1)}
    def line(sign,anchor,scale):
        a={k:sign*y for k,y in pairs.items()}
        a[anchor]=a.get(anchor,0)+scale
        return [[t,x,str(v)] for (t,x),v in sorted(a.items()) if v]
    L=sum(abs(v) for v in pairs.values())
    assert L<=Q(3,2)+Q(141422,100000)*(n-1)+1  # ceil sqrt(2)
    return dict(units='h',sign='>=0',columns=['time','axis3','coefficient'],
        absolute=line(-1,(1,0),Q(1,5**n)),ratio=line(1,(n,0),-Q(1,4**n)),
        error_per_K=str(Q(2*(1 if n==1 else 841),total)),
        old_error_per_K=str(Q(2,sum(b))),A_l1=str(L))


def free_check():
    hist=[];last=None
    for n,z,old in coeffs(780):
        p,q,D=free.intervals(n,z)
        c,e=5**n,4**n*n**10
        assert (q*c<D or p*c>D) and (q*e<D or p*e>D)
        sign=(q*c<D,p*e>D)
        if sign!=last:
            hist.append([n,n,*sign]);last=sign
        else:hist[-1][1]=n
    assert hist==[[1,1,False,True],[2,144,True,True],[145,772,True,False],[773,780,False,False]]
    return hist


def circles():
    tests=0
    for M in range(2,23):
        for x in [Q(i,50) for i in range(51)]:
            K=1+x**(2*M-2)
            pairs=[Q(0)]+[-(x**(k-1)+x**(2*M-1-k)) for k in range(1,2*M)]
            g=sum((-1)**k*v for k,v in enumerate(pairs))
            a=-Q(3,4)*(pairs[1]+pairs[-1])
            assert abs(g-a)<=K/2
            tests+=1
            if M==3:
                b=-Q(26,27)*(pairs[1]+pairs[-1])+(pairs[2]+pairs[-2])/2
                y=x/(1+x*x)
                assert (g-b)/(2*K)==Q(1,27)+(y*y-y/2)/(1-2*y*y)
                assert abs(g-b)<=2*K/27
                tests+=1
    # Do not transplant the infinite-volume error to 2M=10.
    x=Q(3,4)
    for m,c,_ in coeffs(4):pass
    paired=sum(v*((-x)**i+(-1)**i*x**(9-i)) for i,v in enumerate(c))
    cost=abs(paired)/((1+x**8)*(1+x)*841)
    assert cost==Q(116610445,60633577)>1
    return dict(verified=tests,wrong_ten_cell_ratio=str(cost))


def pilot():
    data=[]
    ref=json.loads((HERE.parent/'odd-curl'/'frames.json').read_text())
    digest=hashlib.sha256()
    for i in range(8):
        samples=[]
        for j in (16,48):
            b=(parent.root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{j}.f32').read_bytes()
            digest.update(b)
            x=np.frombuffer(b,dtype='<f4').astype(float).reshape(parent.SHAPE)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            o=parent.obs(x)
            base=parent.read(o)
            v=[base[1]]
            for t,baseid in [(2,2),(3,8)]:
                c=[np.mean(o*np.roll(o,(-t,-2*k),axis=(0,1))) for k in range(6)]
                a=c[0]-.75*(c[1]+c[-1])
                g=sum((-1)**k*c[k] for k in range(6))
                z=c[0]-26/27*(c[1]+c[-1])+.5*(c[2]+c[-2])
                assert abs(g-base[baseid+1])<1e-13
                v.extend([g,a,g-a,z,g-z])
            samples.append(v)
        data.append(np.mean(samples,axis=0))
        assert np.max(abs(np.array(data[-1])[[0,1,6]]-np.array(ref['chains'][i])[[1,3,9]]))<1e-12
    data=np.array(data)
    assert digest.hexdigest()==ref['sha256']
    return dict(columns='K G2 A12 G2-A12 A22 G2-A22 G3 A13 G3-A13 A23 G3-A23'.split(),
        mean=data.mean(axis=0).round(11).tolist(),se=(data.std(axis=0,ddof=1)/np.sqrt(8)).round(11).tolist(),
        chains=data.round(11).tolist(),sha256=digest.hexdigest())


def report():
    samples=[]
    for n in (1,2,3,8,16,32,64,128):
        z=row(n)
        a=evaluate(z,[[n,2*k,1,1] for k in range(-n,n+1)]+([] if n==1 else [[1,0,1,1]]))
        assert all(t[0]==t[1] for t in a.values())
        r=Q(z['error_per_K'])/Q(z['old_error_per_K'])
        assert 0<r<=Q(3,4)
        samples.append([n,str(r),str(z['A_l1'])])
    return dict(ratios_and_l1=samples,periodic=circles(),
                smooth_limit_point_control=free_check(),old_fields=pilot())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('n',type=int,nargs='?')
    p.add_argument('--intervals',type=Path,help='JSON rows [time,position,lower,upper], simultaneous intervals')
    args=p.parse_args()
    if args.n is None:
        if args.intervals:raise ValueError('Supply a positive filter order n')
        out=report()
    else:
        out=row(args.n)
        if args.intervals:out['joint_box']=evaluate(out,json.loads(args.intervals.read_text()))
    print(json.dumps(out,indent=2))
