"""Independent deterministic finite checks for AN. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Annuli226\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Annuli226\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 62
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)





def law_checks():
    """AN2--10 and AN18. D,G1,G2,G3,hidden. Exact ratios first, logs separately."""
    states = list(product((-1,1), repeat=5))
    count = paths = 0
    for scale in (1,2,4,8,11):
        ints = [2+((5*x[1]*x[2]+7*x[2]*x[3]+scale*x[4]*(x[0]+x[1])+
                    17*x[3]*x[0]+x[4]*x[2]+400) % (13+scale)) for x in states]
        p = [F(v,sum(ints)) for v in ints]
        def post(x, inds, i):
            vals = [(w,y[i]) for w,y in zip(p,states) if all(x[j]==y[j] for j in inds)]
            return sum(w*t for w,t in vals)/sum(w for w,_ in vals)
        def heat(i, step):
            k = [[F(0) for y in states] for x in states]
            for a,x in enumerate(states):
                k[a][a] = F(1)
            for g in step:
                for a,x in enumerate(states):
                    xx=list(x)
                    xx[g]*=-1
                    b=states.index(tuple(xx))
                    if b<a: continue
                    for row in k:
                        s=(row[a]+row[b])/(p[a]+p[b])
                        row[a],row[b]=s*p[a],s*p[b]
            for b in range(32):
                assert sum(p[a]*k[a][b] for a in range(32))==p[b]
            for a,x in enumerate(states):
                assert sum(k[a])==1
                assert all(y[:i]==x[:i] for b,y in enumerate(states) if k[a][b])
            return k
        for steps in (((4,1),(4,2),(4,3)),((1,),(2,),(3,)),((4,3,1),(3,2),(3,4,3))):
            base=np.array(p,float)
            store=[]
            for i,seq in enumerate(steps,1):
                K=heat(i,seq)
                H=np.array(K,float)
                r=np.array([float(post(x,range(i),i)) for x in states])
                s=np.array([float(post(x,range(1,i),i)) for x in states])
                indicator=np.array([x[i] for x in states])
                q=H@indicator
                b=.3*np.array([x[i-1] for x in states]) if i>1 else np.full(32,-.14)
                assert np.max(abs(b))<.75
                cost=(q-b)**2
                w=(1+q[:,None]*indicator[None,:])/(1+b[:,None]*indicator[None,:])
                close(np.sum(H*w,axis=1),1+cost/(1-b*b))
                back=(H.T*base)/base[:,None]
                close(back.sum(axis=1),1)
                # A common end-root reconstructed by running adjoints.
                logplus=np.log((1+q[:,None]*indicator[None,:])/(1+r[:,None]*indicator[None,:]))
                logminus=np.log((1+s[:,None]*indicator[None,:])/(1+b[:,None]*indicator[None,:]))
                div=(H*np.log(w)).sum(axis=1)
                assert np.all(div>=-1e-13)
                store.append((H,back,cost,w,logplus,logminus,r,s,indicator,div))
            a0=.20
            def run(a,i,prob,x0,t,ell,up,dn,stat,si,iv,stopped,es,spent):
                nonlocal paths
                if i==3:
                    paths+=1
                    close(ell-iv,up+dn,4e-12)
                    wout[a]+=prob
                    close(prob,stat*base[a],4e-12)
                    out[:]+=prob*np.array([1.,math.exp(-up),math.exp(-dn),math.exp(-es),
                            es,spent,math.exp(ell-16*t/7),math.exp(-iv/2+si/8)])
                    return
                H,back,cost,w,lp,lm,r,s,ind,div=store[i]
                stopped=stopped or spent+div[a]>a0
                for j in np.nonzero(H[a])[0]:
                    l=math.log(w[a,j])
                    post=math.log((1+r[a]*ind[j])/(1+s[a]*ind[j]))
                    run(j,i+1,prob*H[a,j],x0,t+cost[a],ell+l,up+lp[a,j],dn+lm[a,j],
                        stat*back[j,a],si+(r[a]-s[a])**2,iv+post,stopped,
                        es if stopped else es+l,spent if stopped else spent+div[a])
            out=np.zeros(8)
            wout=np.zeros(32)
            for a,x in enumerate(states):
                run(a,0,base[a],x,0.,0.,0.,0.,1.,0.,0.,False,0.,0.)
            close(wout,base)
            close(out[:4],1.)
            close(out[4],out[5])
            assert out[4]<=a0+1e-12 and max(out[6:])<=1+1e-12
            count+=1
    print('AN2--10,18 strict finite chains',count,'weighted primitive endpoint paths',paths)


def bitchecks():
    count=0
    for u,v in product(range(-32,33),range(-24,25)):
        a,b=F(u,32),F(v,32)
        p,q=(1+a)/2,(1+b)/2
        assert p**2/q+(1-p)**2/(1-q)==1+(a-b)**2/(1-b*b)
        assert 1/(1-b*b)<=F(16,7)
        aff=math.sqrt(p*q)+math.sqrt((1-p)*(1-q))
        assert 1-aff>=float((a-b)**2/8)-2e-14
        count+=1
    print('AN9,18 signed binary ratios',count)


def terms():
    count=0
    for n in (1,2,3,4,5,7,10,15,30,50,79,101):
        for i in range(11):
            x=F(i,10)
            T=[F(1),2*x-1]
            for j in range(2,n+1):
                T.append(2*(2*x-1)*T[-1]-T[-2])
            poly=F(math.comb(2*n,n),4**n)
            assert abs(T[1])<=1
            for d in range(n+1):
                if d:
                    poly+=2*F(math.comb(2*n,n-d),4**n)*T[d]
                assert abs(T[d])<=1
                assert float(abs(poly-x**n))<=2*math.exp(-(d+1)**2/n)
                count+=1
            assert poly==x**n
    print('AN14--16 exact truncations',count)

def multilevel():
    """Check the envelope on fixed seed assignments of weak, intermediate and strong rates."""
    count=0
    rng=np.random.default_rng(2366)
    for m in (1,2,3,4,5,15,16,17,63,65,255,257,8193):
        for R in sorted({1,max(1,m//8),m//2+1,m}):
            J=0
            while R*4**J<m: J+=1
            assert R*4**J<4*m
            for j in range(J+1):
                a=F(1,2**j)
                assert (128/a**2+1)<=516*F(m,R)
                if j+2<=J: assert a*a==16*F(1,4**(j+2))
            for delta in (.5,.125,1/(1+R),1.e-7):
                H=max(1,math.ceil(math.log(8*m/(3*R*delta))/4))
                for it in range(15):
                    x=rng.uniform(size=m)*2**(1-it/3)
                    if it%3==0: x[:m//3]=0
                    if it==4: x.fill(0)
                    S=x@x
                    survive=1.; work=tot=left=0.
                    for j in range(J,-1,-1):
                        a=2.**(-j)
                        start=a*a/R
                        strong=x>=a
                        transition=(x>=a/4)&~strong
                        weak=x<a/4
                        passes=rng.uniform(size=m)
                        passes[weak]*=2.*math.exp(-4*H)
                        passes[strong]=.5+.5*passes[strong]
                        if it==6: passes[transition]=0.
                        rem=np.cumprod(1-start*passes)
                        entered=survive*start*np.r_[1.,rem[:-1]]
                        survive*=rem[-1]
                        tot+=entered[strong|transition].sum()
                        left+=entered[strong].sum()
                        work+=np.sum(entered*np.where(weak,2,H))*math.ceil(128/(a*a))
                    lower=1-math.exp(-max(S-R,0)/(8*R))
                    assert lower<=1-survive+1.e-10
                    assert 1-survive<=delta+64*S/(3*R)+1.e-10
                    assert tot<=39+1.e-10 and left<=2+1.e-10
                    assert work<=(258*(J+1)+20124*H)*m/R+1.e-10
                    count+=1
    print('AN19--23 deterministic envelopes and seeded pass tables',count)


def rare():
    # Exact one-switch law. Work conditionally on D=+1.
    count=0
    for n in range(3,303):
        t=F(1,n*n)
        m=n**6
        p1=8*t
        A=F(3,4)/(1+2*t)
        B=F(1,4)/(1-2*t)
        assert 0<A<1 and 0<B<1 and p1<1
        pa=p1*(1+2*t)/2*A
        pb=p1*(1-2*t)/2*B
        assert pa==3*t and pb==t
        assert ((1+2*t)/2-pa)==((1-2*t)/2-pb)
        assert (pa-pb)/2/(pa+pb)==F(1,4)
        assert m*t**4==t and m*t*t==n*n
        assert 4*t*((1-t)/4+t*t)+(1-4*t)*t*t==t
        assert m*(4*t*((1-t)/4+t*t)**2+(1-4*t)*t**4)>=m*t*t
        count+=1
    # Collapsed K on the binary switch before reading. Cost on the static law vs paths.
    for n in (3,4,5):
        t=1./(n*n)
        m=n**6
        p1=8*t
        # Conditional on L=1, C holds with probability 1/2.
        stay=(1-t)*(p1-4*t)/(1-4*t)+t*p1
        chain=np.array([[1-stay,stay],[.5*(1-stay+t*(1-p1)),.5*(stay+1-t*(1-p1))]])
        close(np.array([1-p1,p1])@chain,[1-p1,p1])
        none=np.array([[1-stay,stay],[.5*(1-stay),.5*stay]])
        pathzero=np.sum(np.array([1-p1,p1])@np.linalg.matrix_power(none,m))
        staticzero=1-p1+p1*(.5**m)
        assert pathzero<1.e-20 and staticzero>=1.-p1
    print('AN27 exact common-switch tables',count,'finite no-hit checks',3)



def streaming():
    """AN28, allow a random order of independent decisions. Use worst-case costs."""
    rng=np.random.default_rng(292)
    count=0
    for m in (1,4,7,32,67,127,512,2048):
        for R in sorted({1,2**int(math.log(m,2)//2),m}):
            J=0
            while R*4**J<m: J+=1
            H=max(1,math.ceil(math.log(8*m*(R+1)/(3*R))/4))
            L=(H-1).bit_length()
            for j in range(J+1):
                a=2.**(-j)
                assert math.sqrt(128)/2>5
                assert 2*math.exp(-2)<1/3 and 2/(math.exp(2)-1)<.5
                for score in list(np.arange(-20.,20.,.0625))+[1.,2.,5.]:
                    d=score*np.sqrt(2.**np.arange(L+1))
                    assert ((d>1)&(d<5)).sum()<=5
                    # A pass table within the allowed envelope.
                    reach=1.
                    visits=0.
                    for l,z in enumerate(d):
                        visits+=2.**l*reach
                        if z<=1: reach*=1/3
                        elif z<5: reach*=.95
                        else: reach*=1-2*math.exp(-(z-3)**2/2)
                    assert visits<=34+8*H*reach
                    count+=1
            for _ in range(5):
                x=rng.uniform(size=m)*2
                order=np.arange((J+1)*m)
                rng.shuffle(order)
                survive=1.; cost=0.
                for pos in order:
                    j,i=divmod(int(pos),m)
                    a=2.**(-j)
                    rate=a*a/R
                    cond=0. if x[i]<a/4 else (.5 if x[i]>=a else .15)
                    cost+=survive*rate*128/(a*a)*(34+8*H*cond)
                    survive*=1-rate*cond
                assert cost<=(4352*(J+1)+4096*H)*m/R+1.e-9
    choices=0
    for H in (17,63,257,2**15+1,2**30-3):
        levels=(H-1).bit_length()
        for a in list(np.linspace(-1.,6.,281))+[2.**(-i/2) for i in range(0,levels,2)]:
            u=-8.*H
            for j in range(levels,-1,-1):
                z=a*math.sqrt(2**j)
                lo,hi=0.,1.
                if z<=1:
                    hi=1/3
                elif z>=5:
                    lo=1-2*math.exp(-(z-3)**2/2)
                u=2.**j+max(lo*u,hi*u)
            assert u<=34
            choices+=1
    print('AN28 streaming levels',count,'worst endpoints',choices)


def corners():
    """AN29. C fixed, a*, b*, joint walls K, four independent holes given core and K."""
    count=0
    rng=np.random.default_rng(88)
    for t in range(12):
        base=rng.integers(1,37,size=(2,2,2,2,2,2))
        interactions=rng.integers(1,113,size=(4,2,2,2))
        mu=np.zeros((2,)*10)
        for x in np.ndindex(mu.shape):
            v=float(base[x[:6]])
            for j in range(4):
                v*=interactions[j,x[j//2],x[2+j],x[6+j]]
            mu[x]=v
        mu/=mu.sum()
        def m(*ids): return mu.sum(axis=tuple(i for i in range(10) if i not in ids),keepdims=True)
        XY=[6,7,8,9]
        I=np.log(m(0,1,*XY)/(m(0,6,7)*m(1,8,9)))
        J=np.log(m(0,1)/(m(0)*m(1)))
        Z=0
        q=[1.,1.]
        for i in range(4):
            j=i//2
            p=m(j,i+6)/m(j)
            q[j]=q[j]*p
            Z=Z+np.log(m(j,i+2,i+6)/(m(j,i+2)*p))
        info=np.log(mu*m(0,1)/(m(0,1,*XY)*m(*range(6))))
        r=np.log(m(0,6,7)/(m(0)*q[0]))
        s=np.log(m(1,8,9)/(m(1)*q[1]))
        close(Z-I+J,info+r+s)
        for obj in [info,r,s]:
            close(np.sum(mu*np.exp(-obj)),1.)
        assert (mu*np.exp((I-J-Z)/2)).sum()<=1+1.e-12
        count+=mu.size
    print('AN29 four separated corners',count)


def fibres():
    """AN30--32,37 on two rows in Z2. Earlier reports fix neither of the new vertices."""
    total=0
    for r in (2,3,4,5):
        paths=list(product((-1,1),repeat=r))
        for signs in paths:
            assert sum(math.prod(p)==math.prod(signs) for p in paths)==2**(r-1)
            frame=set()
            for g in product((-1,1),repeat=r-1):
                h=(1,*g,1)
                frame.add(tuple(h[i]*signs[i]*h[i+1] for i in range(r)))
            assert len(frame)==2**(r-1) and all(math.prod(p)==math.prod(signs) for p in frame)
            total+=len(frame)
        # Two columns are heat-bathed successively; their rows have Wilson-type interactions.
        mat=np.array([[math.prod(4+a*b+2*a for a,b in zip(x,y))*
                       math.prod(3+b for b in y) for y in paths] for x in paths],dtype=float)
        mat/=mat.sum()
        ker0=mat/mat.sum(axis=0,keepdims=True)
        ker1=mat/mat.sum(axis=1,keepdims=True)
        assert np.allclose((ker0@mat.sum(axis=0))@ker1,mat.sum(axis=0))
        idx=np.array([math.prod(row) for row in paths])
        e0=max(abs(idx@ker0))
        e1=max(abs(ker1@idx))
        for z in range(len(paths)):
            pair=ker0[:,z,None]*ker1
            for u,v in product((-1,1),repeat=2):
                f=4*pair[np.ix_(idx==u,idx==v)].sum()
                assert (1-e0)*(1-e1)-1.e-11<=f<=(1+e0)*(1+e1)+1.e-11
                total+=1
        # All tail links have the same x direction. Distinct parallel edges
        # which can share a square differ by one transverse step, hence by color.
        for i,j,y,z in product(range(r),range(r),range(4),range(6)):
            for dy,dz in ((1,0),(-1,0),(0,1),(0,-1)):
                if i==j:
                    assert (y+z)%2!=(((y+dy)%4)+((z+dz)%6))%2
                    total+=1
    print('AN30--32,37 finite columns and color incidences',total)


def margins():
    rng=np.random.default_rng(199)
    count=0
    for _ in range(2000):
        P=rng.normal(size=(7,4))
        P/=np.linalg.norm(P,axis=1)[:,None]
        u=P[6]
        Q=P[0]
        B=P[:6].sum(axis=0)
        r=np.linalg.norm(B)
        h=6-r
        D=1-Q@u
        v=1-Q@(B/r)
        assert r*v<=5*h+1.e-13
        assert r-u@B<=(math.sqrt(6*D)+math.sqrt(5*h))**2+1.e-13
        count+=1
    assert F(11)+2*F(5478,1000)+F(1,100)<22 and F(5478,1000)**2>30
    for rn in (0,1,4,8,16,31):
        for sn in range(rn,32):
            b=rn/32
            q=sn/32
            div=(1+q)/2*math.log((1+q)/(1+b))+(1-q)/2*math.log((1-q)/(1-b))
            assert (q-b)**2/2-1.e-13<=div<=(q-b)**2/(2*(1-q*q))+1.e-13
            assert -(div/2)+(q-b)**2/8<=1.e-13
    print('DRP35 quaternion tests',count,'AN33--36 deterministic binary bounds')


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--lean'])
    bitchecks()
    terms()
    law_checks()
    multilevel()
    rare()
    streaming()
    corners()
    fibres()
    margins()
    if '--lean' in sys.argv: lean()
