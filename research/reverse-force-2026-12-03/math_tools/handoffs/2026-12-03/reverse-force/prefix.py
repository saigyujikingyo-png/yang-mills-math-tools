"""Finite correlated circular variables and two conditionally independent arms."""
import numpy as np
import itertools,json,math
from fractions import Fraction as F

def approx(x,y):np.testing.assert_allclose(x,y,rtol=2e-10,atol=3e-12)
def run(M):
    # Last two variables are the observed positive and reflected insertions.
    states=np.array(list(itertools.product((-1,1),repeat=M+2)),float)
    X=states[:,:M];plus,minus=states[:,-2:].T
    field=(3*X[:,0]-2*X[:,1]+X[:,2]+X[:,0]*X[:,1]*X[:,2])/10
    prob=np.prod(1+.27*X*np.roll(X,1,axis=1),axis=1)
    prob*=(1+field*plus)*(1+field*minus)
    prob/=sum(prob)
    dot=lambda x,y:float((prob*x)@y)
    sq=lambda x:dot(x,x)
    def cond(cols):
        lab=np.zeros(len(X),int)
        for i in sorted(cols):lab=2*lab+(states[:,i]>0)
        mask=(lab[:,None]==lab[None,:])*prob[None,:]
        return mask/mask.sum(axis=1)[:,None]
    z=cond(range(M));m=z@plus
    D=sq(m)
    approx(m,field);approx(dot(plus,minus),D);approx(prob@m,0)
    allcols=set(range(M+2))
    updates=[cond(allcols-{i}) for i in range(M+2)]
    increments=np.zeros(M);Gedge=np.zeros(M)
    for i in range(M):
        A=set();old=0
        for j in range(M):
            l=(i+j)%M;Gedge[l]+=old/M
            A.add(l)
            now=sq(cond(A)@m)
            increments[l]+=(now-old)/(M*D);old=now
    approx(sum(increments),1)
    count=0;trials=0;strict=0;maxgain=0;best=0
    for start in range(M):
        for k in range(1,M):
            B={(start+j)%M for j in range(k)}
            cover=sum(increments[list(B)])
            approx(cover,k/M+(Gedge[(start+k)%M]-Gedge[start])/D)
            moved=np.roll(X,k,axis=1)
            mk=(3*moved[:,0]-2*moved[:,1]+moved[:,2]+moved[:,0]*moved[:,1]*moved[:,2])/10
            assert (cover-k/M)**2+(dot(m,mk)/D)**2<1+1e-11
            Vtotal=0
            for i in range(M):
                if i in B and i!=start:continue
                A={(i+j)%M for j in range((start-i)%M)}
                P,Q=cond(A),cond(A|B)
                a=P@m;v=Q@m-a;V=sq(v)
                Vtotal+=V/(M*D)
                K=np.eye(len(X))
                for j in sorted(allcols-A):
                    K=K@updates[j]
                approx(P@K,P)
                for c in (0.,.3,-.8):
                    g=v+c*a
                    G=sq(g)
                    if G<1e-14:continue
                    response=dot(plus,g)
                    approx(response,dot(m,g))
                    # Fix w(1)=1, signed weights at two depths.
                    apply=lambda f:1.25*K@(K@f)-.25*K@f
                    H=sq(apply(g))
                    assert H>=sq(P@g)-1e-12
                    H=min(H,G)
                    x=min(1,abs(response)/math.sqrt(D*G));u=math.sqrt(H/G)
                    bound=max(0,x*math.sqrt(1-u*u)-u*math.sqrt(1-x*x))**2
                    assert bound<=V/D+1e-11
                    best=max(best,bound)
                    strict+=int(bound>1e-6)
                    if 0<u<x<1 and 1-x>1e-12:
                        aa=math.sqrt(1-x*x)/(u*math.sqrt(bound))
                        optimal=x*x*(1-u*u)/(1+aa*u*u)-(1-x*x)/aa
                        approx(bound,optimal)
                    for t,r in ((.125,1.),(.5,-.25),(.8,.5)):
                        linear=(2*r*response-r*r*G-t*D-(1/t-1)*r*r*H)/(1-t)
                        corr=2*r*response-r*r*G-sq(apply(t*plus+r*g))/(t*(t+2))
                        assert max(linear,corr)<=V+2e-12
                        maxgain=max(maxgain,corr/D)
                        trials+=1
                    # Independent starts would give only (E g)^2.
                    assert dot(g,np.ones_like(m))**2<=sq(P@g)+1e-12
            assert Vtotal<=cover+1e-10 and cover<=Vtotal+(k-1)/M+1e-10
            count+=1
    assert strict>0 and maxgain>0
    return dict(bands=count,linear_pairs=trials,positive_angles=strict,
                max_angle=round(best,8),max_joint=round(maxgain,8))

def anchor():
    checks=0
    for j in range(1,10):
        prob=F(j,10)
        # a stationary retain-or-refresh chain, signed score and fixed drift
        for z in (F(1,2),F(-7,4)):
            mean=prob*2-(1-prob)*3
            var=25*prob*(1-prob)
            prev=None
            for n in range(12):
                c=F(2,3)**n
                raw=sum(p*(z-2*(c*x+(1-c)*mean))**2
                        for p,x in [(prob,2),(1-prob,-3)])
                assert raw==(z-2*mean)**2+4*c*c*var
                if prev is not None:assert raw<=prev
                prev=raw;checks+=1
    return checks

if __name__=='__main__':
    print(json.dumps(dict(circles=[run(m) for m in (4,5,6)],
                          signed_anchors=anchor(),wrong_start={'P_g_squared':1,'two_means':0}),
                     indent=2,sort_keys=True))
