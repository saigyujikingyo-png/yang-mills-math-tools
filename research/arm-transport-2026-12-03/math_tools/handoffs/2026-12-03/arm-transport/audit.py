"""Two-sided Wilson seam certificates and independently enumerated path identities."""
from fractions import Fraction as Q
from math import comb
import itertools
import json
import numpy as np

def z(x):
    assert 0<=x<=16
    y=(x/2)**2
    term=total=Q(1)
    for n in range(1,29):
        term*=y/(n*(n+1))
        total+=term
    ratio=y/(29*30)
    return total,total+term*ratio/(1-ratio)

def digits(v,n):
    a=v**n
    # Float arithmetic only chooses the initial guess.
    d=int(-n*np.log10(float(v)))
    assert a*10**d<1<=a*10**(d+1)
    return d

def ordered(L,b,t,k):
    # Independent pointwise certificate using the lower curvature of log z(x)/z(tx)^2.
    t,k=Q(t),Q(k)
    margin=1-t*t/Q(4*128**2)
    target=k*k*z(b)[0]**6*margin/z(t*b)[1]**12
    assert max(z(Q(i,128))[1]/z(t*Q(i,128))[0]**2 for i in range(2049))<target
    w=[None]*L
    w[-1]=Q(1,4)
    for x in range(L-2,1,-1):
        w[x]=(1-w[x+1])/4
    w[0]=(4*(1-w[-1])-(1-w[2]))/15
    w[1]=1-w[-1]-4*w[0]
    assert min(w)>0 and max(w)<=1 and 5*sum(w)==L-Q(1,4)
    load={}
    for o in itertools.product(range(L),repeat=3):
        if not sum(o)%2:continue
        adj=sorted(tuple((o[k]+a*(k==j))%L for k in range(3)) for a in (-1,1) for j in range(3))
        for v in adj[:-1]:load[v]=load.get(v,0)+w[o[0]]
    assert max(load.values())<=1
    e=sum(w)*L**2/2
    assert e==Q((4*L-1)*L**2,40) and 5*e==sum(load.values())
    def up(j,n):
        value=k**(j*e.numerator)
        approx=int(10**(np.log10(float(k))*float(j*e)+n))
        upper=Q(approx+1,10**n)
        assert (upper-Q(1,10**n))**e.denominator<=value<upper**e.denominator
        return f'{approx+1}e-{n}'
    return dict(t=str(t),k=str(k),total=str(e),one=up(1,21 if L==12 else 188),
                two=up(2,39 if L==12 else 373))

def bounds():
    result=[]
    for L,b,t,k,a in [(12,'2.299188','.597','.785','.756561'),
                       (24,'2.510363','.589','.7351','.723724')]:
        b,t,k,a=map(Q,(b,t,k,a))
        assert 6*b<16 and z(b/2)[1]**2<a*z(b)[0]
        slope=k**2*z(b)[0]**6/z(t*b)[1]**12
        worst=Q(0)
        for i in range(2048):
            r=z(Q(i+1,128))[1]/z(t*Q(i,128))[0]**2
            worst=max(worst,r)
        assert worst<slope
        V=L**3
        assert V%12==0
        c=3/((4+6*b)*(3+12*b))
        v=3/(4+6*b)
        args=('.59728','.782264') if L==12 else ('.58886','.732762')
        result.append(dict(L=L,beta=str(b),t=str(t),k=str(k),a=str(a),ordered=ordered(L,b,*args),
                       rational_margin_relative=float(1-worst/slope),
                       tree_exponent=[digits(a,j*(V-1)) for j in [1,2]],
                       odd_exponent=[digits(k,j*V//12) for j in [1,2]],
                       raw_asymptotic_constant=float(Q(3,2)*c*b*b*v*v),
                       ideal_upper_prefactor=float(3*b*V)))
    return result

def finite():
    # Two anchors, probabilities 36/61,25/61 in one orientation, reversed in the other.
    # Keep both half arcs, each of two states. One Gibbs-equivalent update per level.
    results=[]
    for n in (1,2,3,4,5,6):
        pairs=0
        for stay in (Q(0),Q(1,3),Q(1)):
            v2=mx=loss=purity=disagree=Q(0)
            for swap in (False,True):
                pp=[Q(36,61),Q(25,61)]
                if swap:pp.reverse()
                r=pp[0]
                fs=[Q(1,5),Q(4,5)]
                gs=[Q(3,4),Q(1,4)]
                if swap:fs,gs=gs,fs
                # half arcs are independent. By construction sqrt(pp[0]*pp[1])=30/61.
                laws=[[((n-i)*x+i*y)/n for x,y in zip(fs,gs)] for i in range(n+1)]
                paths=[]
                for a in itertools.product(range(2),repeat=n):
                    f=laws[0][a[0]]
                    g=laws[n][a[-1]]
                    for i in range(1,n):
                        f*=stay*(a[i-1]==a[i])+(1-stay)*laws[i][a[i]]
                        g*=stay*(a[i-1]==a[i])+(1-stay)*laws[i][a[i-1]]
                    if not f+g:continue
                    assert f>0 and g>0
                    w=Q(1)
                    for i,x in enumerate(a):w*=laws[i+1][x]/laws[i][x]
                    assert w==g/f
                    paths.append((a[0],a[-1],f,g))
                assert sum(z[2] for z in paths)==sum(z[3] for z in paths)==1
                bins={}
                for x,y in itertools.product(paths,repeat=2):
                    f=r*x[2]*y[2];g=(1-r)*x[3]*y[3]
                    b=(f-g)/(f+g)
                    for sign,key,m in [(1,(x[0],y[0]),f),(-1,(x[1],y[1]),g)]:
                        k=(sign,*key)
                        sa,sb=bins.get(k,(Q(0),Q(0)))
                        bins[k]=sa+m,sb+m*b
                    pairs+=1
                assert sum(s[0] for s in bins.values())==1
                assert sum(s[1] for s in bins.values())==2*r-1
                out=sum(float(t)*((float(u/t)**2+float(u/t)**4)/2) for t,u in bins.values())
                v2+=out/2
                e=sum(np.sqrt(float(z[2]*z[3])) for z in paths)
                A=e*e
                mx+=(1-60*A/61)/2
                purity+=Q(30,61)
                loss+=Q(1,122)
                disagree+=(1-A)/2
            assert abs(mx-float(loss)-float(purity)*disagree)<4e-14
            assert min(v2,mx)>float(loss)-1e-12
            results.append([n,str(stay),float(v2),float(mx)])
        yield n,pairs,results[-3:]

def path_tests():
    # Noncommuting non-reversible sweeps. Reverse scans must use the adjoint.
    rng=np.random.default_rng(0x2f6148)
    wrong=0
    max_error=0.
    num=0
    for levels in (2,3,4,5):
        for trial in range(16):
            v=rng.normal(size=(2,3))
            x=np.linspace(0,1,levels+1)[:,None]
            w=np.exp((1-x)*v[0]+x*v[1])
            u=w/w.sum(1,keepdims=True)
            e=np.sqrt(u)
            S=[None];M=[None];N=[None];rho=0.
            for i in range(1,levels):
                c=np.outer(u[i],u[i])
                skew=np.array([[0,1,-1],[-1,0,1],[1,-1,0]])
                c+=.7*c.min()*skew
                M.append(c/u[i,:,None]);N.append(c.T/u[i,:,None])
                S.append(c/np.outer(e[i],e[i]))
                rho=max(rho,np.linalg.norm(S[-1]-np.outer(e[i],e[i]),2))
            a=bad=0.
            for path in itertools.product(range(3),repeat=levels):
                f=u[0,path[0]];g=h=u[-1,path[-1]]
                for i in range(1,levels):
                    f*=M[i][path[i-1],path[i]]
                    g*=N[i][path[i],path[i-1]]
                    h*=M[i][path[i],path[i-1]]
                R=np.prod([u[i+1,z]/u[i,z] for i,z in enumerate(path)])
                assert abs(R*f-g)<1e-12
                a+=np.sqrt(f*g);bad+=np.sqrt(f*h)
                num+=1
            wrong+=abs(a-bad)>1e-9
            vec=e[0];B=D=0.
            for i in range(levels):
                p=e[i]@e[i+1]
                D+=1-p
                if i:
                    vec=S[i].T@vec
                    g=S[i]@(e[i+1]-p*e[i])
                    G=np.eye(3)-S[i]@S[i].T+np.outer(e[i],e[i])
                    B+=g@np.linalg.solve(G,g)
            max_error=max(max_error,abs(vec@e[-1]-a))
            assert 1-a<=D+np.sqrt(max(0,(1-a*a)*B))+1e-12
            assert 1-a<=(1+rho)/(1-rho)*D+1e-12
            assert D<=(u[-1]-u[0])@(v[1]-v[0])/(4*levels)+2e-13
            assert D<=np.ptp(v[1]-v[0])/(8*levels)+2e-13
    assert wrong>0 and max_error<1e-12
    return dict(paths=num,wrong_reverse_trials=int(wrong),cases=64)

def branches():
    # All four fork sign outcomes, with unequal conditional means. Shared randomness fails.
    n=0
    for means in itertools.product((Q(-1),Q(-1,3),Q(0),Q(1,2),Q(1)),repeat=4):
        def score(v):
            a,b,c,d=v
            return sum(x*y for x,y in itertools.combinations(v,2))/Q(12)+a*b*c*d/Q(2)
        total=Q(0)
        for v in itertools.product((-1,1),repeat=4):
            p=Q(1)
            for a,x in zip(means,v):p*=(1+a*x)/2
            total+=p*score(v)
            n+=1
        assert total==score(means)
    # A balanced hidden label with deterministic global flip is stationary.
    # Sequential labels (+,-,+,-) give +1/3. A common coin choosing exactly one minus
    # gives -1/2, although each marginal is + with probability 3/4.
    assert score([1,1,1,-1])==Q(-1,2)
    return n

if __name__=='__main__':
    print(json.dumps(dict(bounds=bounds(),branches=branches(),
          finite=list(finite()),nonreversible=path_tests()),indent=2))
