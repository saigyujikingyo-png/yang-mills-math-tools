"""Algebraic and numerical controls separate from the thermal measurements."""
from fractions import Fraction as F
from itertools import product,combinations
import numpy as np
import math,json
import orbit
from orbit import mul,inv,HERE
I=np.array([1.,0,0,0])

def rational():
    assert F(1,3)*(1+F(4,3)*F(22,7)**2)<F(19,4)
    assert F(99,70)**2>2 and 12+8*F(99,70)<F(70,3)
    assert F(4261,1000)**2>F(490,27)
    D=((3*F(99,70)+F(4261,1000))**2+F(19,4)*F(70,3)/16)/2
    assert D<40
    assert F(3,4*99)<F(76,10000)
    c=12*F(76,100)*F(161,4)
    assert 4*(400*22-23*c)>22 and 400>c
    assert 4*(385*22-23*c)==F(2716,25)>22 and 385>c
    assert 12*F(161,4)*8*2**2*100<2**(770*2**5)
    for R in range(2,1025):
        t=np.arange(1,R)/R
        s=(t*t+2-np.sin(2*np.pi*t)/(np.pi*t)).sum()/3
        assert s<=7*R/9
        assert 8*np.sin(np.pi/(2*R))**2+1e-14>=16/R**2
    return {"D0_cap":str(D),"pressure":str(c),"cut_sums":1023}

def quat(rng,shape=()):
    y=rng.standard_normal((*shape,4))
    return y/np.linalg.norm(y,axis=-1,keepdims=True)
def matrix(x):
    w,i,j,k=np.moveaxis(x,-1,0)
    return np.stack((w+1j*i,j+1j*k,-j+1j*k,w-1j*i),axis=-1).reshape(*x.shape[:-1],2,2)

def geometry(R):
    vertices=list(product(range(R+1),repeat=3))
    wall=lambda x:0 in x or R in x
    shift=lambda x,d:tuple(q+(a==d) for a,q in enumerate(x))
    edges=[(u,shift(u,d)) for u in vertices for d in range(3) if u[d]<R]
    moving=[(u,v) for u,v in edges if not(wall(u) and wall(v))]
    assert len(moving)==3*R*(R-1)**2
    return vertices,edges,moving,wall,shift
def dot(a,b):return float(a@b)
def act(g,x):return {(u,v):mul(mul(g[u],z),inv(g[v])) for (u,v),z in x.items()}
def power(q,t):
    if np.linalg.norm(q[1:])<1e-14:
        assert q[0]>0
        return I.copy()
    a=t*math.atan2(np.linalg.norm(q[1:]),q[0])
    return np.r_[math.cos(a),math.sin(a)*q[1:]/np.linalg.norm(q[1:])]
def cost(edges,x,y,g):return math.fsum(1-dot(x[u,v],mul(mul(g[u],y[u,v]),inv(g[v]))) for u,v in edges)
def energy(R,x):
    vertices,edges,moving,wall,shift=geometry(R)
    v=np.zeros((R+1,3))
    for u in vertices:
        for i,j in combinations(range(3),2):
            if u[i]>=R or u[j]>=R:continue
            a,b=shift(u,i),shift(u,j)
            w=shift(a,j)
            v[u[0],i+j-1]+=1-dot(mul(x[u,a],x[a,w]),mul(x[u,b],x[b,w]))
    return v

def aligned(R,x,y,p):
    vertices,edges,moving,wall,shift=geometry(R)
    if energy(R,x).sum()>energy(R,y).sum():x,y=y,x
    i=int(np.argmin(energy(R,x)[:,2]))
    G={(i,0,0):I}
    for z in range(R+1):
        if z:
            v=(i,0,z-1);u=shift(v,2)
            G[u]=mul(G[v],x[v,u])
        for j in range(1,R+1):
            v=(i,j-1,z);u=shift(v,1)
            G[u]=mul(G[v],x[v,u])
    for j,z in product(range(R+1),repeat=2):
        for k in range(i,R):
            v=(k,j,z);u=shift(v,0)
            G[u]=mul(G[v],x[v,u])
        for k in range(i,0,-1):
            v=(k,j,z);u=(k-1,j,z)
            G[u]=mul(G[v],inv(x[u,v]))
    x,y=act(G,x),act(G,y)
    E=energy(R,x).sum()+energy(R,y).sum()
    for k in range(R+1):
        e=sum(np.sum((x[u,v]-I)**2) for u,v in edges if u[0]==v[0]==k)
        assert e<=2*R*E+1e-9
    C={}
    for j,z in product(range(R+1),repeat=2):
        row=[I]
        for k in range(R):row.append(mul(row[-1],y[(k,j,z),(k+1,j,z)]))
        h=inv(row[-1])
        for k,r in enumerate(row):
            t=k/R
            q=mul(mul(p,power(mul(inv(p),h),t)),inv(mul(p,power(inv(p),t))))
            C[k,j,z]=mul(q,r)
    assert max(np.linalg.norm(C[u]-I) for u in vertices if wall(u))<1e-11
    d=cost(edges,x,y,C)
    assert d<=40*R*R*E+1e-10
    return d/(R*R*E)

def gauge():
    rng=np.random.default_rng(228234)
    count=0;dmax=err=wrong=0.
    for R in range(2,6):
        vertices,edges,moving,wall,shift=geometry(R)
        for trial in range(4):
            x,a,y,b=[{e:quat(rng) for e in edges} for _ in range(4)]
            for e in edges:
                if e not in moving:a[e]=x[e];b[e]=y[e]
            dmax=max(dmax,aligned(R,x,a,quat(rng)))
            g={v:quat(rng) for v in vertices}
            H,L=[{v:I if wall(v) else quat(rng) for v in vertices} for _ in range(2)]
            x1,y1=act(H,x),act(L,y)
            G={v:mul(mul(H[v],g[v]),inv(L[v])) for v in vertices}
            orig=cost(moving,x,y,g)
            assert abs(cost(moving,x1,y1,G)-orig)<1e-10
            wrong=max(wrong,abs(cost(moving,x1,y1,g)-orig))
            if R!=2:continue
            u=(1,1,1)
            def integ(f,h):
                # Four basis values give the one-site linear field. Check intercept separately.
                t=np.array([6-cost(moving,f,h,{**g,u:e}) for e in np.eye(4)])
                assert abs(orig-6+dot(t,g[u]))<1e-12 if f is x and h is y else True
                r=orbit.BETA*np.linalg.norm(t)
                angles=np.pi*np.arange(1,97)/97
                quad=2/97*np.sum(np.sin(angles)**2*np.exp(r*np.cos(angles)))
                z=sum((r*r/4)**j/(math.factorial(j)*math.factorial(j+1)) for j in range(56))
                assert abs(quad/z-1)<1e-12
                return math.log(z)-6*orbit.BETA
            J=(integ(x,y)+integ(a,b)-integ(x,b)-integ(a,y))/2
            err=max(err,abs(integ(x1,y1)-integ(x,y)))
            assert abs(J)<=orbit.BETA*41*R*R*(energy(R,x).sum()+energy(R,a).sum())+1e-12
            count+=1
    assert err<1e-11 and wrong>1
    return {"curved":16,"one_site_cases":count,"fixed_g_failure_larger_than":int(wrong),
            "largest_observed_D_ratio":round(dmax,9)}

def controls():
    # Unequal likelihood of the antipodal orientations makes pinning then centering invalid.
    w=np.log([1.,1999.,1.,1999.,1.,1999.,1.,1999.])
    exact=F(4*1999,2000**2)
    assert exact==F(1999,1000000)
    lo,hi=orbit.log_bracket(w)
    assert lo<=math.log10(float(exact))<=hi+1e-12
    rng=np.random.default_rng(83364)
    trials=0
    for k in (3,4):
        n=1<<k
        G=np.vstack((np.eye(n//2),-np.eye(n//2)[::-1]))
        for _ in range(80):
            w=rng.uniform(-4,4,n);q=np.exp(w)
            H=G.T@(q[:,None]*G)
            S=np.zeros_like(H)
            for i in range(n):
                for j in range(k):
                    v=i^(1<<j)
                    if v<i:continue
                    l=G[i]-G[v]
                    S+=q[i]*q[v]/(q[i]+q[v])*np.outer(l,l)
            W=1/np.sqrt(np.diag(H))
            lam=np.linalg.eigvalsh(W[:,None]*S*W)[0]
            lo,hi=orbit.log_bracket(w)
            assert lo<=math.log10(lam)+1e-9 and math.log10(lam)<=hi+1e-9 and lam<=1+1e-9
            trials+=1
    return {"generalized_pencils":trials,"pinning_correct":str(exact),"incorrect_recentered":"1"}

def exact_pairs():
    # Genuine comparison over all original pairs. Fraction arithmetic keeps even rare pairs.
    k=3
    pts=list(product(range(2),repeat=k+1))
    swap=lambda t,i:t[:i]+(1-t[i],)+t[i+1:]
    def sw(x,y,j):return tuple((y[i] if j>>i&1 else x[i]) for i in range(k+1))
    results=[]
    for b in (1,2,13,197):
        m={x:b**(int(x[0]==x[3])+int(x[1]==x[2])) for x in pts}
        Z=sum(m.values())
        def f(x):return (-1)**x[0]+3*x[1]-2*x[0]*x[2]
        vari=F(sum(m[x]*f(x)**2 for x in pts),Z)-F(sum(m[x]*f(x) for x in pts),Z)**2
        B=sum(F(m[x]*m[swap(x,j)]*(f(x)-f(swap(x,j)))**2,
                  2*Z*(m[x]+m[swap(x,j)])) for x in pts for j in range(k))
        R=F(0);V=F(0)
        for x,y in product(pts,repeat=2):
            a=[sw(x,y,i) for i in range(1<<k)]
            w=[m[u]*m[sw(y,x,i)] for i,u in enumerate(a)]
            h=[F(f(u)-f(sw(y,x,i)),2) for i,u in enumerate(a)]
            d=sum(F(w[i]*w[i^(1<<j)],w[i]+w[i^(1<<j)])*(h[i]-h[i^(1<<j)])**2
                  for i in range(1<<k) for j in range(k) if not (i>>j&1))
            R+=F(2*m[x]*m[y],Z*Z*sum(w))*d
            V+=F(2*m[x]*m[y],Z*Z*sum(w))*sum(p*t*t for p,t in zip(w,h))
        assert 0<R<=B and V==vari
        results.append([str(B),str(R),str(V)])
    return results

def fixture():
    # Check every action of one pair per geometry by independent 2x2 complex traces.
    nr=0
    with np.load(HERE/"strips.npz",allow_pickle=False) as raw:
        report=json.loads((HERE/"orbits.json").read_text())
        for key,v in report.items():
            l,r,mode=key.split("-");L,r=int(l),int(r)
            k,g=orbit.geometry(L,r)
            x,y=raw[f"links{L}"][:2,4-r:5+r]
            if mode!="raw":x,y=(orbit.tree(z,mode=="forest") for z in (x,y))
            a0,b0=matrix(x),matrix(y)
            def trace_plaquettes(a):
                total=0
                for i,j in combinations(range(4),2):
                    left=a[...,i,:,:]@np.roll(a[...,j,:,:],-1,axis=(0,3,2,1)[i])
                    right=a[...,j,:,:]@np.roll(a[...,i,:,:],-1,axis=(0,3,2,1)[j])
                    val=(left*right.conjugate()).sum(axis=(-2,-1)).real/2
                    total+=val[0 if i==0 else 1:-1].sum()
                return total
            ws=[]
            for j in range(1<<k):
                s=((j>>g)&1)[...,None,None]
                ws.append(orbit.BETA*(trace_plaquettes(np.where(s,b0,a0))+trace_plaquettes(np.where(s,a0,b0))))
                nr+=1
            assert np.max(abs(np.array(ws)-ws[0]-v["relative_log_weights"][0]))<5.1e-7
    return nr

def run():
    return {"gauge":gauge(),"rational":rational(),"control":controls(),"two_copy":exact_pairs()}
if __name__=="__main__":print(json.dumps(run(),indent=2,sort_keys=True))
