#!/usr/bin/env python3
"""SM1--SM5 finite algebra/continuous diagnostics; no Gibbs or intervals."""
import itertools,json,math
from pathlib import Path
import numpy as np
import mpmath as mp
import sympy as sy
from scipy.special import roots_jacobi,roots_genlaguerre,roots_legendre,sph_harm_y,ive,logsumexp
mp.mp.dps=70
rng=np.random.default_rng(20261208)
out={"scope":"exact finite rational algebra and deterministic continuous diagnostics; no Gibbs/interval/Lean","status":"RUNNING"}
def check(c,msg):
    if not bool(c):raise AssertionError(msg)
def qmul(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.concatenate(((a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1))[...,None],a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])),axis=-1)
def qcon(a):
    b=np.array(a,copy=True);b[...,1:]*=-1;return b
def unit(x):return x/np.linalg.norm(x,axis=-1,keepdims=True)
def prod(xs):
    q=np.array([1.,0,0,0])
    for x in xs:q=qmul(q,x)
    return q
def constants(L,p=2):
    if L==0:return 1.,1.,1.
    qs=[]
    for ell in range(L+1):
        n=L-ell;C=sy.Matrix(n+1,n+1,lambda i,j:1/(sy.Rational(i+j+ell)+sy.Rational(3,2)))
        inv=C.inv();check(C*inv==sy.eye(n+1),"exact Cauchy inverse");qs.append(float(1/sy.trace(inv)))
    x=sy.Symbol("x");W=sy.Poly(sum((2*l+1)*2**l*sum(x**(2*j+l) for j in range(L-l+1)) for l in range(L+1)),x)
    def integ(Q):return sum(float(v)*math.gamma(int(k[0])+1.5) for k,v in Q.terms())
    zlo=2/(3*math.e);zhi=math.sqrt(math.pi/2);m=math.exp(-1)/zhi*min(qs);M=math.sqrt(2)/zlo*integ(W)
    d=(L+1)*(L+2)*(2*L+3)/6
    return m,M,max((math.e**2*d)**(p-1),math.sqrt(2)/zlo/m**p*integ(W**p))
const={L:constants(L) for L in range(5)}
out["exact_cauchy_inverses"]=sum(L+1 for L in range(1,5))
out["constants_L0_to4"]={str(L):{"m":v[0],"M":v[1],"K2":v[2]} for L,v in const.items()}
def radial(h,n=80):
    if h>=100:
        x,w=roots_genlaguerre(n,.5);mask=x<2*h;x=x[mask];w=w[mask]*np.sqrt(2-x/h);t=1-x/h
    else:
        t,w=roots_jacobi(n,.5,.5);w=w*np.exp(h*(t-1));x=h*(1-t)
    return t,x,w/w.sum()
gc=mc=0;ratios=[]
for L in range(1,5):
    z,wz=roots_legendre(2*L+3);ph=np.arange(4*L+3)*2*np.pi/(4*L+3)
    th=np.arccos(np.repeat(z,len(ph)));phi=np.tile(ph,len(z));wa=np.repeat(wz/2/len(ph),len(ph))
    for h in [1.,2.,8.,32.,128.,1.e4]:
        t,x,wr=radial(h,96);cols=[]
        for ell in range(L+1):
            for aa in range(-ell,ell+1):
                Y=np.sqrt(4*np.pi)*sph_harm_y(ell,aa,th,phi)
                for j in range(L-ell+1):cols.append((x[:,None]**(j+ell/2)*(2-x[:,None]/h)**(ell/2)*Y).ravel())
        V=np.stack(cols,axis=1);w=(wr[:,None]*wa).ravel();G=V.conj().T@(w[:,None]*V);m,M,K=const[L];ev=np.linalg.eigvalsh(G)
        check(ev[0]>=m*(1-1.e-7),"rescaled lower Gram");check(ev[-1]<=M*(1+1.e-7),"rescaled upper Gram");gc+=1
        for k in range(6):
            c=unit(rng.normal(size=V.shape[1])+1j*rng.normal(size=V.shape[1]));v=V@c;e2=float(np.sum(w*abs(v)**2));e4=float(np.sum(w*abs(v)**4))
            check(e4<=K*e2**2*(1+1.e-8),"uniform moment");ratios.append(e4/e2**2);mc+=1
out["rescaled_full_angular_gram_cases"]=gc;out["interfering_complex_source_cases"]=mc;out["observed_L4_ratios_min_max"]=[min(ratios),max(ratios)]
for h1,h2 in [(0,0),(1,4),(16,32),(128,1.e4)]:
    t1,_,w1=radial(h1,128);t2,_,w2=radial(h2,128);a,b=np.meshgrid(t1,t2,indexing="ij");w=(w1[:,None]*w2).ravel()
    Phi=np.array([np.ones_like(a),a,b,a*b]).reshape(4,-1).T
    for j in range(8):
        f=Phi@rng.normal(size=4);e2=np.sum(w*f*f);e4=np.sum(w*f**4);check(e4<=const[1][2]**2*e2**2,"private product")
out["private_joint_source_checks"]=32
def radmp(h,k,minus=False):
    h=mp.mpf(h);end=2*h;br=sorted(set([mp.mpf(0),end]+[mp.mpf(z) for z in [1,4,16,64,256] if z<end]))
    den=mp.quad(lambda x:mp.exp(-x)*mp.sqrt(x)*mp.sqrt(2-x/h),br)
    num=mp.quad(lambda x:mp.exp(-x)*mp.sqrt(x)*mp.sqrt(2-x/h)*((2-x/h) if minus else x/h)**k,br)
    return num/den
mix=[]
for L in [1,2]:
    asym=mp.mpf(2)**(4*L)/(mp.gamma(2*L+mp.mpf('1.5'))/mp.gamma(mp.mpf('1.5'))+mp.mpf(2)**(2*L))**2
    for h in [8,32,128,1024,10000]:
        eps=mp.mpf(h)**(-2*L);e2=(1-eps)*radmp(h,2*L)+eps*radmp(h,2*L,True);e4=(1-eps)*radmp(h,4*L)+eps*radmp(h,4*L,True)
        ratio=e4/e2**2;rel=ratio/(asym*mp.mpf(h)**(2*L))
        if h==10000:check(abs(rel-1)<mp.mpf('.003'),"mixture asymptotic")
        mix.append({"L":L,"beta":h,"ratio":str(ratio),"scaled_relative_to_limit":str(rel)})
out["class_mixture_moments"]=mix
def lattice(N):
    cc=list(itertools.product(*(range(n) for n in N)));ii={x:i for i,x in enumerate(cc)}
    def sh(x,m,d=1):
        y=list(x);y[m]=(y[m]+d)%N[m];return tuple(y)
    ff=[];dd=[]
    for x in cc:
        for mu,nu in itertools.combinations(range(4),2):
            ff.append([4*ii[x]+mu,4*ii[sh(x,mu)]+nu,4*ii[sh(x,nu)]+mu,4*ii[x]+nu]);dd.append((x,mu,nu))
    return cc,ii,sh,np.array(ff),dd
def traces(U,ff):return qmul(qmul(U[ff[:,0]],U[ff[:,1]]),qmul(qcon(U[ff[:,2]]),qcon(U[ff[:,3]])))[:,0]
N=(8,8,4,4);cc,ii,sh,ff,dd=lattice(N);x=(0,0,3,3);e=4*ii[x]+2
target=np.array([mu==2 and nu==3 and y[2]==3 and y[3]==3 for y,mu,nu in dd]);te=np.flatnonzero(target&np.any(ff==e,axis=1));check(len(te)==1,"one target face")
staples=[(0,1,[1,0,0,0]),(0,-1,[-.5,math.sqrt(3)/2,0,0]),(1,1,[-.5,-math.sqrt(3)/2,0,0]),(1,-1,[0,0,1,0]),(3,-1,[0,0,-1,0])]
geomerr=0.;tunings=[]
for L,h in [(1,8),(1,128),(2,32)]:
    U=np.tile([1.,0,0,0],(4*len(cc),1));fixed=[]
    for mu,d,v in staples:U[4*ii[sh(x,mu,d)]+2]=v;fixed.append(sh(x,mu,d))
    eps=h**(-2*L);C=math.log((1-eps)/eps)/(2*h);r=C/59
    for i in np.flatnonzero(target):
        y=dd[i][0]
        if y!=x and y not in fixed:U[4*ii[y]+2]=[r,0,0,math.sqrt(1-r*r)]
    tr=traces(U,ff);actualC=float(tr[target].sum()-tr[te[0]]);check(abs(actualC-C)<1.e-12,"all target traces")
    baseline={s:h*np.sum(tr*np.where(target,s,1)) for s in [1,-1]}
    for u in unit(rng.normal(size=(12,4))):
        U[e]=u;tr2=traces(U,ff)
        for s in [1,-1]:
            action=h*np.sum(tr2*np.where(target,s,1));err=abs(action-baseline[s]-s*h*(u[0]-1));geomerr=max(geomerr,err);check(err<1.e-8,"full Wilson action")
    tunings.append({"L":L,"beta":h,"C":C,"posterior_minus":1/(1+math.exp(2*h*actualC))})
out["original_mixture_embedding"]={"faces":len(ff),"action_checks":72,"max_absolute_action_error":geomerr,"posteriors":tunings}
def critical_loop(a,s):
    u=unit(a.copy())
    def grad(v,i):return s*qcon(prod([v[j] for j in list(range(i+1,4))+list(range(i))]))
    for n in range(150):
        v=unit(np.array([a[i]+grad(u,i) for i in range(4)]))
        if np.max(np.linalg.norm(v-u,axis=1))<1.e-14:break
        u=v
    u=v;H=np.array([a[i]+grad(u,i) for i in range(4)])
    return u,np.linalg.norm(H,axis=1),n+1
def loopS(u,a,s):return s*prod(u)[0]+np.sum(a*u)
lc=0;mv=0.;mi=0
for case in range(48):
    sig=.2 if case%2 else .5;a=unit(rng.normal(size=(4,4)))*rng.uniform(4+sig,5,size=(4,1));s=1 if case%2 else -1
    u,h,it=critical_loop(a,s);mi=max(mi,it);check(np.min(h)>=3+sig-1.e-12,"fixed point lower fields")
    for j in range(80):
        v=unit(rng.normal(size=(4,4))) if j%2 else unit(u+.15*rng.normal(size=(4,4)))
        delta=1-np.sum(u*v,axis=1);diff=loopS(v,a,s)-loopS(u,a,s);rem=diff+np.dot(h,delta);violation=abs(rem)-3*np.sum(delta);mv=max(mv,violation)
        check(violation<1.e-11,"quartic remainder");check(diff<=-sig*np.sum(delta)+1.e-11,"unique max");lc+=1
out["nonabelian_loop_frame"]={"frames":48,"remainder_cases":lc,"max_iterations":mi,"max_bound_violation":mv}
fc=0;ae=0.
for NN in [(4,4,4,4),(4,6,4,4)]:
    cc,ii,ss,ff,dd=lattice(NN);U=unit(rng.normal(size=(4*len(cc),4)))
    for mu,nu in [(0,1),(2,3),(0,3)]:
        y=(0,0,0,0);central=dd.index((y,mu,nu));edges=ff[central];orient=[1,1,-1,-1]
        hits=np.sum(np.isin(ff,edges),axis=1);fc+=len(ff)
        check(np.sum(hits>0)==21 and np.sum(hits==1)==20 and np.sum(hits==4)==1,"21 faces")
        ext=np.flatnonzero(hits==1);a=[]
        for edge,o in zip(edges,orient):
            local=np.array([f for f in ext if edge in ff[f]]);check(len(local)==5,"five external staples");coef=[]
            for j in range(4):
                q=np.eye(4)[j];U[edge]=q if o==1 else qcon(q);coef.append(float(traces(U,ff[local]).sum()))
            a.append(coef)
        a=np.array(a)
        for z in range(8):
            v=unit(rng.normal(size=(4,4)))
            for edge,o,q in zip(edges,orient,v):U[edge]=q if o==1 else qcon(q)
            tr=traces(U,ff);err=abs(tr[hits>0].sum()-loopS(v,a,1));ae=max(ae,err);check(err<1.e-11,"21-face full action")
            for i,edge in enumerate(edges):
                local=np.array([f for f in ext if edge in ff[f]])
                check(np.linalg.norm(a[i])+1.e-12>=5-np.sum(1-tr[local]),"energy implication")
out["original_loop_geometry"]={"faces_checked":fc,"full_actions":48,"max_absolute_error":ae}
def logF(h):
    h=np.asarray(h);return np.log(2*ive(1,h)/h)+h
z,wz=roots_legendre(12);ph=np.arange(25)*2*np.pi/25
om=np.stack([np.repeat(np.sqrt(1-z*z),len(ph))*np.cos(np.tile(ph,len(z))),np.repeat(np.sqrt(1-z*z),len(ph))*np.sin(np.tile(ph,len(z))),np.repeat(z,len(ph))],axis=1);wa=np.repeat(wz/2/len(ph),len(ph))
dom=[]
for beta,angle in [(1,0),(1,.7),(2,1.4),(4,.4)]:
    a=np.array([4.6*beta,0,0,0]);b=4.3*beta*np.array([math.cos(angle),math.sin(angle),0,0]);u=unit(a);v=unit(b)
    for _ in range(80):u,v=unit(a+beta*v),unit(b+beta*u)
    h=np.array([np.linalg.norm(a+beta*v),np.linalg.norm(b+beta*u)]);t,wt=roots_jacobi(128,.5,.5);wt/=wt.sum()
    points=np.concatenate([np.repeat(t,len(om))[:,None],(np.sqrt(1-t*t)[:,None,None]*om).reshape(-1,3)],axis=1);w=(wt[:,None]*wa).ravel()
    logZ=logsumexp(np.log(w)+points@a+logF(np.linalg.norm(b+beta*points,axis=1)));Sstar=beta*np.dot(u,v)+np.dot(a,u)+np.dot(b,v)
    logR=logZ-Sstar-np.sum(logF(h)-h);lo=1.5*np.sum(np.log(h/(h+beta)));hi=1.5*np.sum(np.log(h/(h-beta)))
    check(lo-1.e-9<=logR<=hi+1.e-9,"actual domino normalization")
    for _ in range(100):
        uv=unit(rng.normal(size=(2,4)));de=np.array([1-np.dot(uv[0],u),1-np.dot(uv[1],v)])
        dS=beta*np.dot(*uv)+np.dot(a,uv[0])+np.dot(b,uv[1])-Sstar
        check(abs(dS+np.dot(h,de))<=beta*de.sum()+1.e-11,"domino remainder")
    dom.append({"beta":beta,"angle":angle,"log_R":float(logR),"proven_interval":[float(lo),float(hi)]})
out["correlated_domino_normalizations"]=dom;out["domino_remainder_checks"]=400
out["status"]="PASS"
Path(__file__).with_name("checks.json").write_text(json.dumps(out,indent=2)+"\n")
print(json.dumps(out,indent=2))
