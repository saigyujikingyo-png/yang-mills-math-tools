"""DXT and DCP. Finite tables and pools only, without physical simulation."""
import collections
from fractions import Fraction
import itertools
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here / "../../../../VerifiedCore")).resolve()
    release = (root / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libraries = sorted((root / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("Prebuilt Lean libraries required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    path = here / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    print(result.stdout, end="")
    result.check_returncode()
    proofs = re.findall(r"'Fibres233\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Fibres233\.(\w+)' does not depend on any axioms", result.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 67
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)


err=collections.defaultdict(float)
cnt=collections.Counter()
def check(name, x, y, tol=5e-10):
    e=float(np.max(np.abs(np.asarray(x)-np.asarray(y))))
    assert e < tol,(name,e)
    err[name]=max(err[name],e)
    cnt[name]+=1

def leq(name, x, y, tol=5e-10):
    check(name, np.maximum(np.asarray(x)-np.asarray(y),0), 0, tol)

def orth(weights, group):
    _,key=np.unique(group,axis=0,return_inverse=True)
    key=key.ravel()
    R=np.eye(int(max(key)+1))[key]
    root=(np.sqrt(weights)[:,None]*R)/np.sqrt(weights@R)[None,:]
    return root@root.T

def endpoint(p):
    nx,ny=p.shape
    n=p.size
    states=np.array(list(itertools.product(range(nx),range(ny),range(nx),range(ny))))
    N=len(states)
    x,y,z,t=states.T
    A=x*ny+y
    B=x*ny+t
    tau=(B*n+z*ny+y)
    w=p[x,y]*p[z,t]
    mu=np.sqrt(w)
    W=w[tau]/w
    J=np.log(p/np.outer(p.sum(axis=1),p.sum(axis=0))).ravel()
    R=np.outer(p.sum(axis=1),p.sum(axis=0)).ravel()
    p=p.ravel()
    check("DXT4 conditional", np.bincount(A,weights=w*W),R)
    check("DXT4 inverse", np.bincount(B,weights=w*W),p)
    # Uniform marks implement an actual triangular Jacobian on discrete fibres.
    for j in range(n):
        src=np.flatnonzero(A==j)
        dst=np.flatnonzero(B==j)
        dl=w[src]/p[j]
        dr=w[dst]/R[j]
        grid=np.unique(np.r_[0,np.cumsum(dl),np.cumsum(dr),1])
        test=(grid[1:]+grid[:-1])/2
        test=test[(grid[1:]-grid[:-1]>1e-12)]
        I=np.searchsorted(np.cumsum(dl),test)
        K=np.searchsorted(np.cumsum(dr),test)
        check("DXT4 optimal map", (w[dst[K]]/w[src[I]])*(dl[I]/dr[K]),np.exp(-J[j]))
    # Direct sum in orthonormal, sqrt(weight) coordinates.
    VA=mu[:,None]*np.eye(n)[A]
    VB=mu[:,None]*np.eye(n)[B]
    e=np.r_[mu,np.zeros(N)]
    PI=np.concatenate([VA,VB],axis=0)/np.sqrt(p+R)[None,:]
    Q=PI@PI.T
    K=Q[:N,:N]
    check("DXT8 eigenrelation",K@VA,VA*(p/(p+R))[None,:])
    vals,vec=np.linalg.eigh(K)
    law=(vec.T@mu)**2
    for v in (-2,-.5,.2,.6,1.5):
        check("DXT8 strict spectral tail",law[vals>1/(1+math.exp(-v))].sum(),p[J>v].sum())
    sub=np.linalg.eigh(Q)[1][:,:2*N-n]
    L0=np.zeros((2*N,2*N))
    for c in range(4):
        for shift,frozen in ((0,{0,1}),(N,{0,3})):
            sl=slice(shift,shift+N)
            L0[sl,sl]+=np.eye(N) if c in frozen else orth(w,np.delete(states,c,axis=1))
    for C in (.08,.3,1,2,9,55):
        H=lambda u: np.maximum(p-u*R,0).sum()
        F=(p*p/(p+C*R)).sum()
        target=H(C)
        up=w@np.maximum(1-C*W,0)
        leq("DXT4 trial",target,up)
        leq("DXT5 discrepancy",up-target,w@np.abs(W*np.exp(J[A])-1))
        a=1.7
        T=(p[p>C*R]).sum()
        # At exact algebraic ties p/R=C (if present), use the right derivative definition.
        check("DXT6 derivative",H(C)+C*R[p>C*R].sum(),T)
        leq("DXT6 lower",(a*H(C)-H(C*a))/(a-1),T)
        leq("DXT6 upper",T,(a*H(C/a)-H(C))/(a-1))
        PC=np.concatenate([VA,np.sqrt(C)*VB],axis=0)/np.sqrt(p+C*R)[None,:]
        QC=PC@PC.T
        U=np.zeros((2*N,N))
        U[np.arange(N),np.arange(N)]=1/np.sqrt(1+C*W)
        U[N+tau,np.arange(N)]=np.sqrt(C*W/(1+C*W))
        LC=(L0+U@U.T)/5
        vals2,vec2=np.linalg.eigh(LC)
        V=vec2[:,vals2>1-1e-10]
        check("DXT9 fixed projection", V@V.T,QC)
        check("DXT10 weighted projection",e@QC@e,F)
        check("DXT10 resolvent",mu@K@np.linalg.solve(C*np.eye(N)+(1-C)*K,mu),F)
        u=np.minimum(1,C*np.exp(-J[A]))
        v=-np.minimum(C,np.exp(J[B]))
        check("DXT11 hinge", w@(np.maximum(1-u,0)+np.maximum(-v-C,0)),target)
        check("DXT11 hinge annihilator",VA.T@(mu*u)+VB.T@(mu*v),0)
        left=sub[:N,:]
        right=sub[N:,:]
        b=left.T@mu
        M=left.T@left+right.T@right/C
        check("DXT12 full basis",1-b@np.linalg.solve(M,b),F)
        M0=M[:N//2,:N//2]
        b0=b[:N//2]
        leq("DXT12 finite basis",F,1-b0@np.linalg.solve(M0,b0))
        alpha=p/(p+C*R)
        u=1-alpha[A]
        v=-C*alpha[B]
        Mc=w@(v*v)
        for c in (-1,.1,.7,1.2):
            tail=p[J>c].sum()
            leq("DXT13 lower",max(np.sqrt(tail)-np.sqrt(Mc*math.exp(-c)),0)**2,w@((1-u)**2))
            u0=(J[A]<=c).astype(float)
            v0=-np.exp(J[B])*(J[B]<=c)
            check("DXT13 upper",w@((1-u0)**2),tail)
            check("DXT13 annihilator",VA.T@(mu*u0)+VB.T@(mu*v0),0)
            leq("DXT13 budget",w@(v0*v0),math.exp(c))
        a=W/(1+W)
        h=u/a
        diff=v+a*h[tau]
        check("DXT14 divergence term",VB.T@(mu*diff),0)
        check("DXT14 exchange",VA.T@(mu*(a*h))-VB.T@(mu*a*h[tau]),0)

def small_ring(matrices):
    # Eight-site ring per copy. Transfer M_i multiplies spin i and i+1.
    # Two interlaced colour pairs, exactly one edge of each colour per local cell.
    length=8
    n=1<<(2*length)
    inds=np.arange(n,dtype=np.int64)
    x=((inds[:,None]>>np.arange(2*length))&1)
    w=np.ones(n)
    for base in (0,8):
        for j,W in enumerate(matrices):
            w*=W[x[:,base+j],x[:,base+(j+1)%length]]
    w/=w.sum()
    idx=2*x[:,0]+x[:,4]
    idx2=2*x[:,0]+x[:,12]
    p=np.bincount(idx,weights=w)
    ref=np.bincount(idx2,weights=w)
    J=np.log(p/ref)
    hist=(p[J>.01]).sum()
    one=np.ones(n)
    zero=np.zeros(n)
    # Local heat baths for a fixed coordinate.
    incident=[]
    for i in range(16):
        a=inds^(1<<i)
        incident.append((a,w[a]/(w+w[a])))
    def heat(f,sites):
        for i in sites:
            j,frac=incident[i]
            f=f+frac*(f[j]-f)
        return f
    sites=[list(range(c,16,4)) for c in range(4)]
    def H(f,freeze):
        return sum(heat(f,(i for i in S if i not in freeze)) for S in sites)
    for half in (0,1):
        hidden=[2,6,10,14] if half else []
        # In the raw case swap sites 2..5. In the integrated case sites 3..5.
        mask=sum(1<<i for i in range(2+half,6))
        swap=(inds^(inds>>8))&mask
        tau=inds^swap^(swap<<8)
        if half:
            reduced=inds & ~sum(1<<i for i in hidden)
            out=np.bincount(reduced,weights=w,minlength=n)[reduced]
            r=out[tau]/out
            def crossing(left,right):
                M=matrices[left]@matrices[left+1]
                a,b,c,d=x[:,left],x[:,right],x[:,left+8],x[:,right+8]
                return M[a,d]*M[c,b]/(M[a,b]*M[c,d])
            check("DXT16 actual two bridges",r,crossing(1,3)*crossing(5,7))
        else:
            r=w[tau]/w
        integ=lambda f: heat(f,hidden)
        v=r/(1+r)
        def odd(f):
            g=integ(f)
            return (g-r*g[tau])/(1+r)
        def Lminus(f,fr):
            return (odd(f)+H(f,{0,4,12} if fr else set()))/5
        def uc(f,g,C):
            v=(integ(f)+C*r*integ(g)[tau])/(1+C*r)
            return v,v[tau]
        def Lc(vec,fr,C):
            f,g=vec
            u,v=uc(f,g,C)
            return ((u+H(f,{0,4} if fr else set()))/5,
                    (v+H(g,{0,12} if fr else set()))/5)
        Z=odd(one)
        check("DXT19 single odd", w@(Z*Z), 1-2*w@v)
        check("DXT18 idempotent",odd(Z),Z)
        g=(J[idx]>.01).astype(float)-(J[idx2]>.01).astype(float)
        check("DXT19 fixed comparison",Lminus(g,True),g)
        C=3.2
        proj=(p/(p+C*ref))[idx],(p/(p+C*ref))[idx2]
        F=(p*p/(p+C*ref)).sum()
        check("DXT9 frozen ring",Lc(proj,True,C),proj)
        base=one
        baseC=(one,zero)
        fo=uf=base
        fc=ucv=baseC
        for d in range(1,4):
            fo,uf=Lminus(fo,True),Lminus(uf,False)
            fc,ucv=Lc(fc,True,C),Lc(ucv,False,C)
            if d<=2-half:
                check("DXT15 finite travel",fc,ucv)
                check("DXT19 finite travel",fo,uf)
                for s in (.6,1.,1.4):
                    # q(x)=1-s+s*x^d
                    a=1-s+s*uf
                    b,c=1-s+s*ucv[0],s*ucv[1]
                    leq("DXT15 cost",F,w@(b*b+C*c*c))
                    leq("DXT19 cost",hist*(1-math.exp(-.01))**2/(1+math.exp(-.01)),w@(a*a))
                    check("DXT19 conserved overlap",w@(a*g),w@g)

def posterior_counts(n,rho):
    # The sum runs over all binary count tables induced by n true pairs.
    p=(1+rho*np.array([[1.,-1.],[-1.,1.]]))/4
    h=4*p
    eta=.035
    A=h.max()
    target=np.array([2*p[b,i]*p[b,j] for b,i,j in itertools.product(range(2),repeat=3)])
    seq=np.array(list(itertools.product(range(2),repeat=3)))
    b,i,j=seq.T
    batches=[]
    mass=[]
    planted=0.
    brier=0.
    a_eta=0.
    bins=np.arange(n+1)
    lg=np.array([math.lgamma(t+1) for t in range(n+1)])
    # Sum over counts i=#B=1,j=#Y=1 and all feasible k=#(B=Y=1).
    for a in bins:
        for c in bins:
            k=np.arange(max(0,a+c-n),min(a,c)+1)
            cells=np.stack([n-a-c+k,c-k,a-k,k],axis=1).reshape(-1,2,2)
            probs=np.exp(lg[n]-lg[cells].sum(axis=(1,2))+(cells*np.log(p)).sum(axis=(1,2)))
            s=probs.sum()
            if s<1e-235: continue
            m=np.einsum('i,ijk->jk',probs,cells)/s
            nb=np.array([n-a,a])
            ny=np.array([n-c,c])
            den=nb[:,None]*ny[None,:]
            P=m/np.maximum(1.,den)
            fitted=nb[b]/n*m[b,i]*m[b,j]/np.maximum(1.,nb[b]**2)
            batches.append(fitted)
            mass.append(s)
            brier+=s*np.sum(P*P*den)/n
            planted+=np.einsum('i,ijk,jk->',probs,cells,P)/n
            a_eta+=s*np.sum(m*(n*P>h*np.exp(eta)))/n
    batches=np.array(batches)
    mass=np.array(mass)
    check("DXT20 complete count law",mass.sum(),1)
    check("DXT20 row law",batches.sum(axis=1),1)
    check("DXT20 collision",planted,brier)
    d_eta=a_eta+math.exp(eta)*A/n
    leq("DXT20 collision bound",planted,d_eta)
    tv1=np.abs(mass@batches-target).sum()/2
    tv2=np.abs((batches.T*mass)@batches-np.outer(target,target)).sum()/2
    eps1=2*a_eta+3*d_eta+math.expm1(2*eta)
    eps2=4*a_eta+6*d_eta+9/n+math.expm1(4*eta)
    leq("DXT20 TV first",tv1,a_eta+d_eta+math.expm1(eta))
    leq("DXT21 TV first",tv1,eps1)
    leq("DXT21 TV pair",tv2,eps2)
    f=(np.arange(256)[:,None]>>np.arange(8))%2
    second=(batches.T*mass)@batches
    avg=mass@batches
    exact=np.einsum('ij,jk,ik->i',f,second,f)-2*(f@target)*(f@avg)+(f@target)**2
    leq("DXT22 all binary tests",exact,tv2+2*tv1)
    leq("DXT22 proposed bound",exact,eps2+2*eps1)
    print(f"posterior n={n}, rho={rho}, TV1={tv1:.6g}, TV2={tv2:.6g}, eps2={eps2:.6g}, max MSE={exact.max():.6g}")


def frozen_replay(idx, pi, draw, pool, probs, F, U):
    """Compute each conditional transition directly, including the old path.
    The fresh-event measure is independent of the old path. Failure is a
    subprobability kernel. No simulated trajectory enters the check.
    """
    m, N = pool.shape[1:]
    rows = len(idx)
    radix = 1 + int(idx.max())
    powers = radix ** np.arange(m)
    indices = np.zeros(radix**m, dtype=int)
    indices[idx @ powers] = np.arange(rows)
    select = np.arange(m)
    fresh = np.zeros((len(pool), rows))
    for route in product(range(N), repeat=m):
        path = pool[:, select, route]
        np.add.at(fresh, (np.arange(len(pool)), indices[path @ powers]), draw(path))
    check("DCP6 fresh total", fresh.sum(axis=1), F)
    hit = (probs / (F + U)) @ fresh
    rest = np.zeros((rows, rows))
    full = np.zeros_like(rest)
    all_slots = np.concatenate([pool, pool[:, :, :1]], axis=2)
    for i, old in enumerate(idx):
        all_slots[:, :, -1] = old
        legacy = np.zeros_like(fresh)
        for route in product(range(N+1), repeat=m):
            if N in route:
                path = all_slots[:, select, route]
                np.add.at(legacy, (np.arange(len(pool)), indices[path @ powers]), draw(path))
        R = legacy.sum(axis=1)
        leq("DCP6 old bound", R, U)
        full[i] = (probs / (F + R)) @ (fresh + legacy)
        # NPL12 probabilities include the failure probability below.
        fresh_given_fail = F * (U-R) / (U * (F+R))
        old_given_fail = R * (F+U) / (U * (F+R))
        fail = probs * U / (F+U)
        rest[i] = (fail * fresh_given_fail / F) @ fresh + (fail * old_given_fail / R) @ legacy
    rate = hit.sum()
    check("DCP6 mixture", rest + hit, full)
    check("DCP6 conditional invariance", pi @ full, pi)
    check("DCP6 failure mass", rest.sum(axis=1), 1-rate)
    out = np.zeros(rows)
    for steps in range(1, 7):
        out = hit + out @ rest
        leq("DCP6 replay sublaw", out, pi)
        check("DCP6 exact remainder", (pi-out).sum(), (1-rate)**steps)
    # Sum of all success depths, independently of the residual mass formula.
    total = np.linalg.solve(np.eye(rows) - rest.T, hit)
    check("DCP6 infinite replay", total, pi)

def ring(T,m,report_labels,edge_marks,N):
    n=T.shape[0]
    S=T/np.linalg.eigvalsh(T)[-1]
    d=np.diag(S)
    Z=d.sum()
    q=d/Z
    K=S/np.sqrt(d[:,None]*d[None,:])
    mu=np.trace(np.linalg.matrix_power(S,m))/Z**m
    H=1+max(np.max(np.abs(t)) for t in edge_marks)
    masks=list(product([0,1],repeat=m))
    nodes=list(product(*(range(max(r)+1) for r in report_labels)))
    avg=np.zeros(len(masks))
    EP=0
    Ewd=0
    Etrue=0
    Ewt=0
    mass=0
    Epf=0
    for obs in nodes:
        arms=[np.flatnonzero(np.array(r)==b) for r,b in zip(report_labels,obs)]
        den=[q[a].sum() for a in arms]
        base=np.prod(den)/2**m
        idx=np.array(list(product(*arms)))
        pidx=np.prod([q[idx[:,i]]/den[i] for i in range(m)],axis=0)
        pool=np.array(list(product(*(product(a,repeat=N) for a in arms))))
        probs=np.prod([np.prod(q[pool[:,i,:]]/den[i],axis=1) for i in range(m)],axis=0)
        check("independent pools",probs.sum(),1)
        for flags in masks:
            Fs=[K*(1+(2*b-1)*M) for b,M in zip(flags,edge_marks)]
            def path(x):
                return np.prod([f[x[:,i],x[:,(i+1)%m]] for i,f in enumerate(Fs)],axis=0)
            def corr(x):
                return 1+((x@np.arange(1,m+1)+sum(flags))%7)/21
            raw=path(idx)
            eta=pidx@raw
            eta_star=pidx@(raw*corr(idx))
            target=base*eta/mu
            mass+=target
            Etrue+=base*eta_star/mu
            etaJ=[]
            for r,J in enumerate(masks):
                w=np.ones(len(idx))
                for i in range(m):
                    j=(i+1)%m
                    if J[i]==J[j]==0:
                        w*=Fs[i][idx[:,i],idx[:,j]]
                etaJ.append(pidx@w)
                avg[r]+=target*etaJ[-1]/eta
            check("DCP1 pinned mass",eta,etaJ[0])
            wp=[]
            lp=[]
            routes=list(product(range(N),repeat=m))
            for route in routes:
                chosen=pool[:,np.arange(m),route]
                wp.append(path(chosen))
                lp.append(corr(chosen))
            wp=np.array(wp).T
            lp=np.array(lp).T
            F=wp.sum(axis=1)
            U=np.zeros_like(F)
            # Drop each edge incident on the old position, using K f <= H.
            for route in product(range(N+1),repeat=m):
                if N not in route:
                    continue
                w=np.ones(len(pool))
                for i in range(m):
                    j=(i+1)%m
                    if N in (route[i],route[j]):
                        w*=H
                    else:
                        w*=Fs[i][pool[:,i,route[i]],pool[:,j,route[j]]]
                U+=w
            check("DCP8 unstar mean",probs@F/N**m,eta)
            if m <= 3:
                frozen_replay(idx, pidx*raw/eta, path, pool, probs, F, U)
            pN=probs@(F/(F+U))
            budget=(probs@(F*(F+U)))/(N**m*eta)**2
            qbound=0
            m2bound=0
            for J,ej in zip(masks,etaJ):
                s=sum(J)
                qbound+=2**s*(N-1)**(m-s)/N**m*(16*Z**2*H**2)**s*ej/eta
                m2bound+=(N-1)**(m-s)/N**m*H**(2*s)*ej/eta
            leq("DCP4 Cauchy",1/pN,budget)
            leq("DCP4 path expectation",budget,qbound)
            EP+=target/pN
            Epf+=target*budget
            pm=(probs@(F*F))/(N**m*eta)**2
            leq("DCP9 pinned variance",pm,m2bound)
            Ewd+=target*pm
            proposal=probs[:,None]*wp/F[:,None]
            planted=probs[:,None]*wp*lp/(N**m*eta_star)
            W=F[:,None]/N**m*lp
            check("DCP10 path-wise tilting",proposal*W,planted*eta_star)
            check("DCP10 original integral",(proposal*W).sum(),eta_star)
            check("DCP11 reciprocal",(planted*eta_star/W).sum(),1)
            Ewt+=base*eta_star/mu*(proposal*(W/eta_star)**2).sum()
    check("DCP1 all report mass",mass,1)
    check("DCP5 uncut ratio",avg[0],1)
    for J,ej in zip(masks,avg):
        leq("DCP5 cut ratio",ej,Z**(2*sum(J)))
    leq("DCP5 waiting",EP,(1+32*Z**4*H**2/N)**m)
    leq("DCP5 averaged numerator",Epf,(1+32*Z**4*H**2/N)**m)
    leq("DCP9 second moment",Ewd,(1+Z**2*H**2/N)**m)
    leq("DCP11 true moment",Ewt/Etrue,(4/3)**3*(1+Z**2*H**2/N)**m)
    return EP,Ewd

def noisy_conditional(rng):
    p=rng.uniform(.1,1.7,(2,2,2))
    p/=p.sum()
    for b,x,y in product([0,1],repeat=3):
        F=np.array([p[b,x,y],p[b].sum(),p[b,x,:].sum(),p[b,:,y].sum()])
        J=math.log(F[0]*F[1]/(F[2]*F[3]))
        weights=rng.uniform(.001,1,(4,4))
        weights/=weights.sum(axis=1,keepdims=True)
        values=np.exp(rng.uniform(-4,4,(4,4)))
        values*=F[:,None]/(weights*values).sum(axis=1,keepdims=True)
        star=weights*values/F[:,None]
        check("DCP11 star law",star.sum(axis=1),1)
        rows=np.array(list(product(range(4),repeat=4)))
        w0=weights[np.arange(4),rows]
        ws=star[np.arange(4),rows]
        U=values[0,rows[:,0]]*values[1,rows[:,1]]
        V0=values[2,rows[:,2]]*values[3,rows[:,3]]
        positive=np.prod(np.c_[ws[:,:2],w0[:,2:]],axis=1)
        negative=np.prod(np.c_[w0[:,:2],ws[:,2:]],axis=1)
        check("DCP12 inverse positive",(positive*math.exp(J)*V0/U).sum(),1)
        check("DCP12 direct negative",(negative*math.exp(-J)*U/V0).sum(),1)
        u=F[0]*F[1]
        M=(weights*(values/F[:,None])**2).sum(axis=1)
        for C in (.1,.8,1.,2.,9.,120.):
            V=C*V0
            v=C*F[2]*F[3]
            leq("DCP12a upper", u/(u+v), positive@(U/(U+V)))
            leq("DCP12a lower", negative@(U/(U+V)), u/(u+v))
            a=negative@(U/(U+V))
            d=positive@(V/(U+V))
            m0=np.prod(w0,axis=1)@(U*V/(U+V))
            check("DCP13 plus",a,m0/v)
            check("DCP13 minus",d,m0/u)
            check("DCP13 exact coin",a/(a+d),1/(1+C*math.exp(-J)))
            leq("DCP14 mixed Cauchy",u*v/(u*M[0]*M[1]+v*M[2]*M[3]),m0)
            leq("DCP14 expected rounds",2/(a+d),2*M.sum()**2)

def arithmetic_mean_law(n, p, values):
    """DCP15. Enumerate all words and all locations of the planted weight."""
    prob = (1-p, p)
    mean = sum(x*r for x, r in zip(values, prob))
    tilted = [x*r/mean for x, r in zip(values, prob)]
    second = sum(r*(x/mean)**2 for x, r in zip(values, prob))
    assert 1 <= second <= max(values)/mean
    law = collections.defaultdict(lambda: [Fraction(0), Fraction(0)])
    for word in product(range(2), repeat=n):
        avg = sum(values[i] for i in word)/n
        plain = math.prod(prob[i] for i in word)
        star = sum(math.prod(tilted[i] if j == slot else prob[i]
                             for j, i in enumerate(word)) for slot in range(n))/n
        assert star == plain*avg/mean
        law[avg][0] += plain
        law[avg][1] += star
    rows = [(x, *mass) for x, mass in law.items()]
    assert sum(r for _, r, _ in rows) == sum(r for _, _, r in rows) == 1
    assert sum(r*(x/mean)**2 for x, r, _ in rows) == 1+(second-1)/n
    return rows, mean, second

def scheduled_coin():
    """DCP15–17. The acceptance rate changes, the conditional output law stays fixed."""
    Q = Fraction
    biases = (Q(1,3), Q(1,4), Q(1,2), Q(1,5))
    sizes = (1, 2, 4, 8)
    stages = []
    words = 0
    for n in sizes:
        laws, means, moments = zip(*(arithmetic_mean_law(n, p, (Q(1), Q(2+i%2)))
                                     for i, p in enumerate(biases)))
        words += 4*2**n
        stages.append((n, laws, means, sum(moments)))
    crossed = prefixes = 0
    for C in (Q(1,3), Q(1), Q(3)):
        reach, out = Q(1), Q(0)
        rates = set()
        for n, laws, (a,b,c,d), K in stages:
            u, v = a*b, C*c*d
            pos = neg = Q(0)
            for (x,p,P), (y,q,Qy), (z,r,R), (w,s,S) in product(*laws):
                U, V = x*y, C*z*w
                pos += p*q*R*S*U/(U+V)/2
                neg += P*Qy*r*s*V/(U+V)/2
                crossed += 1
            rate = pos+neg
            rates.add(rate)
            assert pos/rate == u/(u+v)
            if n >= K:
                assert rate >= Q(1,8)
            for _ in range(8):
                out += reach*pos
                reach *= 1-rate
                assert out == (1-reach)*u/(u+v)
                prefixes += 1
        assert n >= K and len(rates) == len(sizes)
    print(f"DCP15–16 exact rational words={words}, crossed outcomes={crossed}, prefixes={prefixes}")

def scheduled_cost():
    """DCP17–19. Delay all success until the threshold, then take the minimal rate."""
    Q = Fraction
    rho = Q(7,8)**8
    assert 2*rho < 1
    reports = []
    for j in range(2, 14):
        for K in (Q(2**j), Q(2**j)+Q(1,13)):
            start = next(a for a in itertools.count() if 2**a >= K)
            assert K <= 2**start < 2*K
            reach, star, plain = Q(1), Q(0), Q(0)
            for a in range(start+12):
                n = 2**a
                if a >= start:
                    assert reach == rho**(a-start)
                for _ in range(8):
                    star += reach*2
                    plain += reach*(4*n-2)
                    reach *= Q(1) if n < K else Q(7,8)
            assert star <= 16*(start+1/(1-rho))
            assert plain <= 32*(2**start-1+2**start/(1-2*rho))
            # A deliberately correlated star cost. Its mean alone cannot pay for K copies.
            reports.append((Q(1, 2**j), K, K**2, star, plain))
    mass = sum(r[0] for r in reports)
    def avg(f):
        return sum(p*f(k,t,s,b) for p,k,t,s,b in reports)/mass
    ek, et = avg(lambda k,t,s,b: k), avg(lambda k,t,s,b: t)
    assert avg(lambda k,t,s,b: k*t) > ek*et
    assert avg(lambda k,t,s,b: b+s*t) <= 64*(1+1/(1-2*rho))*ek + 16*(14+1/(1-rho))*et
    print(f"DCP17–19 exact rational correlated reports={len(reports)}")

def positive_brackets():
    """DCP19. Bracket sums before multiplying. Recheck at a finer Taylor order."""
    Q = Fraction
    def bracket(n, C, b):
        eps = Q(1, 2**b)
        ends = []
        for i in range(4):
            lower = upper = Q(0)
            for j in range(n):
                x = Q((3*i+j) % 5, 4)
                coeff = Q(2)**(20*((i+j) % 3-1))
                assert b+1 >= 6*x
                partial = sum(x**k/math.factorial(k) for k in range(b+1))
                lower += coeff*partial
                upper += coeff*(partial+eps)
            assert 0 < lower <= upper <= lower*(1+eps)
            ends.append((lower/n, upper/n))
        s, S = (ends[0][i]*ends[1][i] for i in range(2))
        t, T = (C*ends[2][i]*ends[3][i] for i in range(2))
        lo, hi = s/(s+T), S/(S+t)
        assert hi-lo == (S*T-s*t)/((S+t)*(s+T))
        assert 0 < lo <= hi < 1 and hi-lo <= (1+eps)**4-1 <= 15*eps
        return lo, hi
    cases = 0
    for n, C, b in product((1,2,4,8), (Q(2)**-30,Q(1),Q(2)**30), (5,8,12,19)):
        lo, hi = bracket(n, C, b)
        finer_lo, finer_hi = bracket(n, C, b+6)
        assert lo <= finer_lo <= finer_hi <= hi
        cases += 1
    print(f"DCP19 exact rational bracket comparisons={cases}")

def threshold_and_window():
    # Ties belong to the left derivative, never to the strict upper tail.
    raw = np.array([1., 1., 2., 4.])
    p = raw / raw.sum()
    r = np.full(4, .25)
    for c in p/r:
        t = p[p > c*r].sum()
        check("DXT6 strict tie", np.maximum(p-c*r, 0).sum()+c*r[p > c*r].sum(), t)

    # Bound q by cosh on the increasing region and by the oscillatory
    # envelope elsewhere. The explicit recurrence here uses finite degrees.
    for k in (6, 21, 64, 128):
        for m in (0, k//3, k//2):
            d = max(1, (k-m)//2)
            coeff = np.zeros(d+1)
            coeff[-1] = 1
            for width in (.125, 1, 4, 16):
                delta = width / k**2
                x = np.r_[np.linspace(0, 1-delta, 80), np.linspace(1-delta, 1, 31)]
                poly = np.polynomial.chebyshev.chebval(2*x/(1-delta)-1, coeff)
                values = poly/poly[-1]
                leq("DXT17 unit bound", np.abs(values), 1)
                leq("DXT17 fast bound", values[:80]**2, 4*math.exp(-4*d*math.sqrt(delta)))

    for rho in (.1, .35, .8, .95):
        direct = []
        crossed = []
        prob = lambda x, y: (1+rho*x*y)/4
        for a,b,c,d in product((-1, 1), repeat=4):
            direct.append(prob(a,b)*prob(c,d))
            crossed.append(prob(a,d)*prob(c,b))
        direct = np.array(direct)
        crossed = np.array(crossed)
        h = np.sqrt(direct*crossed).sum()
        assert h < 1
        for n in range(1, 4):
            u = direct
            v = crossed
            for _ in range(n-1):
                u = np.kron(u, direct)
                v = np.kron(v, crossed)
            check("DXT19 false signal affinity", np.sqrt(u*v).sum(), h**n)
            leq("DXT19 false signal energy", (u*v/(u+v)).sum(), h**n)

def main():
    scheduled_coin()
    scheduled_cost()
    positive_brackets()
    threshold_and_window()
    rng = np.random.default_rng(32291)
    for rep in range(30):
        p = np.exp(rng.uniform(-2.2, 2.2, (2+rep%2, 2)))
        endpoint(p/p.sum())
    for _ in range(4):
        small_ring(np.exp(rng.uniform(-1.7, 1.7, (8, 2, 2))))
    for n, rho in [(18, .65), (48, .1), (128, .04), (160, .15)]:
        posterior_counts(n, rho)

    T = np.array([[.8, .2, .1], [.2, 1., .3], [.1, .3, .7]])
    rng = np.random.default_rng(232123)
    for m in (2, 3, 4):
        labels = [[0, 0, 1], [0, 1, 0], [0, 0, 0], [0, 1, 2]][:m]
        marks = [rng.uniform(-.64, .64, (3, 3)) for _ in range(m)]
        for N in (1, 2):
            p, M = ring(T, m, labels, marks, N)
            print(f"nodes={m}, N={N}, mean waiting time={p:.6g}, mean second moment={M:.6g}")
    for _ in range(60):
        noisy_conditional(rng)
    for key in sorted(err):
        print(f"{key:36s} {cnt[key]:6d}  {err[key]:.4g}")
    print("maximum equality residual or positive excess over an upper bound", max(err.values()))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Use check.py [--lean]")
    main()
    if "--lean" in sys.argv:
        lean()
