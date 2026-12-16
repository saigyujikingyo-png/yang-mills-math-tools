"""Finite checks for CT/LO. Run with Python 3 and NumPy. No production Wilson data."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import exp, log, sqrt, cos, pi, sin
import numpy as np
import sys
from pathlib import Path

counts = Counter()
error = 0.0


def test(tag, a, b=0, eq=False, exact=False):
    global error
    counts[tag] += 1
    diff = abs(a-b) if eq else max(a-b, 0)
    if exact:
        assert diff == 0, (tag, a, b)
    else:
        err = float(diff / max(1, abs(a), abs(b)))
        error = max(error, err)
        assert err < 4e-10, (tag, err, a, b)


def same(tag, a, b):
    test(tag, a, b, True)


def nuc(a):
    return np.linalg.svd(a, compute_uv=False).sum()


def op(a):
    return np.linalg.norm(a, 2)


def arr(a):
    return np.asarray(a, dtype=float)


def shifted(perm, x):
    return x[np.ix_(perm, perm)]


def heat(n, r, seed):
    # Nonuniform vacuum. The permutation on each free orbit is regular.
    rng = np.random.default_rng(seed)
    W = rng.uniform(0., .6, (n*r, n*r))**5
    W += W.T
    pp = np.arange(n*r).reshape(n,r)
    A = np.zeros_like(W)
    perms = [np.roll(pp, j, axis=1).ravel() for j in range(r)]
    for perm in perms:
        A += shifted(perm, W) / r
    A += np.diag(np.repeat(rng.uniform(.80, 1., n), r))
    # A is PD by diagonal dominance; preserve cluster for mark tests.
    assert np.all(np.linalg.eigvalsh(A)>0)
    return A/np.linalg.eigvalsh(A)[-1], perms


def cut_checks():
    nontrivial = 0
    max_ratio = 0.
    for r, seed, R in product((2, 3, 4), range(1,7), (16, 21)):
        t, perms = heat(3, r, seed+100*r)
        n = len(t)
        one = np.eye(n)
        mp = np.linalg.matrix_power
        pi0 = sum(one[:,g] for g in perms) / r
        p = one-pi0
        K = [mp(t, j) for j in range(2*R+1)]
        M = [np.trace(p @ a) for a in K]
        h = [np.trace(a) for a in K]
        E = -np.log(np.linalg.eigvalsh(t))
        H = (np.linalg.eigh(t)[1]*E) @ np.linalg.eigh(t)[1].T
        q = exp(-1/R)
        V = (1-q)*np.linalg.inv(one-q*t)
        B = V @ abs(t @ p)
        w = V @ np.sqrt(np.diag(K[R])/h[R])
        b = (B @ (B.T @ w)) / w
        assert np.max(b) / np.min(b)>1.00003
        def cl(i):
            return 2*np.trace(p @ K[i-2] @ mp(one+R*H,2))
        for frac in (.15,.55,.93):
            lv = np.quantile(b.reshape(3,r).mean(axis=1), frac)
            s = np.diag((b>lv)*1.)
            assert 0<s.trace()<n
            A = [s @ mp(s @ t @ s, k) for k in range(R+1)]
            J = [K[k]-A[k] for k in range(R+1)]
            for a in range(6, R+1):
                j=a//2
                k=a-j
                c1, c2 = cl(j),cl(k)
                v1 = lv*exp(j/R)*c1
                v2 = lv*exp(k/R)*c2
                test('CT8', nuc(J[a]@p),sqrt(M[2*k]*v1)+sqrt(M[2*j]*v2))
                same('CT8-double',np.trace(p@K[2*j]),np.linalg.norm(K[j]@p)**2)
                test('CT8-single',np.linalg.norm(J[j]@p)**2,v1)
            for shift, g in enumerate(perms[1:],1):
                gi = perms[-shift]
                for a in range(5,R-4):
                    d = R-a
                    diff = K[a]-K[a][:,g]
                    dd = np.maximum(diff,0.)
                    q1=dd/K[a]
                    c=h[R]/h[2*a]
                    step2 = lv*exp(a/R)*cl(a)
                    for k in {0,1,a,d,R}:
                        test('CT4', (J[k]*abs(diff)).sum(), exp(k/R)*lv*cl(a))
                    test('CT5', (J[d]*dd).sum(),lv*exp(d/R)*cl(a))
                    e=np.linalg.norm(K[d]-c*K[a])
                    test('CT6',(J[a]*q1*K[d]).sum(), c*step2+sqrt(step2)*e)
                    same('CT7',e*e,h[2*d]-h[R]**2/h[2*a])
                    test('CT2',(dd*K[d]).sum(),2*M[a])
                    same('CT2-raw',(K[a]*K[d]).sum(),h[R])
                for i,j in ((6,6),(7,6),(5,7),(5,8)):
                    b1=(R-i-j)//2
                    b2=R-i-j-b1
                    def gaps(L, twisted):
                        # Joint density of the four ends a,b,c,d. The band
                        # c,d is shifted. The two band propagators never move.
                        return np.einsum('ab,bc,cd,ad->abcd',L[b1],
                           L[i][:,g] if twisted else L[i],L[b2],
                           L[j][:,g] if twisted else L[j])
                    raw=gaps(K,False)
                    alt=gaps(K,True)
                    alive=gaps(A,False)
                    alive2=gaps(A,True)
                    same('CT1-mass',raw.sum(),h[R])
                    same('CT1-mass',alt.sum(),h[R])
                    same('CT1-slice',np.max(abs(raw[:,:,g,:][:,:,:,g]-alt)),0.)
                    assert (alive<=raw+1e-13).all()
                    loss=raw-alive
                    loss2=alt-alive2
                    same('CT9-mass',loss.sum(),loss2.sum())
                    truth=abs(loss-loss2).sum()/2
                    bound=sum(nuc(J[k]@p)+exp((R-k)/R)*lv*cl(k)/2 for k in [i,j])
                    test('CT9',truth,bound)
                    max_ratio=max(max_ratio,truth/bound)
                    s1=np.maximum(0,1-alt/raw)
                    nontrivial+=int((s1*loss).sum()>1e-9)
                    bound=0.
                    for k in (i,j):
                        d=R-k
                        c=h[R]/h[2*k]
                        term=exp(k/R)*lv*cl(k)
                        bound+=c*term+sqrt(term)*np.linalg.norm(K[d]-c*K[k])
                        bound+=exp(d/R)*lv*cl(k)
                    test('CT1+6',(s1*loss).sum(),bound)
                    same('CT1-tv',(s1*raw).sum(),abs(raw-alt).sum()/2)
                if frac!=.15:
                    continue
                # Fourier coefficients for an arbitrary non-factorized
                # functional of both records. Compare with direct grid shifts.
                i,j=6,7
                b1=(R-i-j)//2
                b2=R-i-j-b1
                rng=np.random.default_rng(seed)
                f=rng.uniform(-1.,1.,(n,n,n,n))
                z=np.arange(r)
                ff=np.exp(-2j*np.pi*np.outer(z,z)/r)/r
                L=[np.einsum('mk,kab->mab',ff,np.stack([K[k][:,gg] for gg in perms])) for k in (i,j)]
                acc=np.zeros((r,r),complex)
                def joint(A,C):
                    return np.einsum('abcd,ab,cd,bc,ad',f,K[b1],K[b2],A,C)
                for x,y in product(z,repeat=2):
                    acc[x,y]=joint(L[0][x],L[1][y])*(1-np.exp(2j*np.pi*(x+y)*shift/r))
                for k in z:
                    t1=joint(K[i][:,perms[k]],K[j][:,perms[k]])
                    t2=joint(K[i][:,perms[(k+shift)%r]],K[j][:,perms[(k+shift)%r]])
                    same('CT19-fourier',abs(t1-t2-(acc*np.exp(2j*np.pi*(z[:,None]+z)*k/r)).sum()),0.)
                test('CT19-a',abs(acc[0,1:]).sum(),2*M[j])
                test('CT19-b',abs(acc[1:,0]).sum(),2*M[i])
                test('CT19-c',abs(acc[1:,1:]).sum(),2*M[i]*M[j])
    assert nontrivial>100 and max_ratio>0
    print('positive excess on a discarded trajectory',nontrivial)

def simultaneous():
    rng=np.random.default_rng(103569)
    for n,j in product(range(2,9), (2,3)):
        for _ in range(110):
            t=rng.integers(0,26,size=(n,2**j))
            t[0,0]+=1
            m=t.sum(axis=1)
            b=np.stack([t[:,np.arange(2**j) & (1<<k)>0].sum(axis=1) for k in range(j)])
            r=m[None,:]-b
            u=rng.permutation(n)
            delta=np.maximum(0,m-m[u])
            err=np.maximum(0,b-b[:,u]).sum(axis=1)
            f=rng.uniform(size=n)
            test('CT13', (f*(m-j*m[u])).sum()-err.sum(), (f*t[:,0]).sum())
            test('CT14', np.maximum(0,m-j*m[u]).sum()-err.sum(), t[:,0].sum())
            fees=0
            for k in range(n):
                fees+=np.max(np.maximum(0,b-np.roll(b,k,axis=1)).sum(axis=1))*j
            test('CT15', np.maximum(0,m-j*m.min()).sum()-fees, t[:,0].sum())
            test('CT16', delta.sum()-err.sum(),np.minimum(delta,r.min(axis=0)).sum())
            if j==2:
                v=np.maximum(m,1)
                cov=t[:,0]-np.prod(r,axis=0)/v
                test('CT17', (f*(delta**2/v-np.maximum(-cov,0))).sum()-err.sum(), (f*t[:,0]).sum())
        test('CT14-boundary', j-j*1,0,True,True)
    print('CT joint laws',counts['CT13'])


def loop():
    for seed,R in product(range(14),(6,8)):
        # Weighted representatives, possibly negative D_ij on the quotient
        t,pm=heat(2,2,seed+712)
        # Flip preferred sign for one *orbit pair* without spoiling PSD.
        if seed%3==0:
            t[0:2,2:4]=t[0:2,2:4][:,::-1]
            t[2:4,0:2]=t[0:2,2:4].T
            assert np.linalg.eigvalsh(t)[0]>0
        t/=np.linalg.eigvalsh(t)[-1]
        U=pm[1]
        L=[np.linalg.matrix_power(t,r) for r in range(R+1)]
        Bs=[(k+k[:,U])/2 for k in L]
        Ds=[k-b for k,b in zip(L,Bs)]
        Kp=np.trace(Bs[R])
        K=np.trace(L[R])
        MR=np.trace(Ds[R])
        s=R//2
        ms=np.trace(Ds[s])
        a=(MR/(2*ms))**2
        theta=a/2
        grid=arr(list(product((-1,1),repeat=R)))
        raw=good=excess=cost=z0avg=pre=0.
        for base in product(range(2),repeat=R):
            x=2*np.array(base)
            def c(i,k):
                xt, yt=x[i%R],x[k%R]
                return Ds[k-i][xt,yt]/Bs[k-i][xt,yt]
            prev=[0,s,R]
            z0=c(0,s)*c(s,R)
            zz=z0
            minz=z0
            sq=0.
            all_edges=[(0,s),(s,R)]
            while len(prev)<R+1:
                available=[(i,k) for i,k in zip(prev,prev[1:]) if k-i>1]
                idx=(sum(base[i] for i in prev[:-1])+seed)%len(available)
                i,k=available[idx]
                m=(i+k)//2
                den=Bs[k-i][x[i],x[k%R]]
                ptotal=0.
                z=0.
                for y0 in (0,2):
                    wt=2*Bs[m-i][x[i],y0]*Bs[k-m][y0,x[k%R]]/den
                    z+=wt*Ds[m-i][x[i],y0]*Ds[k-m][y0,x[k%R]] / (
                          Bs[m-i][x[i],y0]*Bs[k-m][y0,x[k%R]])
                    ptotal+=wt
                same('LO3-p',ptotal,1.)
                same('LO3-mean',z,c(i,k))
                sq+=(c(i,m)*c(m,k)-c(i,k))**2
                prev.insert(prev.index(k),m)
                all_edges+=[(i,m),(m,k)]
                zz=np.prod([c(l,r) for l,r in zip(prev,prev[1:])])
                minz=min(minz,zz)
            density=2**R * np.prod([Bs[1][x[i],x[(i+1)%R]] for i in range(R)])
            mprob=1.
            for i in range(R):
                k=(i+1)%R
                mprob=mprob*(1+grid[:,i]*grid[:,k]*c(i,i+1))
            yx=x[None,:]+(grid<0)
            w=np.prod(t[yx,np.roll(yx,-1,axis=1)],axis=1)
            same('LO2-point',np.max(abs(w*2**R-mprob*density)),0.)
            same('LO2-cond',mprob.mean(),1+zz)
            raw+=w.sum()
            z0avg+=z0*density
            if z0>=a:
                pre+=density
                if minz>=theta:
                    mask=np.ones(len(grid),dtype=bool)
                    for i,k in all_edges:
                        mask &= grid[:,i]*grid[:,k%R]*c(i,k)>0
                    assert mask.sum()==2
                    test('LO6-raw',2*theta*density,w[mask].sum())
                    good+=w[mask].sum()
                    for i0 in (s,1):
                        loss=2*sum((1-abs(c(i,i+i0)))/(1+abs(c(i,i+i0)))
                              for i in range(0,R,i0))
                        test('LO8',loss,-log(theta))
                    cost+=sq*w[mask].sum()
            for d in (1,s):
                excess+=w[grid[:,0]*grid[:,d]*c(0,d)>=theta].sum()
        same('LO4',z0avg,MR)
        same('LO2',raw,K)
        test('LO5',MR-sqrt(a)*ms,pre)
        test('LO7',2*(MR-sqrt(a)*ms),good)
        test('LO7-upper',good,2*MR/a)
        test('LO10',cost,2*MR/(a*theta**2))
        test('LO11',excess,2*(np.trace(Ds[1])+ms)/theta)
        assert good>0
    print('LO representative cycles',counts['LO2-cond'])



def directed():
    """Enumerate the actual oriented bridges and the different adaptive order."""
    for seed, R in product(range(6), (4, 6)):
        A, perms = heat(2,2,seed+8800)
        U=perms[1]
        s=R//2
        T=[np.linalg.matrix_power(A,i) for i in range(R+1)]
        K=np.trace(T[-1])
        def M(j):
            return np.trace((T[j]-T[j][:,U])/2)
        D=[np.maximum(0,j-j[:,U]) for j in T]
        tab=[None]+[D[i]/T[i] for i in range(1,R+1)]
        for i in range(1,R):
            for j in range(1,R-i+1):
                G=D[i]@D[j]
                test('LO17',0,np.min(G-D[i+j]))
                same('LO17-shift',np.max(abs(G-G[:,U]-T[i+j]+T[i+j][:,U])),0.)
        m=2*M(R)/K
        cap=M(s)/M(R)
        xi=(1/(2*cap))**2
        prob=epr=eff=dr=enh=0.
        allstart={}
        for row in product(range(4),repeat=R):
            row=row+(row[0],)
            weight=np.prod([T[1][x,z] for x,z in zip(row,row[1:])])/K
            a0=tab[s][row[0],row[s]]**2
            epr+=weight*a0
            if a0<=0:
                continue
            def data(i,j):
                return tab[j-i][row[i],row[j]]
            start=(row[0],row[s])
            if start not in allstart:
                allstart[start]=[]
            # Adaptive insertion uses values of the actual oriented endpoints.
            prev=[0,s,R]
            a=a0
            low=a0
            while len(prev)<R+1:
                avail=[(i,j) for i,j in zip(prev,prev[1:]) if j-i>1]
                index=sum((1+row[i])*(i+1) for i in prev)%len(avail)
                i,j=avail[index]
                mid=(i+j+(row[i]%2))//2
                prev.insert(prev.index(j),mid)
                a=np.prod([data(r,t) for r,t in zip(prev,prev[1:])])
                low=min(a,low)
            if low>=xi:
                prob+=weight
            def calc(i,j):
                val=data(i,j)
                if val==0:
                    return None
                cost=-log(val)
                fret=val**(-.5)-1
                if j==i+1:
                    return val,0,cost**2,cost**4,fret
                h=(i+j)//2
                p=calc(i,h)
                q=calc(h,j)
                if p is None or q is None:
                    return None
                den=T[j-i][row[i],row[j]]
                b=(D[h-i]@D[j-h])[row[i],row[j]]/den
                test('LO18',val,b)
                return (p[0]*q[0],log(b/val)+p[1]+q[1],
                        max(cost**2,p[2]+q[2]),
                        max(cost**4,p[3]+q[3])+3*p[2]*q[2],
                        p[4]+q[4]+(data(i,h)**(-.5)-1)*(data(h,j)**(-.5)-1))
            p,q=calc(0,s),calc(s,R)
            if p is None or q is None:
                continue
            loss=p[1]+q[1]
            a=p[0]*q[0]
            ratio=a*exp(-loss)/a0
            z=weight*a0*ratio/m
            dr+=z
            enh+=z*sqrt(ratio)
            fin=max(log(a0)**2,p[2]+q[2])
            rhs=max(log(a0)**4,p[3],q[3])+3*p[2]*q[2]
            test('LO32',fin**2,rhs)
            eff+=z*(log(ratio)+loss-log(a))

            allstart[start].append((z,sqrt(fin),p[4]+q[4]+(a0**(-.25)-1)**2))
        same('LO18-norm',m,epr)
        test('LO19',(2*M(R)-2*sqrt(xi)*M(s))/((1-xi)*K),prob)
        test('LO19-top',prob,m/xi)
        same('LO20',dr,1.)
        # Initial distribution in Q is exactly tau.
        val=0.
        for (x,y),part in allstart.items():
            mass=sum(i[0] for i in part)
            start=D[s][x,y]**2/(m*K)
            same('LO20-start',mass,start)
            a0=tab[s][x,y]**2
            val-=start*log(a0)
            test('LO25',sum(d*f for d,r,f in part),start*(a0**(-.5)-1))
            test('LO31',sum(d*r*r for d,r,f in part),1024*start*(a0**(-.5)-1))
            cum=0.
            for d,r,_ in sorted(part,key=lambda z:-z[1]):
                cum+=d
                test('LO28',cum*r,-start*log(a0))
        same('LO21',eff,val)
        test('LO21-up',eff,2*log(cap))
        test('LO22',enh,cap)
    print('LO directed cycles',counts['LO20'],'supported fine paths',counts['LO28'])


def leaves():
    for k in (2,3,5,8,14):
        h=2*k
        z=1+log(h)**2
        a=h**(-.5)
        P=np.ones((k,k))/k
        ident=np.eye(k)
        D=np.zeros((k,k))
        pot=np.block([[a*ident,-sqrt(a)*ident,D],
                      [-sqrt(a)*ident,z*ident-(z-1)*P,D],
                      [D,D,2*a*ident]])-h**(-6)/(3*k)
        v,V=np.linalg.eigh(pot)
        el=2*a*(z-1)/(a+z+sqrt((z-a)**2+4*a))
        omega=a/((z-el)**2+a)
        test('LO14',abs(el-(a-a/(z-el))),0)
        for N in (4,6,8,14):
            for t0 in (.1,.5,1.,4.):
                K0=(V*np.exp(-t0*(v-v[0])))@V.T
                heat=np.zeros((k,k,N))
                odd=np.zeros_like(heat)
                for m in range(1,N):
                    e=(N*sin(pi*m/N)/pi)**2
                    op1=exp(-t0*(e+1-v[0]))*P+exp(-t0*(e+z-v[0]))*(ident-P)
                    term=op1[:,:,None]*np.cos(2*pi*m*np.arange(N)/N)
                    heat+=term
                    if m%2:
                        odd+=term
                x=K0[k:2*k,k:2*k][:,:,None]+heat
                test('LO12+13-positive',0,x.min())
                test('LO16-prob',(k-1)*exp(-t0*(el-v[0]))*omega,
                     np.trace(x[:,:,0]))
                same('LO16-half',np.max(abs(odd-(x-np.roll(x,N//2,axis=2))/2)),0.)
    for d in (10,20,50,100,200,400):
        h=2.**d
        z=1+log(h)**2
        a=h**(-.5)
        el=2*a*(z-1)/(a+z+sqrt((z-a)**2+4*a))
        for t0 in (.25,.7,1.,3.):
            b=(el+2*a)/2
            # h(cosh((b-el)t)-1), one small eigenvalue replaced by zero.
            core=2*h*np.sinh((b-el)*t0/2)**2+exp(b*t0)*(-np.expm1(-el*t0))
            correction=np.exp((b-1-a)*t0)+sum(2*exp((b-1-j*j)*t0) for j in range(1,23))
            target=t0*t0/8+exp(-t0)+sum(2*exp((-1-j*j)*t0) for j in range(1,23))
            if d>=50:
                test('LO15-large',abs(core+correction-target), 2*(t0*t0+1)/z)
    print('LO finite leaves',counts['LO16-prob'])


if __name__=='__main__':
    cut_checks()
    simultaneous()
    loop()
    directed()
    leaves()
    print('CT/LO finite comparisons',sum(counts.values()),'max normalized difference',format(error,'.4g'))
