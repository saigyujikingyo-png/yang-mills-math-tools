#!/usr/bin/env python3
"""ETD34 CD diagnostics; no Gibbs sampler, intervals, or formal proof kernel."""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import json, math
import numpy as np
from scipy.integrate import quad
from scipy.special import ive, eval_chebyu, roots_jacobi
import mpmath as mp

HERE=Path(__file__).resolve().parent
RNG=np.random.default_rng(2026120834)
mp.mp.dps=80

def mm(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def tr(A): return [list(x) for x in zip(*A)]
def power(A,k):
    n=len(A); R=[[F(i==j) for j in range(n)] for i in range(n)]
    for _ in range(k): R=mm(R,A)
    return R
def det(A):
    A=[r[:] for r in A]; n=len(A); ans=F(1)
    for i in range(n):
        pivot=next((j for j in range(i,n) if A[j][i]),None)
        if pivot is None:return F(0)
        if pivot!=i:A[i],A[pivot]=A[pivot],A[i];ans=-ans
        p=A[i][i];ans*=p
        for j in range(i+1,n):
            q=A[j][i]/p
            for h in range(i+1,n): A[j][h]-=q*A[i][h]
    return ans
def psd_exact(A):
    n=len(A); count=0
    for size in range(1,n+1):
        for ix in combinations(range(n),size):
            assert det([[A[i][j] for j in ix] for i in ix])>=0
            count+=1
    return count
def qmul(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.r_[a[0]*b[0]-a[1:]@b[1:],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def qcon(a):return np.r_[a[0],-np.asarray(a[1:])]
def unit(n):
    a=RNG.normal(size=(n,4));return a/np.linalg.norm(a,axis=1)[:,None]

def signed_power_checks():
    mins={"schur":1.0,"root":1.0,"Jroot":1.0,"first_draft":1.0}
    count=0;gain=1.0; witness=None
    for trial in range(240):
        nx,ny=2+trial%7,2+(trial//7)%7
        P=np.exp(RNG.uniform(-8,8,(nx,ny)));P/=P.sum()
        rx,pi=P.sum(1),P.sum(0)
        Q=P/np.sqrt(rx[:,None]*pi[None,:])
        phase=RNG.uniform(-1,1,P.shape)
        if trial%5==0:phase=np.sign(phase)*(1-1e-8)
        T=Q*phase;B=T.T@T;D=Q.T@Q
        ratio=np.sqrt(pi[None,:]/pi[:,None])
        assert np.max(abs(D@np.sqrt(pi)-np.sqrt(pi)))<2e-13
        for k in [1,2,3,5,8]:
            BP=np.linalg.matrix_power(B,k);DP=np.linalg.matrix_power(D,k)
            Bp=BP*ratio;Dp=DP*ratio
            c=np.sum(abs(Bp),axis=1);J=np.sum(Bp*Bp/Dp,axis=1)
            assert np.max(c*c-J)<2e-13
            assert np.min(J)>-1e-14 and np.max(J)<1+1e-12
            vals={
              "schur":np.linalg.eigvalsh(np.diag(c)-BP)[0],
              "root":np.linalg.eigvalsh(np.diag(c**(1/k))-B)[0],
              "Jroot":np.linalg.eigvalsh(np.diag(J**(1/(2*k)))-B)[0],
              "first_draft":np.linalg.eigvalsh(np.diag(Dp@J)-BP@BP)[0]}
            for key,v in vals.items():
                assert v>=-2e-12,(key,trial,k,v)
                mins[key]=min(mins[key],float(v))
            if k==3:
                C=abs(B*ratio);old=np.linalg.matrix_power(C,k)@np.ones(ny)
                relative=float(np.min(c/np.maximum(old,1e-300)))
                if relative<gain:
                    gain=relative
                    witness={"trial":trial,"k":k,"new_c":c.tolist(),
                             "old_absolute_survival":old.tolist(),
                             "joint":P.tolist(),"phase":phase.tolist()}
            count+=1
    assert gain<0.95
    # An exact rational check of Schur domination and its weaker linear root corollary.
    cases=minorchecks=0
    for n,t,k in product([2,3,4],[F(1,3),F(2,3)],[1,2,3]):
        Q=[[t/F(n)+(1-t)*F(i==j) for j in range(n)] for i in range(n)]
        for variant in range(2):
            ph=[[F((-1)**(i*j+i+variant*j),2) if variant==0 else F(2*(-1)**(i+j)+1,3)
                 for j in range(n)] for i in range(n)]
            T=[[Q[i][j]*ph[i][j] for j in range(n)] for i in range(n)]
            B=mm(tr(T),T);D=mm(tr(Q),Q);BK=power(B,k);DK=power(D,k)
            c=[sum(abs(x) for x in row) for row in BK]
            J=[sum(BK[i][j]**2/DK[i][j] for j in range(n)) for i in range(n)]
            assert all(c[i]**2<=J[i]<=1 for i in range(n))
            S=[[F(i==j)*c[i]-BK[i][j] for j in range(n)] for i in range(n)]
            L=[[F(i==j)*(1-(1-c[i])/k)-B[i][j] for j in range(n)] for i in range(n)]
            minorchecks+=psd_exact(S)+psd_exact(L);cases+=1
    return {"actual_positive_joint_laws":240,"power_cases":count,
            "minimum_eigenvalue_margins":mins,"rational_cases":cases,
            "exact_principal_minor_checks":minorchecks,
            "best_new_to_old_survival_ratio":gain,"cancellation_witness":witness}

def rotor_bounds():
    cases=[]; max_ratio=mp.mpf(0)
    for beta,w,M in product([.5,1,3,8,32,128],[1,2,8],[1,2,16,1024]):
        b=mp.mpf(beta);q=b/(b+mp.mpf("1.5"))
        k=max(1,math.ceil(float(mp.log(32*M)/(2*w*mp.log(1/q)))))
        z=q**(2*w*k); assert z<=1/(mp.mpf(32)*M)*(1+mp.mpf("1e-70"))
        E=mp.mpf(0);O=mp.mpf(0)
        for n in range(2,161):
            term=mp.mpf(n)**2*(mp.besseli(n,b)/mp.besseli(1,b))**(4*w*k)
            if n%2==0:E+=term
            else:O+=term
        A=1+E+O;C=1-E+O
        numerator=mp.exp(M*mp.log(A))*(-mp.expm1(M*(mp.log(C)-mp.log(A))))/2
        e=(1+z)/(1-z)**3-1
        j_upper=32*M*z*z
        denominator_lower=(1-e)**M
        assert denominator_lower>=mp.mpf("0.75")-mp.mpf("1e-60")
        # Finite sums diagnose the analytic all-tail proof; no truncation certificate inferred.
        measured_upper=numerator/denominator_lower
        assert measured_upper<=j_upper*(1+mp.mpf("1e-60"))
        exact_gap=1-(mp.besseli(2,b)/mp.besseli(1,b))**(2*w)
        reserve=1-q**w
        assert reserve<=exact_gap+mp.mpf("1e-60")
        ratio=measured_upper/j_upper;max_ratio=max(max_ratio,ratio)
        cases.append({"beta":beta,"w":w,"M":M,"k":k,
                      "J_majorant":float(j_upper),"new_gap_lower":float(reserve),
                      "exact_gap":float(exact_gap),
                      "finite_spectral_numerator_to_majorant":float(ratio)})
    beta,w,M=32,8,1024;q=beta/(beta+1.5)
    k=max(1,math.ceil(math.log(32*M)/(2*w*math.log(1/q))))
    example={"beta":beta,"w":w,"M":M,"k":k,"new_gap_lower":1-q**w,
             "exact_gap":float(1-(ive(2,beta)/ive(1,beta))**(2*w)),
             "J_majorant":32*M*q**(4*w*k)}
    # Actual continuous radial Haar quadrature and exact global-parity Parseval formula.
    x,weight=roots_jacobi(160,.5,.5);weight*=2/math.pi
    quadcases=[];max_err=0.
    for beta,w,M in product([1.,3.,10.],[1,2],[1,2]):
        k=max(1,math.ceil(math.log(32*M)/(2*w*math.log(1+1.5/beta))))
        ns=np.arange(1,121);coeff=ns*(ive(ns,beta)/ive(1,beta))**(2*w*k)
        f=sum(c*eval_chebyu(int(n)-1,x) for n,c in zip(ns,coeff))
        fm=f[::-1]
        A=float(np.sum(coeff*coeff));C=float(np.sum(((-1.)**(ns-1))*coeff*coeff))
        if M==1:
            B=(f-fm)/2;D=(f+fm)/2;ww=weight
        else:
            ff=np.outer(f,f);ffm=np.outer(fm,fm);B=(ff-ffm)/2;D=(ff+ffm)/2
            ww=np.outer(weight,weight)
        J=float(np.sum(ww*B*B/D));cn=float(np.sum(ww*abs(B)))
        measured=float(np.sum(ww*B*B));pred=(A**M-C**M)/2
        err=abs(measured-pred);max_err=max(max_err,err)
        assert err<2e-13 and cn*cn<=J+2e-13
        assert J<=32*M*(beta/(beta+1.5))**(4*w*k)+2e-13
        quadcases.append({"beta":beta,"w":w,"M":M,"k":k,"J":J,"c":cn,"parseval_abs_error":err})
    return {"mp80_parameter_cases":len(cases),"max_finite_numerator_to_bound":float(max_ratio),
            "cases":cases,"example":example,"radial_Haar_quadratures":len(quadcases),
            "max_parseval_absolute_error":max_err,"quadratures":quadcases}

def flat_geometry():
    totalfaces=actioncases=0;maxerr=0.;shapes=[]
    I=np.array([1.,0,0,0])
    for w,shape in [(1,(4,8,4,8)),(2,(5,8,4,8)),(5,(8,8,4,8))]:
        centers=list(product(range(0,shape[1],4),range(0,shape[3],4)))
        variables={( (t,a,0,b),2):(j,t) for j,(a,b) in enumerate(centers) for t in range(w+1)}
        one=Counter();shared=0;affected=[]
        for pos in product(*(range(n) for n in shape)):
            for mu in range(4):
                for nu in range(mu+1,4):
                    xm=list(pos);xm[mu]=(xm[mu]+1)%shape[mu]
                    xn=list(pos);xn[nu]=(xn[nu]+1)%shape[nu]
                    face=[(pos,mu,1),(tuple(xm),nu,1),(tuple(xn),mu,-1),(pos,nu,-1)]
                    hit=[variables[(x,d)] for x,d,sg in face if (x,d) in variables]
                    totalfaces+=1
                    if hit:
                        affected.append(face)
                        if len(hit)==1:one[hit[0]]+=1
                        elif len(hit)==2:
                            assert hit[0][0]==hit[1][0] and abs(hit[0][1]-hit[1][1])==1
                            shared+=1
                        else:raise AssertionError("unexpected face incidence")
        M=len(centers)
        assert len(affected)==M*(5*w+6) and shared==M*w
        for j,t in product(range(M),range(w+1)):
            assert one[(j,t)]==(5 if t in [0,w] else 4)
        for _ in range(12):
            u=unit(M*(w+1)).reshape(M,w+1,4)
            actual=0.
            for face in affected:
                a=I
                for x,d,sg in face:
                    v=u[variables[(x,d)]] if (x,d) in variables else I
                    a=qmul(a,v if sg==1 else qcon(v))
                actual+=a[0]
            predicted=float(np.sum(u[:,:-1]*u[:,1:]))+4*float(u[:,1:-1,0].sum())+5*float(u[:,[0,w],0].sum())
            err=abs(actual-predicted);maxerr=max(maxerr,err);assert err<2e-12;actioncases+=1
        shapes.append({"shape":shape,"w":w,"lines":M,"affected_faces":len(affected),"shared":shared})
    return {"original_faces_enumerated":totalfaces,"continuous_actual_action_cases":actioncases,
            "max_action_error":maxerr,"geometries":shapes}

def hemisphere_tail():
    cstar=8*math.exp(-.5)/(3*math.pi**3); cases=[];maxratio=0.
    for beta,t in product([1.,2.,4.,8.,16.,32.],np.linspace(-1,1,21)):
        H0=beta*(5+t);HP=beta*math.sqrt(max(0,1-t*t));h=math.hypot(H0,HP)
        den=2*ive(1,h)/h
        def integrand(x):
            v=math.sqrt(max(0,1-x*x));p=HP*v
            sphere=1. if abs(p)<1e-8 else math.sinh(p)/p
            return 2/math.pi*v*math.exp(H0*x-h)*sphere
        prob,err=quad(integrand,-1.,0.,epsabs=1e-80,epsrel=2e-11,limit=200)
        prob/=den
        bound=min(1.,(6*beta)**1.5/(2*cstar)*math.exp(-3*beta))
        assert prob<=bound*(1+1e-9)+1e-100
        maxratio=max(maxratio,prob/bound)
        cases.append({"beta":beta,"neighbor_scalar":float(t),"probability":prob,"bound":bound})
    return {"continuous_hemisphere_quadratures":len(cases),"max_probability_to_bound":maxratio,
            "cases":cases,"cstar":cstar}

def conditional_sections():
    cases=0;maxunitary=maxineq=0.
    for trial in range(100):
        nx=2+trial%5;ny=2+(trial//5)%5
        hx=RNG.choice([-1,1],nx);hy=RNG.choice([-1,1],ny)
        signs=np.array([-1,1])
        # Positive finite laws diagnose the measure-independent section argument,
        # not a replacement of the continuous Wilson law.
        dx=np.where(signs[None,:]*hx[:,None]<0,1.4,.04)
        dy=np.where(signs[None,:]*hy[:,None]<0,1.3,.05)
        base=np.exp(RNG.uniform(-3,3,(nx,2,ny,2)))
        p=base*np.exp(-(2+trial%8)*(dx[:,:,None,None]+dy[None,None,:,:]));p/=p.sum()
        Q=p.sum((1,3));S=(p*signs[None,:,None,None]*signs[None,None,None,:]).sum((1,3))
        Sad=(p*(signs[None,:]*hx[:,None])[:,:,None,None]*
                    (signs[None,:]*hy[:,None])[None,None,:,:]).sum((1,3))
        px,py=Q.sum(1),Q.sum(0);den=np.sqrt(px[:,None]*py[None,:])
        T=S/den;Ta=Sad/den
        err=np.max(abs(Ta-hx[:,None]*T*hy[None,:]));maxunitary=max(maxunitary,float(err));assert err<1e-12
        norm=np.linalg.svd(T,compute_uv=False)[0]
        Ed=float(np.sum(p*(dx[:,:,None,None]+dy[None,None,:,:])))
        margin=1-norm-2*Ed;maxineq=max(maxineq,margin);assert margin<1e-12
        assert norm>=Sad.sum()-1e-12
        cases+=1
    return {"positive_finite_joint_laws":cases,"max_section_unitary_error":maxunitary,
            "max_energy_inequality_violation":maxineq}

def gauge_forest():
    qs=[tuple(int(s*x) for x in row) for row in np.eye(4,dtype=int) for s in [1,-1]]
    index={x:i for i,x in enumerate(qs)}
    tab=np.zeros((8,8),dtype=int);inv=np.zeros(8,dtype=int)
    for i,a in enumerate(qs):
        inv[i]=index[tuple(int(x) for x in qcon(a))]
        for j,b in enumerate(qs):
            tab[i,j]=index[tuple(int(x) for x in qmul(a,b))]
    forests=[([(0,1)], [0]), ([(0,1),(1,2),(1,3)],[0]),
             ([(0,1),(1,2),(1,3),(4,5)],[0,4]),
             ([(1,0),(2,1),(3,2),(4,3)],[0])]
    configurations=0; cases=0
    for edges,roots in forests:
        vertices=sorted({v for e in edges for v in e});free=[v for v in vertices if v not in roots]
        for trial in range(4):
            U=RNG.integers(0,8,len(edges));counts=Counter()
            for gs in product(range(8),repeat=len(free)):
                g={r:0 for r in roots};g.update(zip(free,gs))
                out=tuple(tab[tab[g[a],u],inv[g[b]]] for (a,b),u in zip(edges,U))
                counts[out]+=1;configurations+=1
            assert len(counts)==8**len(edges) and set(counts.values())=={1}
            cases+=1
    # A cycle does not have product-Haar edge orbit.
    images=set()
    for g1,g2 in product(range(8),repeat=2):
        g={0:0,1:g1,2:g2}
        out=tuple(tab[g[a],inv[g[b]]] for a,b in [(0,1),(1,2),(2,0)])
        assert tab[tab[out[0],out[1]],out[2]]==0
        images.add(out)
    assert len(images)==64<8**3
    # Continuous quaternion gauge covariance of the actual face and section ratio.
    maxtrace=maxsection=0.
    for _ in range(400):
        u,v,g,h=unit(4)
        ug=qmul(qmul(g,u),qcon(h));vg=qmul(qmul(g,v),qcon(h))
        maxtrace=max(maxtrace,abs(float(u@v-ug@vg)))
        assert abs(u@v-ug@vg)<2e-14
        # Relative section changes must be center-even functions of the observed link.
        s0=1 if u[0]>=0 else -1;sv=1 if u@v>=0 else -1
        hsection=s0*sv
        assert hsection==(-s0)*(-sv)
    return {"exact_Q8_forest_cases":cases,"exact_gauge_frame_configurations":configurations,
            "cycle_orbit_size":len(images),"cycle_product_space_size":8**3,
            "continuous_covariance_cases":400,"max_corrected_trace_error":maxtrace,
            "meaning":"Finite Q8 orbit bijections and continuous covariance diagnostics; no Wilson Gibbs draws."}

def main():
    result={"status":"PASS","date":"2026-12-08","seed":2026120834,
            "scope":"Exact Fraction finite certificates; ordinary floating/80-digit diagnostics. No intervals, Lean, or interacting Wilson Gibbs.",
            "signed_powers":signed_power_checks(),"rotor":rotor_bounds(),
            "flat_geometry":flat_geometry(),"hemisphere":hemisphere_tail(),
            "sections":conditional_sections(),"gauge_forest":gauge_forest()}
    (HERE/"CHECKS.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,ensure_ascii=False))
if __name__=="__main__":main()

