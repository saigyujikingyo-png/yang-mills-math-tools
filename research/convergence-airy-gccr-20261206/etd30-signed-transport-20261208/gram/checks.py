#!/usr/bin/env python3
"""Deterministic ETD30 Gram checks. No Gibbs sampling or interval certificate.

Run from any directory. Writes CHECKS.json and prints a compact log.
Exact checks use Fraction or SymPy. Other checks are explicitly numerical.
"""
from pathlib import Path
from fractions import Fraction as F
import itertools
import json
import math

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre
import sympy as sp


ROOT = Path(__file__).resolve().parent
rng = np.random.default_rng(2026120830)
results = {"seed": 2026120830, "scope": "finite deterministic checks; no interacting Wilson Gibbs samples; no Lean; no interval arithmetic"}


def centered_matrix(q=4, integral=False):
    raw = rng.integers(1, 12, (q, q)) if integral else rng.normal(0, 0.6, (q, q))
    flip = np.arange(q) ^ 1
    return raw + raw[np.ix_(flip, flip)] if integral else (raw + raw[np.ix_(flip, flip)]) / 2


def exact_row_tv():
    count = 0
    for _ in range(40):
        H = centered_matrix(integral=True)
        message = rng.integers(1, 15, 4)
        for y, yp in itertools.combinations(range(4), 2):
            a = [F(int(message[x] * H[x, y])) for x in range(4)]
            b = [F(int(message[x] * H[x, yp])) for x in range(4)]
            sa, sb = sum(a), sum(b)
            tv = sum(abs(a[x] / sa - b[x] / sb) for x in range(4)) / 2
            cross = max(F(int(H[x, y] * H[xp, yp]), int(H[x, yp] * H[xp, y]))
                        for x in range(4) for xp in range(4))
            # tv <= tanh(log(cross)/4), expressed without irrational arithmetic.
            assert ((1 + tv) / (1 - tv)) ** 2 <= cross
            count += 1
    tv = F(4, 5)
    assert ((1 + tv) / (1 - tv)) ** 2 == 81
    results["G1_exact_row_TV"] = {"rational_cases": count, "sharp_two_state_case": "TV=4/5, cross-ratio=81", "passed": True}


def cross_tau(H):
    L = np.log(H)
    delta = max(L[x,y]+L[xp,yp]-L[x,yp]-L[xp,y]
                for x in range(len(H)) for xp in range(len(H))
                for y in range(len(H)) for yp in range(len(H)))
    return np.tanh(delta / 4)


def bridge_stats(Hs, Rs, a, b):
    q = len(Hs[0])
    fs = [np.eye(q)[a]]
    for H in Hs:
        fs.append(fs[-1] @ H)
    bs = [None] * (len(Hs)+1)
    bs[-1] = np.eye(q)[b]
    for i in reversed(range(len(Hs))):
        bs[i] = Hs[i] @ bs[i+1]
    Z = fs[-1][b]
    E = sum(np.sum(fs[i][:,None] * Hs[i] * bs[i+1][None,:] * Rs[i]) / Z for i in range(len(Hs)))
    return Z, E


def full_bridge_check():
    nodes, weights = roots_legendre(64)
    ts, weights = (nodes+1)/2, weights/2
    max_identity_error = 0.0
    max_fraction_of_bound = 0.0
    count = 0
    for n in (2, 3, 5, 8):
        for _ in range(8):
            logs = [centered_matrix() for _ in range(n)]
            Rs = [centered_matrix()*0.5 for _ in range(n)]
            rho = [float(np.ptp(R)) for R in Rs]
            a, b = map(int, rng.integers(0,4,2))
            bp = b ^ 1
            H0 = [np.exp(L) for L in logs]
            H1 = [np.exp(L-R) for L,R in zip(logs, Rs)]
            direct = math.log(bridge_stats(H1, Rs, a,b)[0]/bridge_stats(H0,Rs,a,b)[0]) - math.log(bridge_stats(H1,Rs,a,bp)[0]/bridge_stats(H0,Rs,a,bp)[0])
            thermodynamic = 0.0
            bound = 0.0
            for t,wt in zip(ts, weights):
                Hs = [np.exp(L-t*R) for L,R in zip(logs, Rs)]
                thermodynamic -= wt*(bridge_stats(Hs,Rs,a,b)[1]-bridge_stats(Hs,Rs,a,bp)[1])
                tau = [cross_tau(H) for H in Hs]
                bound += wt*sum(rho[i]*min(np.prod(tau[:i]),np.prod(tau[i+1:])) for i in range(n))
            err = abs(direct-thermodynamic)
            assert err < 3e-12
            assert abs(direct) <= bound + 3e-12
            max_identity_error = max(max_identity_error,err)
            max_fraction_of_bound = max(max_fraction_of_bound,abs(direct)/bound)
            count += 1
    results["G1_full_bridge"] = {"cases":count,"quadrature_nodes":64,"max_thermodynamic_identity_error":max_identity_error,"max_actual_to_influence_bound":max_fraction_of_bound,"passed":True,"arithmetic":"ordinary floating; full discrete path sums by transfer matrices"}


def quadratic_capacity():
    count = 0
    for w in range(2,11):
        for _ in range(20):
            k = F(int(rng.integers(1,7)),2)
            eta = [F(int(rng.integers(0,9)),3) for _ in range(w)]
            D = F(int(rng.integers(1,8)),3)
            C = 1 / sum(1/(k+e) for e in eta)
            exact = D*D*(C-k/w)/2
            upper = D*D*sum(eta)/(2*w*w)
            assert F(0) <= exact <= upper
            count += 1
    results["G2_quadratic_capacity"] = {"exact_rational_cases":count,"passed":True,"quantity":"complete Gaussian log-ratio difference via exact Schur complement/effective path conductance"}


def quartic_capacity():
    count = 0
    max_quad_error = 0.0
    max_fraction = 0.0
    rows = []
    for k in (0.3,1.0,4.0):
        for e in (0.01,0.2,2.0):
            def integral(c):
                v,err=quad(lambda z: math.exp(-c*z*z-2*e*z**4),0,np.inf,epsabs=2e-12,epsrel=2e-12)
                return 2*v,2*err
            I0,err0=integral(k)
            for D in (0.0,0.2,1.0,2.0,5.0):
                ID,err=integral(k+3*e*D*D)
                value=e*D**4/8+math.log(I0/ID)
                bound=1.5*e*D*D/k+e*D**4/8
                assert -1e-11 <= value <= bound+1e-10
                max_quad_error=max(max_quad_error,err,err0)
                if bound:
                    max_fraction=max(max_fraction,value/bound)
                if D==2.0:
                    rows.append({"kappa":k,"epsilon":e,"D":D,"relative_free_energy":value,"bound":bound})
                count+=1
    # Exact Gaussian moment cancellation in arbitrary dimension/width.
    moment_cases=0
    for w,d,k,D in itertools.product((2,3,5,9),(1,2,3),(F(1,2),F(1),F(3)),(F(0),F(2,3),F(2))):
        sig=(1-F(1,w))/k
        mean2=D*D/(w*w)
        raw=w*(d*(d+2)*sig**2+2*(d+2)*sig*mean2+mean2**2)
        bulk=w*d*(d+2)*sig**2
        relative=2*(d+2)*sig*D*D/w+D**4/w**3
        assert raw-bulk==relative
        wick=raw-2*(d+2)*sig*w*(d*sig+mean2)+w*d*(d+2)*sig**2
        assert wick==D**4/w**3
        moment_cases+=1
    results["G3_quartic_bridge"]={"quadrature_cases_w2_d1":count,"reported_quadrature_error_max":max_quad_error,"max_actual_to_bound":max_fraction,"examples":rows,"exact_Gaussian_moment_cases":moment_cases,"passed":True,"arithmetic":"SciPy deterministic 1D quadrature; Fraction moment identities; not a Wilson model"}


def torus_graph(side=4):
    M=side*side
    edges=[]
    for a in range(side):
        for b in range(side):
            x=a*side+b
            edges.append((x,((a+1)%side)*side+b))
            edges.append((x,a*side+(b+1)%side))
    L=np.zeros((M,M),dtype=int)
    for i,j in edges:
        L[i,i]+=1;L[j,j]+=1;L[i,j]-=1;L[j,i]-=1
    return L,edges


def dirichlet(w):
    return 2*np.eye(w-1)-np.eye(w-1,k=1)-np.eye(w-1,k=-1)


def rational_rank_det(matrix):
    """Normalized Fraction elimination avoids large intermediate cross products."""
    a=[[F(int(x.p),int(x.q)) for x in row] for row in matrix.tolist()]
    rows,cols=len(a),len(a[0]);r=0;det=F(1)
    for c in range(cols):
        pivot=next((i for i in range(r,rows) if a[i][c]),None)
        if pivot is None:
            continue
        if pivot!=r:
            a[r],a[pivot]=a[pivot],a[r];det=-det
        p=a[r][c];det*=p
        a[r]=[x/p for x in a[r]]
        for i in range(r+1,rows):
            q=a[i][c]
            if q:
                a[i]=[x-q*y for x,y in zip(a[i],a[r])]
        r+=1
        if r==rows:
            break
    return r,det if r==rows==cols else F(0)


def actual_band_hessian():
    LG,edges=torus_graph()
    M=len(LG)
    # w=3 has cos(pi/3)=1/2: exact rational Hessian matrices.
    Ls=sp.Matrix(LG.tolist())
    LDs=sp.Matrix([[2,-1],[-1,2]])
    As=sp.kronecker_product(LDs/2,sp.eye(M))+sp.kronecker_product(sp.eye(2),Ls)
    Bs=sp.kronecker_product(LDs-sp.eye(2),sp.eye(M))+sp.kronecker_product(sp.eye(2),Ls)
    print("G4: exact 32x32 matrices constructed",flush=True)
    assert rational_rank_det(Bs)[0]==2*M-1
    print("G4: exact rank checked",flush=True)
    assert Bs*sp.ones(2*M,1)==sp.zeros(2*M,1)
    assert rational_rank_det(As)[1]>0
    print("G4: exact positive determinant checked",flush=True)
    assert As*sp.ones(2*M,1)==sp.ones(2*M,1)/2
    max_fd_error=0.0
    spectrum=[]
    fd_count=0
    for w in (3,4,5,8):
        theta=np.pi/w;c=np.cos(theta)
        LD=dirichlet(w);eyeM=np.eye(M)
        A=c*np.kron(LD,eyeM)+np.kron(np.eye(w-1),LG)
        B=np.kron(LD-2*(1-c)*np.eye(w-1),eyeM)+np.kron(np.eye(w-1),LG)
        ea=np.linalg.eigvalsh(A);eb=np.linalg.eigvalsh(B)
        assert ea[0]>0
        assert abs(eb[0])<1e-12 and eb[1]>0
        u=np.zeros((w+1,M,4))
        for t in range(w+1):
            u[t,:,0]=np.cos(t*theta);u[t,:,1]=np.sin(t*theta)
        def V(z):
            longitudinal=np.sum(1-np.sum(z[:-1]*z[1:],axis=2))
            transverse=sum(np.sum(1-np.sum(z[1:-1,i]*z[1:-1,j],axis=1)) for i,j in edges)
            return longitudinal+transverse
        E0=V(u)
        assert abs(E0-M*w*(1-c))<1e-12
        for _ in range(15):
            coord=rng.normal(size=(3,w-1,M));coord/=np.linalg.norm(coord)
            tangent=np.zeros_like(u)
            for t in range(1,w):
                tangent[t,:,0]=-np.sin(t*theta)*coord[0,t-1]
                tangent[t,:,1]=np.cos(t*theta)*coord[0,t-1]
                tangent[t,:,2]=coord[1,t-1]
                tangent[t,:,3]=coord[2,t-1]
            norm=np.linalg.norm(tangent,axis=2)
            def varied(s):
                return np.cos(s*norm)[:,:,None]*u+(s*np.sinc(s*norm/np.pi))[:,:,None]*tangent
            step=2e-4
            numerical=(V(varied(step))+V(varied(-step))-2*E0)/(step*step)
            a,b,d=[z.ravel() for z in coord]
            exact=float(a@A@a+b@B@b+d@B@d)
            error=abs(numerical-exact)
            assert error<2e-5
            max_fd_error=max(max_fd_error,error)
            fd_count+=1
        A0=np.kron(LD,eyeM)+np.kron(np.eye(w-1),LG)
        logC=math.log(M*w)+1.5*np.linalg.slogdet(A0)[1]-.5*np.linalg.slogdet(A)[1]-np.sum(np.log(eb[1:]))
        spectrum.append({"w":w,"M":M,"min_A":float(ea[0]),"B_zero_eigenvalue":float(eb[0]),"min_positive_B":float(eb[1]),"log_C":float(logC)})
    results["G4_actual_full_band"]={"exact_rational_w3_M16_rank_B":2*M-1,"exact_zero_modes_in_full_Hessian":2,"finite_difference_cases":fd_count,"max_finite_difference_error":max_fd_error,"spectra":spectrum,"passed":True,"scope":"all transverse edges of 4x4 torus retained; coherent deterministic exterior, no outer probability"}


def character_check():
    mp.mp.dps=150
    rows=[]
    tail_logs=[]
    asymptotic_errors={w:[] for w in (3,4,5,8)}
    for beta_int in (10,20,40,80):
        beta=mp.mpf(beta_int)
        N=4*beta_int+40
        I1=mp.besseli(1,beta)
        ratios=[mp.besseli(d,beta)/I1 for d in range(1,N+1)]
        for w in (3,4,5,8):
            terms=[mp.mpf(d*d)*ratios[d-1]**w for d in range(1,N+1)]
            plus=mp.fsum(terms)
            minus=mp.fsum(term if i%2==0 else -term for i,term in enumerate(terms))
            assert minus>0
            ratio=minus/plus
            theta=mp.pi/w
            C=2*w*mp.sin(theta)**2/mp.cos(theta)**(mp.mpf(w-1)/2)
            energy=w*(1-mp.cos(theta))
            scaled=ratio*mp.exp(beta*energy)/beta
            relative=abs(scaled/C-1)
            d=N+1
            term_bound=mp.mpf(d*d)*((beta/2)**(d-1)/mp.factorial(d))**w
            q=mp.mpf((d+1)**2)/d**2*(beta/(2*(d+1)))**w
            tail=term_bound/(1-q)
            assert tail < abs(minus)*mp.mpf('1e-40')
            tail_logs.append(float(mp.log10(tail/abs(minus))))
            rows.append({"beta":beta_int,"w":w,"ratio":mp.nstr(ratio,24),"scaled_constant":mp.nstr(scaled,20),"predicted_C":mp.nstr(C,20),"relative_error":float(relative),"tail_bound_relative_to_numerator":mp.nstr(tail/abs(minus),6)})
            asymptotic_errors[w].append(float(relative))
    for w,errors in asymptotic_errors.items():
        assert errors[-1] < errors[0]
        assert errors[-1] < 0.12
    # Exact trigonometric determinant identities are numerically cross-checked for several widths.
    max_det_error=0.0
    for w in range(3,21):
        theta=mp.pi/w
        prod=mp.fprod(2*(mp.cos(theta)-mp.cos(k*theta)) for k in range(2,w))
        claimed=w/(2*mp.sin(theta)**2)
        max_det_error=max(max_det_error,float(abs(prod/claimed-1)))
        assert abs(prod/claimed-1)<mp.mpf('1e-140')
    results["G5_SU2_character_chain"]={"cases":len(rows),"mpmath_decimal_digits":150,"rows":rows,"largest_log10_relative_character_tail":max(tail_logs),"max_relative_det_identity_error":max_det_error,"passed":True,"scope":"auxiliary M=1 exact character formula evaluated at high precision, not transverse Wilson integration; Bessel evaluations not interval-certified"}


if __name__=="__main__":
    for check in (exact_row_tv,full_bridge_check,quadratic_capacity,quartic_capacity,actual_band_hessian,character_check):
        check()
        print(check.__name__+": PASS",flush=True)
    results["all_passed"]=True
    (ROOT/"CHECKS.json").write_text(json.dumps(results,indent=2)+"\n")
    print("ALL CHECKS PASS",flush=True)
