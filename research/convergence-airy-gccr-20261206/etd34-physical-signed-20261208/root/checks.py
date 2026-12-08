#!/usr/bin/env python3
"""ETD34 root proof diagnostics; not a 4D Gibbs or interval certificate."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import math
import numpy as np
import scipy.linalg as la
from scipy.special import ive
import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = {"scope": "Exact rational Haar/inertia controls plus floating finite positive-operator and continuous quadrature diagnostics. No Wilson Gibbs simulation, interval eigenvalue proof, external model review, or Lean run."}
count = 0

def require(ok, message):
    global count
    count += 1
    if not ok:
        raise AssertionError(message)

def close(a, b, tol=2e-10):
    require(np.max(np.abs(np.asarray(a)-np.asarray(b))) < tol, "floating identity")

def eig(a):
    return la.eigvalsh((a+a.T)/2)[::-1]

def perron(a):
    values, vecs = la.eigh((a+a.T)/2)
    v = vecs[:, -1]
    if v.sum() < 0:
        v = -v
    require(np.min(v) > 0, "strict Perron vector")
    return values[-1], v

def half_matrix(p, pi):
    return np.sqrt(pi)[:, None] * p / np.sqrt(pi)[None, :]

def finite_operator_checks():
    rng = np.random.default_rng(34012026)
    hh = np.array([[(-1)**((a & b).bit_count()) for b in range(4)] for a in range(4)])
    kh = (hh*np.array([1., .23, .16, .07]))@hh.T/4
    require(np.min(kh)>0, "positive center convolution")
    records = []
    worst = 0.
    for case in range(12):
        v = rng.uniform(.8, 1.6, 3)
        w = rng.uniform(.2, .8, 3)
        z = rng.uniform(.1, .5, 3)
        core = np.outer(v,v)+np.outer(w,w)
        ky = core + .05*np.outer(z,z)
        kappa = float(np.min(core/ky))
        m = np.tile(rng.uniform(.5, 1.5, 3), 4)
        a = m[:,None]*np.kron(kh,ky)*m[None,:]
        aj = m[:,None]*np.kron(kh,core)*m[None,:]
        lam, omega = perron(a)
        require(eig(a-aj)[-1] > -1e-11, "positive omitted kinetic remainder")
        # Exact Gauss-complement zero modes in a two-point compact-group control.
        pg = np.ones((2,2))/2
        raw = np.kron(a,pg)
        close(eig(raw)[:12], eig(a))
        close(eig(raw)[12:], np.zeros(12))
        for n in (1,3,5):
            q=(n-1)//2
            aq=np.linalg.matrix_power(a,q)
            l=np.linalg.matrix_power(a,n)
            cut=aq@aj@aq
            big=lam**n
            aa,u=perron(cut)
            eps=1-kappa
            require(np.min(cut-kappa*l)>-1e-8*big, "pointwise cut lower")
            require(eig(l-cut)[-1]>-1e-9*big, "central-cut form order")
            norm=la.norm(l-cut,2)/big
            require(norm <= eps+1e-10, "relative full operator tail")
            qq=eig(l)/big
            rr=eig(cut)/aa
            require(np.all(qq >= kappa*rr-1e-9), "lower full spectrum")
            require(np.all(qq <= rr+eps+1e-9), "upper full spectrum")
            require(np.max(qq[8:]) <= eps+1e-9, "omitted physical rank tail")
            # R3: actual common-cap law with both row normalizers retained.
            rows=l@u/u
            require(rows.min()>=aa-1e-8*big, "cap lower row")
            require(rows.max()<=aa/kappa+1e-8*big, "cap upper row")
            bu=l/np.sqrt(rows[:,None]*rows[None,:])
            ss=eig(bu)
            require(np.all(qq >= kappa*ss-1e-9), "cap lower minmax")
            require(np.all(qq <= ss/kappa+1e-9), "cap upper minmax")
            for cap in (omega,u):
                r=l@cap/cap
                pi=cap**2*r
                pi/=pi.sum()
                p=l*cap[None,:]/(l@cap)[:,None]
                close(p.sum(axis=1),np.ones(12))
                close(pi[:,None]*p,(pi[:,None]*p).T)
                pibar=pi.reshape(4,3).sum(axis=0)
                sections=rng.integers(0,4,3)
                blocks=[]
                for chi in range(4):
                    signed=sum(hh[chi,h]*p[:3,3*h:3*h+3] for h in range(4))
                    sb=half_matrix(signed,pibar)
                    close(sb,sb.T)
                    require(eig(sb)[-1]>-1e-9, "physical signed block PSD")
                    blocks.extend(eig(sb).tolist())
                    changed=np.empty((3,3))
                    for y in range(3):
                        for zz in range(3):
                            changed[y,zz]=sum(hh[chi,h]*p[3*sections[y]+y,3*(h^sections[zz])+zz] for h in range(4))
                    tau=hh[chi,sections]
                    close(changed,tau[:,None]*signed*tau[None,:])
                    for power in (1,2,4):
                        pk=np.linalg.matrix_power(signed,2*power)
                        pc=np.linalg.matrix_power(changed,2*power)
                        close(np.sum(abs(pk),axis=1),np.sum(abs(pc),axis=1))
                        require(np.max(np.sum(abs(pk),axis=1))<=1+1e-9, "actual marginal absolute row")
                close(sorted(blocks,reverse=True),eig(half_matrix(p,pi)))
            # R4: symmetric nonconstant magnetic completion; no form order assumed.
            fac=np.tile(rng.uniform(.993,.999,3),4)
            kt=.998
            at=kt*fac[:,None]*a*fac[None,:]
            ajt=fac[:,None]*aj*fac[None,:]
            atq=np.linalg.matrix_power(at,q)
            ft=atq@ajt@atq
            c=fac.min()**(2*n)*kt**(n-1)
            d=1-c*kappa
            t=eig(ft)
            tr=t/t[0]
            require(np.min(ft-c*kappa*l)>-1e-9*big, "full polynomial pointwise envelope")
            require(la.norm(l-ft,2)/big<=d+1e-9, "complete polynomial relative tail")
            require(np.all(qq<=tr+d+1e-9), "complete polynomial upper spectrum")
            require(np.all(qq>=c*kappa*tr-d-1e-9), "complete polynomial lower spectrum")
            worst=max(worst,float(np.max(abs(eig(l)/big-(eig(a)/lam)**n))))
            records.append({"case":case,"N":n,"cut_error_budget":eps,"observed_relative_cut_error":norm,"completion_budget":d})
    OUT["finite_positive_operators"]={"cases":len(records),"max_power_spectral_discrepancy":worst,"records":records,"scope":"Finite H=(Z2)^2-equivariant positive controls with exact Gauss-zero structure; not sampled Wilson matrices."}

def sphere_moment(exponents):
    if any(n%2 for n in exponents):
        return F(0)
    aa=[n//2 for n in exponents]
    result=F(1)
    for a in aa:
        for j in range(a):
            result*=F(2*j+1,2)
    for j in range(sum(aa)):
        result/=F(2+j)
    return result

def exact_haar_and_inertia():
    xx=sp.symbols("u0:4")+sp.symbols("v0:4")
    uu,vv=xx[:4],xx[4:]
    aa=4*uu[0]**2-1
    bb=4*vv[0]**2-1
    dot=sum(uu[i]*vv[i] for i in range(1,4))
    ww=1-2*(sum(t*t for t in uu[1:])*sum(t*t for t in vv[1:])-dot**2)
    ff=[sp.Integer(1),aa,aa*bb]
    def haar(poly):
        total=F(0)
        for mon,c in sp.Poly(sp.expand(poly),*xx).terms():
            total+=F(int(c.p),int(c.q))*sphere_moment(mon[:4])*sphere_moment(mon[4:])
        return total
    gram=[[haar(f*g) for g in ff] for f in ff]
    wm=[[haar(f*ww*g) for g in ff] for f in ff]
    for i,j in product(range(3),repeat=2):
        require(gram[i][j]==F(i==j), "exact source Haar Gram")
    require(wm[0][1]==F(1,4),"first exact commutator edge")
    require(wm[1][2]==F(1,6),"second exact commutator edge")
    require(wm[2][0]==F(-1,12),"third exact commutator edge")
    require(wm[0][1]*wm[1][2]*wm[2][0]==F(-1,288),"exact frustrated triangle")
    moment_cases=0
    for aa0 in product(range(4),repeat=4):
        ex=tuple(2*n for n in aa0)
        lhs=F(0)
        for i in range(4):
            ex2=list(ex); ex2[i]+=2
            lhs+=sphere_moment(ex2)
        require(lhs==sphere_moment(ex),"S3 polynomial relation")
        moment_cases+=1
    # Nonorthogonal rational physical-basis acceptance analogue, no float inertia.
    s=sp.Matrix([[1,1,0],[0,1,1],[1,0,1]])
    gd=s.T*s
    hd=s.T*sp.diag(10,3,2)*s
    cong=s.inv().T*(hd-4*gd)*s.inv()
    require(cong==sp.diag(6,-1,-2),"exact one-positive-eigenvalue inertia")
    vvect=s.inv()*sp.Matrix([1,0,0])
    ell=(vvect.T*hd*vvect)[0]/(vvect.T*gd*vvect)[0]
    require(ell==10,"exact neutral Rayleigh lower")
    require(F(4,10)+F(7,100)<1,"rational certificate acceptance")
    for j in range(1,129):
        gam=F(j,1024)
        remainder=gam*gam/(2*(1-gam))
        require(remainder<=gam/F(14),"full exponential rational remainder")
        require(gam/F(12)-remainder>0,"negative edge survives full exponential")
    OUT["exact_rational"]={"haar_source_gram":[[str(v) for v in row] for row in gram],"commutator_matrix":[[str(v) for v in row] for row in wm],"triangle":"-1/288","sphere_relation_cases":moment_cases,"inertia_diagonal":["6","-1","-2"],"rayleigh_lower":"10","finite_control_q_upper":"47/100","scope":"Exact Fraction/SymPy proof identities and finite certificate control; no four-dimensional matrix evaluated."}
    return wm

def continuous_commutator_checks(wm):
    n=36
    theta=np.pi*np.arange(1,n+1)/(n+1)
    x=np.cos(theta); wx=2*np.sin(theta)**2/(n+1)
    z,wz=np.polynomial.legendre.leggauss(36); wz/=2
    xx=x[:,None,None]; yy=x[None,:,None]; zz=z[None,None,:]
    ww=1-2*(1-xx*xx)*(1-yy*yy)*(1-zz*zz)
    weights=wx[:,None,None]*wx[None,:,None]*wz[None,None,:]
    f0=np.ones_like(ww)
    fa=np.broadcast_to(4*xx*xx-1,ww.shape)
    fc=np.broadcast_to((4*xx*xx-1)*(4*yy*yy-1),ww.shape)
    ff=[f0,fa,fc]
    numerical=np.array([[np.sum(weights*f*ww*g) for g in ff] for f in ff])
    target=np.array([[float(v) for v in row] for row in wm])
    error=float(np.max(abs(numerical-target)))
    require(error<2e-14,"independent continuous Haar moment quadrature")
    table=[]
    for gamma in (1/1024,1/128,1/32,1/16,1/8):
        expw=np.exp(gamma*ww)
        mat=np.array([[np.sum(weights*f*expw*g) for g in ff] for f in ff])
        edges=[mat[0,1],mat[1,2],mat[2,0]]
        require(edges[0]>0 and edges[1]>0 and edges[2]<0,"continuous full exponential cycle")
        require(edges[0]>=5*gamma/28-2e-14 and edges[1]>=2*gamma/21-2e-14 and edges[2]<=-gamma/84+2e-14,"analytic sign margins")
        for beta in (.5,2.,8.,32.):
            r=ive(3,beta)/ive(1,beta)
            kval=np.array([1.,r,r*r])
            physical=np.sqrt(kval[:,None]*kval[None,:])*mat
            close(physical[0,1]*physical[1,2]*physical[2,0],r**3*np.prod(edges),tol=1e-15)
        table.append({"gamma":gamma,"edges":edges,"triangle_product":float(np.prod(edges))})
    OUT["continuous_su2_commutator"]={"quadrature_nodes":[36,36,36],"max_exact_moment_discrepancy":error,"full_exponential_cases":table,"scope":"Deterministic continuous SU2^2 Haar quadrature; sign theorem uses analytic full remainder, not quadrature confidence."}

def main():
    finite_operator_checks()
    wm=exact_haar_and_inertia()
    continuous_commutator_checks(wm)
    OUT["assertions"]=count
    (HERE/"CHECKS.json").write_text(json.dumps(OUT,indent=2)+"\n")
    print(json.dumps({"status":"PASS","assertions":count,"operator_cases":OUT["finite_positive_operators"]["cases"],"exact_triangle":OUT["exact_rational"]["triangle"],"continuous_max_moment_error":OUT["continuous_su2_commutator"]["max_exact_moment_discrepancy"],"scope":OUT["scope"]},indent=2))

if __name__=="__main__":
    main()
