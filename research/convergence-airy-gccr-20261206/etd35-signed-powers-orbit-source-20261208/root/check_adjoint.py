"""ETD34 geometry and continuous adjoint diagnostics; no Wilson Gibbs."""
import json
import math
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import ive, i0e

HERE=Path(__file__).resolve().parent
RNG=np.random.default_rng(2026120834)

def unit(n=1):
    x=RNG.normal(size=(n,4)); x/=np.linalg.norm(x,axis=1)[:,None]
    return x[0] if n==1 else x

def mul(a,b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]

def inv(a): return a*np.array([1,-1,-1,-1])

def adj(q):
    w,x=q[0],q[1:]
    cross=np.array([[0,-x[2],x[1]],[x[2],0,-x[0]],[-x[1],x[0],0]])
    return (w*w-x@x)*np.eye(3)+2*np.outer(x,x)+2*w*cross

def anchor(a,b):
    x,y=a[1:],b[1:]; ll=x@x+y@y
    nn=2*np.linalg.norm(np.cross(x,y))**2
    mat=4*(ll*np.eye(3)-np.outer(x,x)-np.outer(y,y))
    kap=0.0 if ll==0 else 4*nn/(ll+math.sqrt(max(0,ll*ll-2*nn)))
    return kap,mat,nn,ll

def av(h):
    return 0.25-h*h/96 if h<1e-6 else float(ive(2,h)/ive(1,h)/h)

def moment_checks():
    err=0.; margin_min=float("inf")
    for _ in range(6000):
        ha,hb=np.exp(RNG.uniform(-8,8,2)); aa,ab=av(ha),av(hb)
        ba,bb=1-4*aa,1-4*ab; x,y=unit()[1:],unit()[1:]
        ma=aa*np.eye(3)+ba*np.outer(x,x); mb=ab*np.eye(3)+bb*np.outer(y,y)
        el=np.trace(ma)+np.trace(mb)
        en=2*(np.trace(ma)*np.trace(mb)-np.trace(ma@mb))
        explicit=(12*aa*ab+4*aa*bb*(y@y)+4*ab*ba*(x@x)
                  +2*ba*bb*((x@x)*(y@y)-(x@y)**2))
        err=max(err,abs(en-explicit)); margin=en-2*min(aa,ab)*el
        margin_min=min(margin_min,margin)
        assert margin>=-2e-13 and abs(en-explicit)<=2e-13
    return {"cases":6000,"formula_error":float(err),"minimum_margin":float(margin_min)}

def quaternion_checks():
    err=0.
    for _ in range(6000):
        a,b=unit(2); kap,mat,nn,ll=anchor(a,b); ra,rb=adj(a),adj(b)
        direct=(np.eye(3)-ra).T@(np.eye(3)-ra)+(np.eye(3)-rb).T@(np.eye(3)-rb)
        err=max(err,np.max(abs(mat-direct)),abs(np.linalg.eigvalsh(mat)[0]-kap))
        x,y=a[1:],b[1:]
        proj2=y@y-(x@y)**2/(x@x) if x@x>=y@y else x@x-(x@y)**2/(y@y)
        assert kap+1e-12>=2*proj2
        assert kap<=4*(y@y-(x@y)**2/(x@x))+1e-12
        c,d=unit(2); k2,m2,_,_=anchor(c,d); rp=adj(unit())
        assert np.linalg.eigvalsh(mat+rp@m2@rp.T)[0]+1e-12>=kap+k2
    assert err<1e-11
    return {"cases":6000,"max_anchor_error":float(err)}

def log_f0_scaled(h):
    return 0.0 if h==0 else math.log(2*float(ive(1,h))/h)

def projection_checks():
    worst=0.
    for _ in range(12000):
        h=math.exp(RNG.uniform(-8,13)); ratio=RNG.random()
        a,b=h*ratio,h*math.sqrt(1-ratio*ratio); r=.5*RNG.random()
        t=b*math.sqrt(1-r*r)
        ld=a*r+t-h+math.log(float(i0e(t)))-math.log(math.pi)-log_f0_scaled(h)
        rel=math.exp(ld)/(8*(1+h)); worst=max(worst,rel)
        assert rel<=1+1e-12
    norms=[]
    for h,ratio in product([0.,.3,3.,30.,300.,1000.],[0.,.5,1.]):
        a,b=h*ratio,h*math.sqrt(1-ratio*ratio); den=math.exp(log_f0_scaled(h))
        def integrand(r):
            t=b*math.sqrt(max(0.,1-r*r))
            return 2*r*math.exp(a*r+t-h)*float(i0e(a*r))*float(i0e(t))/den
        val,est=quad(integrand,0,1,epsabs=2e-11,epsrel=2e-11,limit=300)
        assert abs(val-1)<3e-9
        norms.append({"h":h,"field_fraction":ratio,"integral":val,"error_estimate":est})
    for h in np.r_[0.,np.geomspace(1e-6,1e5,1000)]:
        assert math.exp(log_f0_scaled(float(h)))+1e-15>=4/(3*math.pi*math.e)/(1+h)**1.5
    for t in np.r_[0.,np.geomspace(1e-7,1e6,1000)]:
        assert float(i0e(t))<=math.sqrt(2)/math.sqrt(1+t)+1e-13
    return {"density_cases":12000,"max_bound_ratio":worst,
            "normalizations":norms,"bessel_bound_cases":2002}

def geometry(shape):
    verts=list(product(*(range(n) for n in shape)))
    def shift(x,mu):
        y=list(x);y[mu]=(y[mu]+1)%shape[mu];return tuple(y)
    faces=[]
    for x in verts:
        for mu,nu in combinations(range(4),2):
            faces.append([(x,mu),(shift(x,mu),nu),(shift(x,nu),mu),(x,nu)])
    return verts,shift,faces

def incidence_checks():
    total=0; rows=[]
    for shape in [(4,4,4,4),(8,4,4,4),(8,8,4,8),(5,6,4,7)]:
        verts,shift,faces=geometry(shape);total+=len(faces)
        count=Counter(e for f in faces for e in f);assert all(v==6 for v in count.values())
        seeds=list(product(*(range(0,4*(shape[j]//4),4) for j in (0,1,3))))
        private=set()
        for xyz in seeds:
            x=(xyz[0],xyz[1],0,xyz[2])
            private.update([(shift(x,1),0),(shift(x,3),0)])
        for xyz in seeds:
            x=(xyz[0],xyz[1],0,xyz[2])
            for nu in [1,3]:
                loop={(x,0),(shift(x,0),nu),(shift(x,nu),0),(x,nu)}
                assert loop&private=={(shift(x,nu),0)}
        assert all(len(set(f)&private)<=1 for f in faces)
        rows.append({"shape":shape,"faces":len(faces),"slice_seeds":len(seeds),
                     "private_links":len(private)})
    return {"original_4d_faces":total,"geometries":rows}

def partition_checks():
    cases=0
    for length in range(4,97):
        n=length//4
        for r in range(1,n+1):
            chunks=[r]*(n//r);chunks[-1]+=n%r;total=offset=0
            for j,c in enumerate(chunks):
                width=4*c+(length%4 if j==len(chunks)-1 else 0)
                assert r<=c<=2*r-1 and width<=8*r-1
                assert 4*(c-1)+1<width
                total+=width;offset+=c
            assert total==length and offset==n;cases+=1
    return {"one_axis_partitions":cases}

def spatial_checks():
    outputs=[];worst_gauge=0.
    for size in [2,3,4]:
        verts=list(product(range(size),repeat=3));idx={x:i for i,x in enumerate(verts)}
        edges=[]
        for x in verts:
            for mu in range(3):
                if x[mu]+1<size:
                    y=list(x);y[mu]+=1;edges.append((x,tuple(y),mu))
        for trial in range(4):
            us={(x,mu):unit() for x,y,mu in edges}
            def link(x,mu):return us[(x,mu)]
            def step(x,mu):
                y=list(x);y[mu]+=1;return tuple(y)
            def plaq(mu,nu):
                x=(0,0,0)
                return mul(mul(mul(link(x,mu),link(step(x,mu),nu)),
                               inv(link(step(x,nu),mu))),inv(link(x,nu)))
            ka,mat,_,_=anchor(plaq(0,1),plaq(0,2));n=len(verts)
            lap=np.zeros((3*n,3*n))
            for x,y,mu in edges:
                ix=slice(3*idx[x],3*idx[x]+3);iy=slice(3*idx[y],3*idx[y]+3)
                rr=adj(link(x,mu))
                lap[ix,ix]+=np.eye(3);lap[iy,iy]+=np.eye(3)
                lap[ix,iy]-=rr;lap[iy,ix]-=rr.T
            ev=np.linalg.eigvalsh(lap)[0]
            lower=ka/(n*(math.sqrt(8)+math.sqrt(ka*3*(size-1)))**2)
            assert ev+1e-11>=lower
            f=RNG.normal(size=(n,3))
            energy=sum(np.linalg.norm(f[idx[x]]-adj(link(x,mu))@f[idx[y]])**2
                       for x,y,mu in edges)
            gauges={x:unit() for x in verts}
            ff=np.array([adj(gauges[x])@f[idx[x]] for x in verts]);transformed=0.
            for x,y,mu in edges:
                up=mul(mul(gauges[x],link(x,mu)),inv(gauges[y]))
                transformed+=np.linalg.norm(ff[idx[x]]-adj(up)@ff[idx[y]])**2
            worst_gauge=max(worst_gauge,abs(energy-transformed))
            outputs.append({"open_box_side":size,"kappa":ka,"true_min_eigenvalue":float(ev),
                            "proved_lower_bound":lower})
    return {"open_box_connection_cases":len(outputs),"cases":outputs,
            "max_gauge_energy_error":worst_gauge,
            "scope":"Open boxes test deterministic comparison; not periodic Wilson sampling."}

def inverse_checks():
    rows=[]
    for p in [.1,.5,.9,1.,1.1,1.5,1.9]:
        val1,_=quad(lambda s:s**(1-p),0,1,epsabs=1e-11)
        val2,_=quad(lambda s:(2-s)*s**(-p),1,2,epsabs=1e-11)
        formula=2*math.log(2) if p==1 else (2**(2-p)-2)/((1-p)*(2-p))
        assert abs(val1+val2-formula)<2e-10
        rows.append({"power":p,"uniform_sum_integral":val1+val2,"formula":formula})
    divergence=[{"epsilon":10.**(-k),"haar_rayleigh_truncated_inverse_lower":k*math.log(10)/4}
                for k in range(1,13)]
    return {"redundant_inverse_quadratures":rows,"single_pair_divergence_controls":divergence,
            "note":"Divergence is proved from the linear lower CDF, not a finite numerical trend."}

def main():
    result={"status":"PASS","seed":2026120834,
            "scope":"Exact geometry and ordinary floating diagnostics; no interval/Lean/full Wilson Gibbs",
            "moments":moment_checks(),"algebra":quaternion_checks(),
            "projection":projection_checks(),"incidence":incidence_checks(),
            "partitions":partition_checks(),"spatial":spatial_checks(),"inverse":inverse_checks()}
    (HERE/"ADJOINT-CHECKS.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    main()
