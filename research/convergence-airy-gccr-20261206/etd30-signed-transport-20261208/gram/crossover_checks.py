#!/usr/bin/env python3
"""G6 deterministic boundary-tilt and continuous SU(2) character diagnostics.

The character representation is exact; mpmath evaluation is high precision,
not interval arithmetic. The numerical chain is M=1, not a transverse Gibbs run.
"""
from pathlib import Path
import json
import math
import mpmath as mp
import numpy as np

ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(2026120836)
out={"scope":"G6 fixed-geometry diagnostic; no interacting Gibbs samples; no interval certificate"}

def tilt_identity():
    max_error=0.0
    for _ in range(80):
        w=int(rng.integers(3,9));side=4;M=side*side
        u=rng.normal(size=(w+1,M,4));u/=np.linalg.norm(u,axis=2)[:,:,None]
        u[0]=[1,0,0,0];u[-1]=[-1,0,0,0]
        eps=float(rng.uniform(0,.4));beta=float(rng.uniform(1,100))
        v=u.copy();v[-1]=[-math.cos(eps),math.sin(eps),0,0]
        # All transverse terms coincide exactly; still evaluate them explicitly.
        edges=[(a*side+b,((a+1)%side)*side+b) for a in range(side) for b in range(side)]
        edges += [(a*side+b,a*side+(b+1)%side) for a in range(side) for b in range(side)]
        def energy(x):
            return np.sum(1-np.sum(x[:-1]*x[1:],axis=2))+sum(np.sum(1-np.sum(x[1:-1,i]*x[1:-1,j],axis=1)) for i,j in edges)
        exact=beta*(energy(u)-energy(v))
        tilt=beta*math.sin(eps)*np.sum(u[-2,:,1])+beta*(1-math.cos(eps))*np.sum(u[-2,:,0])
        err=abs(exact-tilt);max_error=max(max_error,err)
        assert err<2e-10
    out["boundary_tilt"]={"cases":80,"M":16,"max_log_identity_error":max_error,"arithmetic":"ordinary floating identity test with every transverse edge retained","passed":True}

def character_crossover():
    mp.mp.dps=180
    rows=[];errors={};max_tail=mp.mpf(0)
    for beta_int in (20,40,80):
        beta=mp.mpf(beta_int);N=4*beta_int+40
        ratio=[mp.besseli(d,beta)/mp.besseli(1,beta) for d in range(1,N+1)]
        for w in (3,4,6):
            powers=[r**w for r in ratio]
            at0=mp.fsum(mp.mpf(d*d)*powers[d-1] for d in range(1,N+1))
            atpi=mp.fsum(mp.mpf((-1)**(d-1)*d*d)*powers[d-1] for d in range(1,N+1))
            for sf in (0,.25,.5,1,2,4):
                s=mp.mpf(sf);eps=s/beta
                if s==0:
                    near0,nearpi=at0,atpi
                else:
                    chars=[mp.sin(d*eps)/mp.sin(eps) for d in range(1,N+1)]
                    near0=mp.fsum(d*chars[d-1]*powers[d-1] for d in range(1,N+1))
                    nearpi=mp.fsum(((-1)**(d-1))*d*chars[d-1]*powers[d-1] for d in range(1,N+1))
                assert nearpi>0 and near0>0
                x=s*mp.sin(mp.pi/w)
                phi=mp.sinh(x)/x if x else mp.mpf(1)
                crossover=nearpi/atpi
                err=abs(crossover/phi-1)
                errors.setdefault((w,sf),[]).append(float(err))
                d=N+1
                a=mp.mpf(d*d)*((beta/2)**(d-1)/mp.factorial(d))**w
                q=mp.mpf((d+1)**2)/d**2*(beta/(2*(d+1)))**w
                tail=a/(1-q)
                reltail=tail/min(atpi,nearpi)
                max_tail=max(max_tail,reltail)
                assert reltail<mp.mpf('1e-50')
                rows.append({"beta":beta_int,"w":w,"s":sf,"crossover_ratio":mp.nstr(crossover,20),"Phi":mp.nstr(phi,20),"relative_error":float(err),"near_same_ratio":mp.nstr(near0/at0,20),"actual_sign_pair_ratio":mp.nstr(nearpi/near0,24)})
    for (w,s),vals in errors.items():
        if s:
            assert vals[-1]<vals[0]
            assert vals[-1]<.1
        else:
            assert vals==[0.,0.,0.]
    out["character_crossover"]={"cases":len(rows),"mpmath_digits":180,"largest_relative_character_tail":mp.nstr(max_tail,8),"rows":rows,"passed":True,"scope":"auxiliary M=1; bounded s grid is a diagnostic, analytic uniformity proved separately"}

if __name__=="__main__":
    tilt_identity();print("tilt_identity: PASS",flush=True)
    character_crossover();print("character_crossover: PASS",flush=True)
    out["all_passed"]=True
    (ROOT/"CROSSOVER-CHECKS.json").write_text(json.dumps(out,indent=2)+"\n")
    print("ALL CROSSOVER CHECKS PASS",flush=True)
