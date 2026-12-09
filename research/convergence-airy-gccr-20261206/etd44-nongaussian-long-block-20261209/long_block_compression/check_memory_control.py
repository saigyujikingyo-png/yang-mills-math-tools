#!/usr/bin/env python3
"""Exact finite rational Jacobi controls; separate floating time illustration."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import numpy as np
import sympy as sp

HERE=Path(__file__).resolve().parent


def exact_model(r,L):
    b=r/(1+r)**2
    a=2*b
    d=sp.diag(*([a]*L))
    for i in range(L-1):
        d[i,i+1]=d[i+1,i]=b
    f=(r/b)*(1-r**(2*L))/(1-r**(2*L+2))
    assert (sp.eye(L)-d).inv()[0,0] == f
    a0=1-b*b*f
    t=sp.diag(a0,d)
    t[0,1]=t[1,0]=b
    v=sp.Matrix([1]+[(r**j-r**(2*L+2-j))/(1-r**(2*L+2)) for j in range(1,L+1)])
    assert t*v == v
    assert (d.inv())[0,0] == L/(b*(L+1))
    assert a0-b*b*d.inv()[0,0] > 0
    assert 1/(v.T*v)[0] >= 1-r*r
    return t,d,b,f


def main():
    exact=[]
    for r in (sp.Rational(1,16),sp.Rational(1,32),sp.Rational(1,64)):
        for L in (3,5,7):
            t,d,b,f=exact_model(r,L)
            delta=4*b
            kr=1+b*b/(1-b*r-delta)**2
            cr=b*r*(1-r*r)**2/kr
            for m in range(1,L):
                fm=(r/b)*(1-r**(2*m))/(1-r**(2*m+2))
                e=b*b*(f-fm)
                assert e/kr >= cr*r**(2*m)
                s=t[:m+1,:m+1]
                for k in range(2*m+2):
                    assert (t**k)[0,0] == (s**k)[0,0]
                assert (t**(2*m+2))[0,0] != (s**(2*m+2))[0,0]
                exact.append({"r":str(r),"L":L,"m":m,"delta":str(delta),
                              "root_defect_lower_bound":str(cr*r**(2*m)),
                              "matched_moment_order":2*m+1})
    times=[]
    r=sp.Rational(1,16)
    t,d,b,f=exact_model(r,8)
    tf=np.array(t,dtype=float)
    ev,vec=np.linalg.eigh(tf)
    ev[-1]=1.0  # The exact rational construction proves this eigenvalue.
    for m in (1,2,3):
        s=tf[:m+1,:m+1]
        es,vs=np.linalg.eigh(s)
        for n in (1000,1000000,1000000000):
            true=float(np.dot(vec[0,:]**2,ev**n))
            approx=float(np.dot(vs[0,:]**2,es**n))
            times.append({"m":m,"steps":n,"actual_endpoint":true,
                          "compressed_endpoint":approx,"error":abs(true-approx),
                          "compressed_perron":float(es[-1])})
    # A two-sector regression for self-normalizing the approximate operator.
    mats=[]
    for r in (sp.Rational(1,16),sp.Rational(1,32)):
        t,_,_,_=exact_model(r,4)
        mats.append(np.linalg.eigvalsh(np.array(t[:2,:2],dtype=float)))
    sectors=[]
    for n in (10**4,10**6,10**8):
        approximate_roots=np.sort(np.concatenate([mats[0],(1-1/n)*mats[1]]))
        sectors.append({"steps":n,"actual_second_power":float(np.exp(n*np.log1p(-1/n))),
                        "compressed_normalized_second_power":float((approximate_roots[-2]/approximate_roots[-1])**n),
                        "compressed_perron_from_second_sector":bool((1-1/n)*mats[1][-1]>mats[0][-1])})
    result={"status":"PASS", "exact_cases":exact,
            "exact_case_count":len(exact),"floating_time_diagnostics":times,
            "two_sector_diagnostics":sectors,
            "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope":"rational finite positive Jacobi model, not Wilson dynamics",
            "new_event_credit":0}
    (HERE/"memory_control_results.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"status":"PASS","exact_cases":len(exact),"time_diagnostics":len(times),"two_sector_diagnostics":len(sectors)}))


if __name__=="__main__":
    main()
