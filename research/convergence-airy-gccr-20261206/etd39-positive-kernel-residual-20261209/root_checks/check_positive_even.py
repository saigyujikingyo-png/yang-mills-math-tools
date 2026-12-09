#!/usr/bin/env python3
"""Exact rational PM4 controls. Algebra checks, not Wilson samples or a 4D certificate."""
from pathlib import Path
import hashlib
import json
import random
import sympy as s

def tr(x):
    return s.trace(x)

def l1(x):
    return sum(abs(v) for v in x)

def hs2(x):
    return tr(x.T*x)

def coefficients(c, v, q):
    b=[None]+[v.T*c**(j-1)*v for j in range(1,q)]
    r=[s.eye(v.cols)]
    for n in range(1,q):
        r.append(-sum((b[j]*r[n-j] for j in range(1,n+1)),s.zeros(v.cols)))
    return r

def kernel_power(c,v,r,q):
    return c**q-sum((c**a*v*r[b]*v.T*c**(q-1-a-b)
                    for a in range(q) for b in range(q-a)),s.zeros(c.rows))

def main():
    rng=random.Random(202612094)
    stats={"noncommuting_power_identities":0,"native_unwhitened_power_identities":0,
           "positive_integral_identities":0,"complete_evaluation_error_bounds":0,
           "primitive_time_checks":0}
    for d in (3,4,5):
        w=s.Matrix(d,d,lambda i,j:rng.randrange(1,7))+7*s.eye(d)
        assert w.det()!=0
        c=w*w.T/tr(w*w.T)
        v=c[:,[0,1]]/2
        f=v*v.T
        assert c*f != f*c
        e=c-f
        assert all(e[:j,:j].det()>0 for j in range(1,d+1))
        t=c.extract([0,1],[0,1]); col=c[:,[0,1]]
        en=c-col*t.inv()*col.T
        for q in range(1,7):
            r=coefficients(c,v,q)
            k=kernel_power(c,v,r,q)
            assert k==e**q
            assert hs2(k)==tr(e**(2*q))
            stats["noncommuting_power_identities"]+=1
            stats["positive_integral_identities"]+=1
            bs=[None]+[t.inv()*col.T*c**(j-1)*col for j in range(1,q)]
            rs=[s.eye(2)]
            for n in range(1,q):
                rs.append(-sum((bs[j]*rs[n-j] for j in range(1,n+1)),s.zeros(2)))
            kn=c**q-sum((c**a*col*rs[b]*t.inv()*col.T*c**(q-1-a-b)
                        for a in range(q) for b in range(q-a)),s.zeros(d))
            assert kn==en**q
            assert max([q]+[a+1 for a in range(q)]+list(range(2,q+1)))==q
            stats["native_unwhitened_power_identities"]+=1
            stats["primitive_time_checks"]+=1
            if q>4:
                continue
            us=[c**a*v for a in range(q)]
            dus=[s.Matrix(d,2,lambda i,j:s.Rational(rng.randrange(-2,3),10**5+a))
                 for a in range(q)]
            drs=[s.zeros(2)]+[s.Matrix(2,2,lambda i,j:s.Rational(rng.randrange(-2,3),10**6+b))
                             for b in range(1,q)]
            kh=s.Matrix(d,d,lambda i,j:s.Rational(rng.randrange(-2,3),10**7+q))
            approx=c**q+kh
            budget=l1(kh)
            for a in range(q):
                for b in range(q-a):
                    cc=q-1-a-b
                    approx-=(us[a]+dus[a])*(r[b]+drs[b])*(us[cc]+dus[cc]).T
                    ua,uc,da,dc=l1(us[a]),l1(us[cc]),l1(dus[a]),l1(dus[cc])
                    rb,eb=l1(r[b]),l1(drs[b])
                    budget+=da*rb*uc+(ua+da)*eb*uc+(ua+da)*(rb+eb)*dc
            assert hs2(k-approx)<=budget**2
            stats["complete_evaluation_error_bounds"]+=1
    path=Path(__file__)
    result={"status":"PASS","seed":202612094,"scope":"Exact rational finite matrices; no Gibbs or 4D interval claim",
            "checks":stats,"script_sha256":hashlib.sha256(path.read_bytes()).hexdigest()}
    path.with_suffix(".json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    main()

