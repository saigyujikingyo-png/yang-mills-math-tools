"""Whole-information rank and conservative cost targets on the same circular wave."""
import numpy as np
from scipy.stats import t as student
from analysis import data,decompose,form,interval,squared_endpoints,TRIALS,one

def minus(a,b):return [a[0]-b[1],a[1]-b[0]]
def plus(a,b):return [a[0]+b[0],a[1]+b[1]]
def mul(a,b):
    t=[x*y for x in a for y in b]
    return [min(t),max(t)]

def report():
    source,cost=data();out=[]
    for i,(side,c) in enumerate(((4,.053988),(6,.047070))):
        m=decompose(side,source[i].mean(1),cost[i].mean(1),c)
        w=list(TRIALS.values());s=[np.array([1.,0.]),np.array([-c,1.])]
        q=student.ppf(1-.05/40,31)
        l=[[interval(form(m["L"],a,b),q) for b in s] for a in w]
        b=[[interval(form(m["A"],a,v),q) for v in s] for a in s]
        g=[[interval(form(m["W"],a,v),q) for v in w] for a in w]
        det=minus(mul(l[0][0],l[1][1]),mul(l[0][1],l[1][0]))
        def adj_form(j,k):
            a,x=l[0][j],l[0][k];d,y=l[1][j],l[1][k]
            return minus(plus(mul(g[1][1],mul(a,x)),mul(g[0][0],mul(d,y))),
                         mul(g[0][1],plus(mul(a,y),mul(x,d))))
        den=minus(plus(mul(b[1][1],adj_form(0,0)),mul(b[0][0],adj_form(1,1))),
                  mul([2,2],mul(b[0][1],adj_form(0,1))))[1]
        assert den>0
        row=one(s[1],w[1],m,side,c);p=row["endpoints"]
        c2=squared_endpoints(p["C"])[0]
        out.append(dict(side=side,critical=float(q),det_interval=det,
                        whole_space_relative=squared_endpoints(det)[0]/den,
                        original_frozen_D_lower=c2/p["W"][1],D_upper_sufficient=c2/p["H"][1],
                        H_upper_sufficient=c2/p["D"][1],L=l,A=b,G=g))
    return out

if __name__=="__main__":
    import json
    print(json.dumps(report(),indent=2))
