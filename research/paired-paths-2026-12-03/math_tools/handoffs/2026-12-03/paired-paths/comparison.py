"""Exact rational Barker comparison and a numerical independent affinity decomposition."""
from fractions import Fraction as Q
import json
import numpy as np
from paired_test import arm

def main():
    rows=0
    for x in (1,2,5,9,25):
        for y in (1,2,7,16,123):
            for z in (1,3,5,8,11):
                f=[Q(i,x+2*y+z) for i in (x,2*y,z)]
                g=[Q(i,x+y+z) for i in (z,x,y)]
                r=Q(x,y)
                rho=[(a+r*b)/(1+r) for a,b in zip(f,g)]
                b=sum(a*d/u for a,d,u in zip(f,g,rho))
                assert 1-b==r/(1+r)**2*sum((a-d)**2/u for a,d,u in zip(f,g,rho))
                assert b==sum(a*d/(a+r*d)+d*a/(d+a/r) for a,d in zip(f,g))
                assert 0<b<=1
                rows+=1
    full=0
    for A,B in ((1,6),(7,5),(5,1),(4,4)):
        for coins in ((1,1),(1,-1),(-1,1),(-1,-1)):
            h=[];b=[];inc=[]
            for j in (1,2):
                f,g,_=arm(Q(A),Q(B),j,coins)
                L=(A*f+B*g)/(A+B)
                h.append(np.sqrt(f*g).sum())
                b.append((f*g/L).sum())
                inc.append(((np.sqrt(f*g)-h[-1]*L)**2/L).sum())
                assert abs(b[-1]-h[-1]**2-inc[-1])<1e-12
                forward=(f*(B*g)/(A*f+B*g)).sum()
                backward=(g*(A*f)/(A*f+B*g)).sum()
                assert abs(A*forward-B*backward)<1e-12
            assert abs(sum(b)-2*h[0]*h[1]-(h[0]-h[1])**2-sum(inc))<1e-12
            full+=1
    print(json.dumps(dict(exact_barker=rows,paired_disintegrations=full),indent=2))
if __name__=='__main__':main()
