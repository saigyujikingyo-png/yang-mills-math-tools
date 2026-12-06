#!/usr/bin/env python3
"""Exact finite controls for NR10. No Monte Carlo or continuum certificate."""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import json, math

if not __debug__:
    raise SystemExit("Exact checks require assertions; run without -O.")

I=(F(1),F(0))
def mul(z,w):return (z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0])
def inv(z):return (z[0],-z[1])
def power(z,n):
    r=I
    for _ in range(n):r=mul(r,z)
    return r

def geometry(N):
    sites=list(product(*(range(n) for n in N)))
    def plus(x,i):
        y=list(x);y[i]=(y[i]+1)%N[i];return tuple(y)
    faces=[(x,i,j) for x in sites for i,j in combinations(range(4),2)]
    def face_edges(p):
        x,i,j=p
        return [(x,i),(plus(x,i),j),(plus(x,j),i),(x,j)]
    def face_trace(p,U):
        a,b,c,d=face_edges(p)
        return mul(mul(mul(U.get(a,I),U.get(b,I)),inv(U.get(c,I))),inv(U.get(d,I)))[0]
    cubes=[(x,dirs) for x in sites for dirs in combinations(range(4),3)]
    def cube_faces(c):
        x,dirs=c;out=[]
        for i,j in combinations(dirs,2):
            k=next(k for k in dirs if k not in (i,j))
            out += [(x,i,j),(plus(x,k),i,j)]
        return out
    def plant(q):
        o=(0,0,0,0);i,j=1,2
        return {(o,i):q,(plus(o,i),j):q,(plus(o,j),i):inv(q),(o,j):inv(q)}
    o=(0,0,0,0);dirs=(1,2,3)
    cube_edges=set()
    for bits in product((0,1),repeat=3):
        x=list(o)
        for k,b in zip(dirs,bits):x[k]=b
        for mu in dirs:
            if x[mu]==0:cube_edges.add((tuple(x),mu))
    assert len(cube_edges)==12
    affected=sum(bool(set(face_edges(p))&cube_edges) for p in faces)
    assert affected==54,(N,affected)

    t=F(1989123674,10**10)
    q=((1-t*t)/(1+t*t),2*t/(1+t*t))
    assert q[0]**2+q[1]**2==1
    U=plant(q)
    traces={p:face_trace(p,U) for p in faces}
    negative={p for p,w in traces.items() if w<0}
    assert len(negative)==1 and ((o,1,2) in negative)
    nontrivial=[w for w in traces.values() if w!=1]
    assert len(nontrivial)==21
    monopoles=[c for c in cubes if sum(p in negative for p in cube_faces(c))%2]
    assert len(monopoles)==4
    action=sum((1-w for w in traces.values()),F(0))
    formula=1-power(q,4)[0]+20*(1-q[0])
    assert action==formula and action<F(2522410,10**6)
    assert action>F(2522409,10**6)
    # Robust local event for the genuine conditional-law theorem.
    robust=(F(4,5),F(3,5));v=plant(robust)
    ct=[face_trace(p,v) for p in cube_faces((o,dirs))]
    assert sorted(ct)==[F(-527,625)]+[F(4,5)]*4+[F(1)]
    radius=F(1,16)
    assert all(abs(w)>4*radius for w in ct)
    # A disjoint family of cube link sets: spacing two in spatial axes.
    origins=[(t,x,y,z) for t in range(N[0])
             for x in range(0,2*(N[1]//2),2)
             for y in range(0,2*(N[2]//2),2)
             for z in range(0,2*(N[3]//2),2)]
    occupied=set()
    for origin in origins:
        block={(tuple((a+b)%n for a,b,n in zip(x,origin,N)),mu)
               for x,mu in cube_edges}
        assert not (block & occupied)
        occupied |= block
    assert len(origins)==N[0]*(N[1]//2)*(N[2]//2)*(N[3]//2)
    return {'periods':N,'cube_edges':12,'affected_plaquettes':affected,
            'trial_nontrivial_plaquettes':len(nontrivial),
            'trial_negative_plaquettes':len(negative),'trial_monopoles':len(monopoles),
            'trial_action_exact':str(action),'trial_action_display_only':float(action),
            'robust_cube_traces':list(map(str,ct)),
            'disjoint_cubes':len(origins)}

def main():
    geometry_cases=[geometry(N) for N in [(3,3,3,3),(4,4,4,4),(6,6,6,6)]]
    # Full support mixture: diverging expected count with nonvanishing void.
    void_controls=[]
    for n in (2,4,16,64):
        eps=F(1,n*n)
        mean=F(n,2)*(eps+F(1,2))
        void=(1-eps)**n/2+F(1,2)**(n+1)
        assert mean>F(n,4)
        assert void>F(1,2)*(1-F(1,n))
        void_controls.append({'n':n,'mean':str(mean),'void':str(void),
                              'void_lower_bound':str(F(1,2)*(1-F(1,n)))})
    # Explicit elementary Haar cap and scaling constants.
    r=F(1,16);cap=r**3/24
    assert cap==F(1,98304)
    assert F(12,11)*F(22,7)**2<108
    discrepancy=(F(2156,10000)-F(20532,100000))/F(4,10000)
    assert discrepancy==F(257,10)
    out={
      'status':'EXACT-FINITE-CONTROLS-PASS',
      'acceptance':'Fraction arithmetic and actual periodic face/cube incidence; floats are display only',
      'geometry_cases':geometry_cases,
      'local_event_haar_lower_bound':str(cap**12),
      'conditional_defect_lower_bound':'98304^(-12) exp(-108 beta)',
      'first_moment_void_countercontrols':void_controls,
      'published_density_comparison':{
         'published':'0.2156(4)','reported_neon':'0.20532',
         'difference_in_published_standard_errors_only':str(discrepancy),
         'interpretation':'Not a significance test: Neon errors, autocorrelation, geometry and matching conventions are missing.'},
      'iid_zero_of_30_95percent_upper_display_only':1-math.exp(math.log(.05)/30),
      'scope':'No user MC or optimization reproduced; no continuum monopole-density/Poisson conclusion.'
    }
    Path(__file__).with_name('NR10-CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'status':out['status'],'geometries':len(geometry_cases),
                     'void_controls':len(void_controls),'conditional_exponent':108}))

if __name__=='__main__':main()
