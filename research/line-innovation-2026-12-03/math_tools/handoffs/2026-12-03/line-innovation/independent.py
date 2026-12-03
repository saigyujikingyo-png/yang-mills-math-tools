"""Compile each pair by its actual positions on the circle. No import of the matrix implementation."""
from fractions import Fraction as Q
from pathlib import Path
import json,math
import numpy as np
from scipy.stats import t as student
p=Path(__file__).resolve().parent
def translate(c):
    # Explicit scalar pairing of signed original observables, no G,H,L matrices.
    def at(i,j):return c[...,i,min(j%6,(-j)%6)]
    def pair(X,Y,sign):
        return sum(a*b*at(0,sign*i-j) for i,a in enumerate(X) for j,b in enumerate(Y) if a and b)
    def expand(q):
        a,b=q
        return (-a/32,a,b,-b/32)
    def response(U,s):
        return sum(a*t*at(k+1,i-1) for i,a in enumerate(U) for k,t in enumerate(s) if a and t)
    def row(A,s,B,t,k,e):
        D=sum(a*b*at(i+j+2,0) for i,a in enumerate(s) for j,b in enumerate(t) if a and b)
        V=response(A,t)+response(B,s)
        return V-pair(A,B,1)-(k-1)*pair(A,B,-1)-(Q(1,k)+Q(k-1,k)*e)*D
    s=(Q(1),Q(0)); t=(-Q(13,256),Q(1)); o=(Q(0),Q(1))
    def trial(d):
        a,b=d
        return expand(((27458*a+1348*b)/2**20,(2845*a+415*b)/2**20))
    A,B=trial(s),trial(t)
    V=expand((Q(1,32),Q(0)))
    U=expand((Q(1,640),Q(0)))
    return [row(A,s,A,s,384,Q(1,1024)),row(A,s,B,t,384,Q(1,1024)),row(B,t,B,t,384,Q(1,1024)),
            row(V,s,V,s,32,Q(1,2)),row(U,o,U,o,64,Q(1,16))]
def run():
    E=np.eye(20,dtype=int).reshape(20,5,4).astype(object)
    C=np.array([translate(z) for z in E],dtype=object)
    def f(c):
        # Independent row coefficients and all frames, binary64.
        return np.stack([np.asarray(x,dtype=float) for x in translate(c)],axis=-1)
    d=np.load(p/'fresh6.npz',allow_pickle=False)['x']
    q=f(d)
    reduced=d.reshape(-1,20)@C.astype(float)
    assert np.max(abs(q.reshape(-1,5)-reduced))<1e-16
    report=json.loads((p/'measure.json').read_text())
    u=1/10**16
    n=0
    for k,key in enumerate(('raw_diagnostic','arms')):
        base=report[key]
        z=q[:,:,k].mean(axis=1)
        a=z.mean(axis=0)
        e=z.std(axis=0,ddof=1)/np.sqrt(32)
        h=student.isf(.035/6,31)
        assert 0<float(Q(base['critical_used']))-h<2.01e-10
        for i,row in enumerate(base['rows']):
            assert abs(a[i]-row['mean'])<1e-15 and abs(e[i]-row['se'])<1e-16
            fee=math.ceil(2*Q(27,100)**21*sum(map(abs,C[:,i]))*10**16)
            assert fee==row['fee_e16']
            assert abs(row['ring_lo']*u-(a[i]-h*e[i]))<1.06*u+2.1e-10*e[i]
            assert abs(row['ring_hi']*u-(a[i]+h*e[i]))<1.06*u+2.1e-10*e[i]
            assert row['ring_lo']-fee==row['lo'] and row['ring_hi']+fee==row['hi']
            n+=1
        for prefix,typ in (('','vacuum'),('ring_','ring')):
            rows=base['rows']
            box=base[typ]
            a,b,c,pf,pp=[x[prefix+'lo'] for x in rows]
            off=max(abs(b),abs(rows[1][prefix+'hi']))
            assert box['det_e32']==a*c-off**2
            assert box['both']==(a>0 and c>0 and a*c>off**2)
            assert box['PF']==(pf>0) and box['PPF']==(pp>0)
    diff=(q[:,:,0]-q[:,:,1]).mean(axis=1)
    z=diff.mean(axis=0)*np.sqrt(32)/diff.std(axis=0,ddof=1)
    paired_z=[float('%.8g'%x) for x in z]
    return dict(input_frames=32*56,checks=q.size,affine_entries=C.size,checked_rows=n,
                maximum_error_below='1e-16',raw_minus_arms_chain_z=paired_z)
if __name__=='__main__':print(json.dumps(run(),indent=2))
