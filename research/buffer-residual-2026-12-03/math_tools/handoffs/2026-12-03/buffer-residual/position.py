"""Check all 48 frozen endpoint directions and the new y read on explicit 2x2 matrices."""
from pathlib import Path
from fractions import Fraction as Q
from scipy.special import stdtrit
import numpy as np
import json,sys,tempfile
import measure
p=Path(__file__).resolve().parent

def calculate(a):
    w={}
    def table(q):
        gg,c,ab,ba=[q[...,i,:] for i in (1,2,3,4)]
        return gg,c,(ab+ba)/2
    gg,c,b=table(a@np.array([1,2,2,1]))
    # Direct Gram of the five raw columns p,Pp,P²p,g,Pg. All terms explicit.
    vals=[(c[...,0],c[...,1],c[...,2],b[...,0],b[...,1]),
          (c[...,1],c[...,2],c[...,3],b[...,1],b[...,2]),
          (c[...,2],c[...,3],c[...,4],b[...,2],b[...,3]),
          (b[...,0],b[...,1],b[...,2],gg[...,0],gg[...,1]),
          (b[...,1],b[...,2],b[...,3],gg[...,1],gg[...,2])]
    H=np.stack([np.stack(row,-1) for row in vals],-2)
    T=np.array([[1,0,0,0,0],[-1.28,32,0,0,0],[.00356,-.15857,1,0,0],
                [1.25546,-.89447,0,1,0],[.000626,1.17721,0,0,1]])
    B=T@H@T.T
    for i,k in enumerate('abzwv'):
        for j,h in enumerate('abzwv'):
            if i<=j:w[''.join(sorted((k,h),key='abwvz'.index))]=B[...,i,j]
    gg,c,b=table(a[...,0])
    for j,k,r in ((1,-1.18877,.07748),(0,-1.22104,.001601)):
        n=c[...,2*j]
        x=b[...,2*j]-k*n
        y=c[...,2+j]-r*n
        A=b[...,2+j]-k*c[...,2+j]-r*x
        U=gg[...,2*j]-k*(b[...,2*j]+x)
        V=c[...,4]-r*(c[...,j+2]+y)
        for k,h in zip('nxyauv',(n,x,y,A,U,V)):w[str(j)+k]=h
    for i in (1,2):
        w['gap'+str(i)]=a[...,6,2*i,1]-.4*a[...,6,2*i,0]
        w['norm'+str(i)]=a[...,6,2*i,0]
    return w

def verify():
    x=np.load(p/'fresh6.npz',allow_pickle=False)['x']
    assert np.all(np.isfinite(x)) and np.max(abs(x[:,:,3,0]-x[:,:,4,0]))<2e-15
    assert np.max(abs(x[:,:,6,:,3]+2*x[:,:,6,:,1]))<1e-13
    assert np.max(abs(x[:,:,6,:,0]+2*x[:,:,6,:,2]))<1e-13
    report=json.loads((p/'measure.json').read_text())
    q=calculate(x)
    assert set(q)==set(measure.terms())==set(report['rows'])
    t=-stdtrit(31,.035/48)
    assert 0<float(Q(report['critical_upper']))-t<2.01e-10
    n=0
    for k,(d,tails) in measure.terms().items():
        vals=sum(float(v)*x[(slice(None),slice(None))+j] for j,v in d.items())
        assert np.max(abs(vals-q[k]))<5e-15,k
        a=q[k].mean(axis=1)
        m=a.mean()
        se=a.std(ddof=1)/np.sqrt(len(a))
        fee=float(2*Q(27,100)**21*sum(map(abs,d.values())))
        b=report['rows'][k]
        assert abs(b['mean']-m)<5.1e-11*abs(m)+1e-16
        for j,sign in [('lo',-1),('hi',1)]:
            if j not in b:continue
            assert abs(b[j]/measure.unit-m-sign*(t*se+fee))<3e-16+2.1e-10*se
            n+=1
    assert n==48
    # Diagnostic only. Match the raw and averaged estimators before any comparison.
    diag=[]
    for j in range(1,5):
        w=x[:,:,5,j,0].mean(1)-x[:,:,2,j,0].mean(1)
        diag.append(float('%.7g'%(w.mean()*np.sqrt(32)/w.std(ddof=1))))
    return dict(frames=32*56,readouts=len(q)*32*56,tails=n,absolute_error_below='5e-15',raw_pp_minus_split_z=diag)

def fixture():
    from fresh import src,build,run
    sys.path.insert(0,str(src))
    import fixture as old
    with tempfile.TemporaryDirectory() as d:
        exe=build(d)
        err=0
        for i in range(4):
            v=np.frombuffer(run(exe,i,2),dtype='=f8')
            q=v[:-140].reshape(4,132,6,6,6,4,4)
            a=v[-140:].reshape(7,5,4)
            cut=np.arange(132)%4==i
            f=old.sources(q);g=old.sources(q,True)
            b=f[1:].mean(0);b[cut]=f[0,cut]
            h=g[1:].mean(0);h[cut]=g[0,cut]
            w=[old.measure(g[0],i),old.measure(h,i),old.measure(b,i),old.measure(h,i,b),
               old.measure(b,i,h),old.measure(f[0],i)]
            y=[]
            for j in range(5):
                lo=-(j//2)
                hi=j+lo
                s=np.flatnonzero(cut)
                l=b[np.r_[s+lo,s-lo]%132]
                r=b[np.r_[s+hi,s-hi]%132]
                z=[]
                for dist in range(4):
                    z.append(np.mean([l[...,n,k]*np.roll(r[...,n,k],sign*dist,axis=3-(n+k+1)%3)
                       for n in range(3) for k in range(2) for sign in (1,-1)]))
                y.append(z)
            w.append(y)
            diff=np.max(abs(a-np.array(w)))
            assert diff<2e-14
            err=max(err,diff)
        print(json.dumps(dict(entries=560,maximum=err)))
if __name__=='__main__':
    if '--fixture' in sys.argv:fixture()
    else:print(json.dumps(verify(),indent=2))
