"""Exact cone controls and independent FFT of the two locked Wilson samples."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from math import factorial
import hashlib, json, re, subprocess, sys
import numpy as np
from scipy.special import stdtrit
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError('assertions required')

def controls():
    def hyper(x):
        u=sum(x**(2*i)/factorial(2*i) for i in range(15))
        return u,u+x**30/factorial(30)/(1-x*x/(31*32))
    c=2*hyper(Q(3017,200000))[0]-1
    assert c>hyper(Q(426664,20000000))[1]
    assert 2*c+1>hyper(Q(1762908,1000000))[1]
    for h,t in product((Q(i,9) for i in range(10,26)),(Q(i,12) for i in range(1,13))):
        # Ordinary free field parameter h=1+M^2/4. Second field A=4h^2.
        assert (2*h-(2*t*t-1))+(2*t*t-1)==2*h
        assert (2*h-t)+t==2*h
        s=4*(h*h-1)
        y=8*(h-1)
        assert s==y+y*y/16 and s-s*s/16<=y<=s
        z=2*h-1
        assert 2*(2*z*z-1)+2==4*z*z
        a=h+1
        assert (1+a*t)**2+(a*a-1)*(1-t*t)==(a+t)**2
    # Blind positive transfer, full-rank two-column source. A=4,...,8.
    rows=[]
    for A in range(4,9):
        x,y=Q(1,20),Q(9,10)
        q=lambda z:1-A*z+z*z
        b=[sum(w*z**j*q(z) for w,z in [(999,x),(1,y)]) for j in range(3)]
        assert min(b[:2])>0 and b[0]*b[2]-b[1]**2<0
        assert b[2]-2*x*b[1]+x*x*b[0]==q(y)*(y-x)**2<0
        # Tangent certificate at a rational point close to the interior maximum.
        # upper by x(1-(A-1)x) on the entire unit interval
        U=Q(1,4*(A-1))
        r=Q(4,5)
        assert q(r)<0 and q(x)>0
        for i in range(101):
            z=Q(i,100)
            assert U-z*q(z)==(A-1)*(z-2*U)**2+z*z*(1-z)
        rows.append([A,str(U/(U-r*q(r)))])
    return dict(diagonal="0.0426664",at_pi="1.762908",examples=192,blind=5,window=rows)

def det(M):
    if len(M)==1:return int(M[0,0])
    return sum((-1)**i*int(v)*det(np.delete(M[1:],i,axis=1)) for i,v in enumerate(M[0]))

def corners(lo,hi,idx):
    # For every direction, take the endpoint minimizing its quadratic form.
    for tail in product((-1,1), repeat=len(idx)-1):
        s=np.array((1,)+tail)
        X=np.where(np.outer(s,s)>0,lo[np.ix_(idx,idx)],hi[np.ix_(idx,idx)])
        for j in range(1,len(idx)+1):
            if det(X[:j,:j])<=0:return False
    return True

def fft(L,tab):
    a=np.load(here/f'circle{L}.npz',allow_pickle=False)['x']
    if L==6:a=np.concatenate((a,a[...,2:0:-1]),axis=-1)
    g,p,c,e=np.fft.rfft(a[:,:,1:],axis=-1).real.mean(1).transpose(1,0,2,3)
    d=(c+e)/2
    U=np.array([[1.,0.],[1.25,1.]])
    C=U@np.array([[p,d],[d,g]]).transpose(2,3,4,0,1)@U.T
    u,N,b={4:(Q(43,100),224,8),6:(Q(27,100),132,6)}[L]
    assert (N-4)//b==(N-3)//b
    S=10**13
    pad=10-((-51*2*L*S*u**((N-4)//b))//1)
    assert tab["pad"]==pad
    final=[]
    for k in range(L//2+1):
        A=6-round(2*np.cos(2*np.pi*k/L))
        X=C[:,:,k]
        M=X[:,:3]-A*X[:,1:4]+X[:,2:]
        m,se=M.mean(0),M.std(0,ddof=1)/np.sqrt(24)
        for j in range(2):
            rec=next(r for r in tab['tables'] if (r['mode'],r['shift'])==(k,j))
            ix=np.triu_indices(2)
            avg,err=m[j][ix],se[j][ix]
            assert np.max(abs(avg-rec['mean']))<1e-13 and np.max(abs(err-rec['se']))<1e-13
            t=-stdtrit(23,.02/56)
            l,y,Y,r=rec['ends']
            for i,v in enumerate((l,y,r)):
                assert abs(v-((avg[i]-t*err[i])*S-pad)+.5)<.502
            assert abs(Y-((avg[1]+t*err[1])*S+pad)-.5)<.502
            f=rec['floor13']
            assert min(l,r)>f>0 and (l-f)*(r-f)>=max(y*y,Y*Y)
        def block(T):return np.block([[T[0],T[1]],[T[1],T[2]]])
        t=-stdtrit(23,.02/126)
        lo=np.floor(S*block(m-t*se)).astype(np.int64)-int(pad)
        hi=np.ceil(S*block(m+t*se)).astype(np.int64)+int(pad)
        assert np.array_equal(lo,lo.T) and np.array_equal(hi,hi.T)
        mat=block(m)
        residual=m[2]-m[1]@np.linalg.solve(m[0],m[1])
        assert np.linalg.eigvalsh(m[0])[0]>0
        mat13=np.rint(S*mat).astype(np.int64)
        assert np.sign(det(mat13))==np.sign(np.linalg.det(mat))
        final.append(dict(mode=k,A=A,schur_1e13=[round(float(x)*S) for x in np.linalg.eigvalsh(residual)],
            point4=bool(np.linalg.eigvalsh(mat)[0]>0),robust4=corners(lo,hi,[0,1,2,3]),
            robust3=corners(lo,hi,[0,1,2]),robust_pp=corners(lo,hi,[0,2])))
    return final

def run():
    for line in (here/'inputs.sha256').read_text().splitlines():
        sha,name=line.split()
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==sha,name
    a=json.loads((here/'trial.json').read_text())
    out=dict(exact=controls(),extra={key:fft(int(key),val) for key,val in a.items()})
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(out,indent=2)+'\n')
    assert out==json.loads((here/'report.json').read_text())
    print('Cone, blind modes and independent FFT passed.',out['extra'])
    if '--full' in sys.argv:
        for name in ['tilted-spectrum/gain.py','tilted-spectrum/gain_check.py','tilted-spectrum/readout.py','adaptive-seed/check.py','corner-team/seed5-sources.py',
                     'corner-team/seed18-proof.py','corner-team/seed18-explore.py','corner-team/seed18-sources.py']:
            subprocess.run([sys.executable,'-B',str(here.parent/name)]+(['--check-265'] if 'seed5-' in name else []),
                           cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'TiltedSpectrum.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)>=6
        s+='\n'+''.join('#print axioms TiltedSpectrum.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,
                        cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('TiltedSpectrum.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
if __name__=='__main__':run()
