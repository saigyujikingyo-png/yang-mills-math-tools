"""Finite-buffer and suffix checks in genuine iid-endpoint positive-transfer models."""
import hashlib,json
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from budget import tail

def fixed():
    p=Path(__file__).resolve().parent
    def read(n,s):
        raw=(p.parent/n).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==s
        return json.loads(raw,parse_float=F)
    design=read('midpoint-cells/report.json','f77e8b25a4eb6bbaefba426207c54936f71db5e74cfc2a7374137b7da6b8af97')
    old=read('face-response/gate.json','4db47b5f532519a5522a84fda463174bfedd0b91dd0b55945e9f32333e6d6cdd')
    out=[]
    for s,z in zip(design['designs'],old['boxes']):
        L=z['L']
        assert L==s['L']
        j=F(s['step']).denominator
        # Both PM archives have beta=2.299188, including L=6.
        b=F('2.299188')
        a=tail(L,b,s['R'],j)
        assert a['bins']==s['per_coordinate']
        c=z['old']['PM_norm']['hi']
        assert c<(F('.000959332582') if L==4 else F('.000860903777'))
        caps=[F(str(a[t]))*c for t in ['first_hi','one_hi','two_hi']]
        assert caps[0]<F('7.31e-6') and caps[1]<F('1.10e-7') and caps[2]<F('2.46e-11')
        out.append(dict(L=L,beta=str(b),C2=float(c),width=s['step'],bins=a['bins'],
                         upper_excess=[float(x) for x in caps]))
    return out

def test():
    # Counts are not shared with the rational prefix examples.
    nchecks=0
    example=[]
    for trial in range(3):
        a=np.array([[9,1],[8,2],[5,5],[2,8],[2,7],[1,9]],float)
        a[:,trial%2]+=trial
        v=a/a.sum(axis=1,keepdims=True)
        piG=np.arange(1,len(v)+1,dtype=float)
        piG/=sum(piG)
        pi=piG@v
        P=(v.T*piG)@v/pi[:,None]
        # Pair law positive cross-diameter. Binary states give the exact Birkhoff coefficient.
        z=np.sqrt(P[0,0]*P[1,1]/(P[0,1]*P[1,0]))
        rho=(z-1)/(z+1)
        f=np.array([pi[1],-pi[0]])
        f/=np.sqrt(pi@f**2)
        blocks=np.arange(6)//2
        joint=piG[:,None,None]*v[:,:,None]*v[:,None,:]
        for k in [0,1,3,6]:
            pk=np.linalg.matrix_power(P,k)
            m=v@pk@f
            C=piG@(m*m)
            assert abs(C-pi@(f*(np.linalg.matrix_power(P,2*k+1)@f)))<1e-14
            for r in [1,2,4,8]:
                pr=np.linalg.matrix_power(P,r)
                # L is the outer slice r steps beyond the source A. No independent-vacuum approximation.
                # The first conditional mean is exact given G,L. G,X,Y,A,L masses include all transitions.
                mu=(v@pk)[:,:,None]*pr[None,:,:]
                mL=(mu*f[None,:,None]).sum(axis=1)/mu.sum(axis=1)
                err=np.sum(piG[:,None]*mu.sum(axis=1)*(mL-m[:,None])**2)
                assert err<=rho**(2*r)*(1-C)+1e-13
                for keep in [0.,.27,.79,1.]:
                    masses=joint[:,:,: ,None,None]*pk[None,:,None,:,None]*pr[None,None,None,:,:]
                    ans=0.
                    eps=0.
                    target=0.
                    loose=0.
                    for b in range(3):
                        sel=blocks==b
                        prob=masses[sel]
                        d=prob.sum(0)
                        law=np.divide(prob,d[None,...],out=np.zeros_like(prob),where=d[None,...]>0)
                        mk=mL[sel,None,None,None,:]*(1-keep)+keep*f[None,None,None,:,None]
                        branch=(law*mk).sum(0)
                        ideal=(law*m[sel,None,None,None,None]).sum(0)
                        mb=(piG[sel]@m[sel])/sum(piG[sel])
                        h=.07*(b-1)
                        eps+=np.sum(d*(ideal-mb)**2)
                        ans+=np.sum(d*(branch-h)**2)
                        target+=d.sum()*(mb-h)**2
                        loose+=d.sum()*mb**2
                        assert abs(np.sum(d*branch)-d.sum()*mb)<1e-13
                    delta=np.sqrt(rho**(2*r)+(1-rho**(2*r))*keep**2)
                    ceiling=(np.sqrt(eps)+delta*np.sqrt(1-C))**2
                    assert -1e-13<=ans-target<=ceiling+1e-13
                    nchecks+=1
                    if trial==0 and k==1 and keep==0:
                        example.append(dict(r=r,C=round(C,12),binned=round(loose,12),
                            finite=round(ans-target+loose,12),ideal=round(eps+loose,12),
                            buffer_error2=round(err,12)))
    return dict(comparisons=nchecks,example=example)
if __name__=='__main__':print(json.dumps(dict(buffer=test(),old=fixed()),indent=2))
