"""Independent signed Gram and risk calculation. No new chains or fitting."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
COUNT=21
RAW_M=[('M',0,F(1))]
R0=[('R',0,F(1))]
R1=[('R',1,F(1))]
M1=[('M',1,F(1))]
M2=[('M',2,F(1))]
def combine(*pairs):
    return [(x,j,scale*a) for scale,items in pairs for x,j,a in items]
RT=[RAW_M,combine((1,R0),(-F(17,16),RAW_M)),combine((1,R1),(-F(1,8),R0),(F(3,32),RAW_M))]
CT=[RAW_M,combine((1,M1),(-F(3,100),RAW_M)),combine((1,M2),(-F(1,8),M1),(F(1,448),RAW_M))]

def weights(a,b,loss=True):
    w=[F(0)]*COUNT
    for x,i,c in a:
        for y,j,d in b:
            k=['MM','MR','RR'].index(''.join(sorted(x+y)))
            w[3*(i+j)+k]+=c*d
            if loss:w[3*(i+j+2)+k]-=c*d
    return w

class Interval:
    def __init__(self,l,u=None):
        self.lo=F(l)
        self.hi=F(l if u is None else u)
        assert self.lo<=self.hi
    def __add__(self,t):
        return Interval(self.lo+t.lo,self.hi+t.hi)
    def __sub__(self,t):
        return Interval(self.lo-t.hi,self.hi-t.lo)
    def __mul__(self,t):
        v=[x*y for x in (self.lo,self.hi) for y in (t.lo,t.hi)]
        return Interval(min(v),max(v))
    def __truediv__(self,t):
        assert t.lo>0
        return self*Interval(1/t.hi,1/t.lo)
    def out(self):
        return [float(self.lo),float(self.hi)]
    def mag(self):
        return max(abs(self.lo),abs(self.hi))
    def minabs(self):
        return max(0,self.lo,-self.hi)

class Event:
    def __init__(self,arr,side,period=288):
        self.x=[[F.from_float(v) for v in row] for row in arr.reshape(len(arr),COUNT)]
        self.side=side
        self.rows={}
        power,rate=(8,F(43,100)) if side==4 else (6,F(27,100))
        self.pads=[8*side**3*rate**((period-j)//power)*(2 if c==2 else 1)+F(1,10**9) for j in range(7) for c in range(3)]
        self.k=F(9,2)
    def row(self,w):
        k=tuple(w)
        if k not in self.rows:
            vals=[sum(c*q for c,q in zip(w,y) if c) for y in self.x]
            n=len(self.x)
            mean=sum(vals)/n
            variance=sum((u-mean)**2 for u in vals)/(n*(n-1))
            scale=10**18
            se=F(isqrt(variance.numerator*scale**2//variance.denominator)+1,scale)
            pad=sum(abs(c)*d for c,d in zip(w,self.pads))
            width=self.k*se+pad
            self.rows[k]=(mean,se,pad,Interval(mean-width,mean+width))
        return self.rows[k][3]

def symmetric_sample(mean):
    v,h,g=(mean[:-2]-mean[2:]).T
    B=np.array([[h[1],h[2]],[h[2],h[3]]])-np.outer(h[:2],v[1:3])/v[0]
    unproj=np.array([[g[0],g[1]],[g[1],g[2]]])
    cost=unproj-np.outer(h[:2],h[:2])/v[0]
    norm=np.array([[mean[2,0],mean[3,0]],[mean[3,0],mean[4,0]]])
    rem=np.array([[v[2],v[3]],[v[3],v[4]]])-np.outer(v[1:3],v[1:3])/v[0]
    determinant=np.linalg.det(B)
    critical=h[3]-determinant/B[0,0]
    bordered=[[v[0],v[1],v[2]],[h[0],h[1],h[2]],[h[1],h[2],h[3]]]
    np.testing.assert_allclose(determinant,np.linalg.det(bordered)/v[0],atol=1e-18)
    return {'B':B,'unprojected_cost':unproj,'cost':cost,'wave':norm,'target_residual':rem,
            'h3':h[3],'threshold':critical,'pivot':h[3]-critical,'determinant':determinant,
            'old_source_ratio':B[0,1]/B[0,0]}

def diagnostic(arr):
    n=len(arr)
    mean=arr.mean(axis=0)
    calc=symmetric_sample(mean)
    loo=[symmetric_sample((arr.sum(axis=0)-row)/(n-1)) for row in arr]
    report={}
    for key,z in calc.items():
        deletes=np.array([d[key] for d in loo])
        def export(q):return np.asarray(q).tolist()
        report[key]=dict(mean=export(z),jackknife_se=export(deletes.std(axis=0,ddof=1)*(n-1)/np.sqrt(n)),
                         corrected=export(n*z-(n-1)*deletes.mean(axis=0)))
    selected=['h3','threshold','pivot','determinant']
    jacklines=np.array([[d[k] for k in selected] for d in loo])
    report['covariance_labels']=selected
    report['joint_jackknife_covariance']=(np.cov(jacklines,rowvar=False)*(n-1)**2/n).tolist()
    moments=arr[:,[3,5],1]
    report['mr35']={'means':moments.mean(axis=0).tolist(),'mean_covariance':(np.cov(moments,rowvar=False)/n).tolist()}
    return report

def event_report(arr,side,period=288):
    ev=Event(arr,side,period)
    z=[[ev.row(weights(a,b)) for b in CT] for a in RT]
    def schur(i,j):
        return z[i][j]-z[i][0]*z[0][j]/z[0][0]
    b1=schur(1,1)
    b2=schur(1,2)+Interval(F(1,8))*b1
    pivot=schur(2,2)-schur(2,1)*schur(1,2)/b1
    determinant=b1*pivot
    # Costs for the transformed pair after the very same old M projection.
    zcost=[[ev.row(weights(a,b)) for b in RT] for a in RT]
    def csch(i,j):
        return zcost[i][j]-zcost[i][0]*zcost[0][j]/zcost[0][0]
    cc=csch(1,1)
    cross=csch(1,2)+Interval(F(1,8))*cc
    cc2=csch(2,2)+Interval(F(1,4))*csch(1,2)+Interval(F(1,64))*cc
    # Same raw-wave moments for PM and P²M. Positive upper suffices for a one-sided bound.
    waves=[ev.row(weights(M1,M1,False)),ev.row(weights(M1,M2,False)),ev.row(weights(M2,M2,False))]
    y1=combine((1,M1),(-F(3,100),RAW_M))
    y2=combine((1,M2),(-F(1,672),RAW_M))
    y_norm=[ev.row(weights(f,f)) for f in (y1,y2)]
    rowh=weights(R0,[('M',3,F(1))])
    boxh=ev.row(rowh)
    hm,hs,hp,_=ev.rows[tuple(rowh)]
    # 2.454 exceeds the 99th percentile of t with 31 dof. One-sided separate family.
    quant=F(2454,1000)
    assert float(quant)>student.ppf(.99,len(arr)-1)
    one=hm-quant*hs-hp
    assert b1.lo>0 and b2.lo>0 and cc.lo>0
    # These consequences of the same fixed rows require no extra endpoints.
    v1=z[0][1]+Interval(F(3,100))*z[0][0]
    shift=(Interval(F(1,448))*z[0][0]-z[0][2])/v1
    alpha1=Interval(F(1,8))-shift
    sep=schur(1,2)+shift*b1
    ratio=b2/b1
    assert v1.lo>0 and alpha1.lo>0
    def square_cap(u):
        # C3 is nonnegative in the true vacuum.
        return waves[2].hi+u.hi**2*waves[0].hi
    inv_num=z[0][0].hi*(b1.hi/v1.lo)**2*square_cap(ratio)+cc.hi*square_cap(alpha1)
    joint_lower=sep.minabs()**2/inv_num
    cost_det=cc.lo*cc2.lo-cross.mag()**2
    cost_eigen=max(0,cost_det)/(cc.hi+cc2.hi)
    single=[x.lo**2/(cc.hi*v.hi) for x,v in zip((b1,b2),(waves[0],waves[2]))]
    loss=[x.lo**2/(cc.hi*v.hi) for x,v in zip((b1,b2),y_norm)]
    alpha=0.015+len(ev.rows)*2*student.sf(float(ev.k),len(arr)-1)
    # A row at known sign also bounds the entire cone Re(c1* c2)>=0.
    bound=min(single)
    return dict(all_signed_old_plus_rectangle_lower=float(joint_lower),
               old_row_ratio=alpha1.out(),old_rectangle_separation=sep.out(),
               old_rectangle_determinant=(v1*sep).out(),old_true_cost_Q00=cc.out(),
               two_new_cost_determinant_lower=float(cost_det),two_new_cost_eigen_lower=float(cost_eigen),
               boxes=dict(h3=boxh.out(),b1=b1.out(),b2=b2.out(),pivot=pivot.out(),determinant=determinant.out(),
                    cost=[[cc.out(),cross.out()],[cross.out(),cc2.out()]],wave=[v.out() for v in waves],
                    missing_wave_square_upper=[float(v.hi) for v in y_norm],
                    blind_ratio=(b2/b1).out()),source_fraction_lower=list(map(float,single)),
               missing_fraction_lower=list(map(float,loss)),noncancelling_cone_lower=float(bound),
               scalar_h3_joint_lower=float(one),h3_pad=float(hp),individual_nominal_failure=float(alpha),
               number_of_linear_rows=len(ev.rows))

def report(data):
    res=[]
    for box in data['runs']:
        diagnostic_modes={}
        for key in ['raw','original','six','six17']:
            arr=np.array([row['matrix'][key] for row in box['rows']])
            diagnostic_modes[key]=diagnostic(arr)
        events=event_report(arr,box['side'],box.get('period',288))
        res.append({'side':box['side'],'diagnostics':diagnostic_modes,'event':events})
    return {'source':'PM and P²M; after projecting off DM','length':288,'boxes':res,
            'two_box_work_risk_upper':sum(x['event']['individual_nominal_failure'] for x in res)}

if __name__=='__main__':
    import sys
    if '--holdout' in sys.argv:
        hold=json.loads((HERE/'hold224.json').read_text())
        res=report({'runs':[hold]});res['length']=224;res['independent_event']=True
        res['single_box_work_risk_upper']=res.pop('two_box_work_risk_upper')
    else:res=report(json.loads((HERE/'chains.json').read_text()))
    print(json.dumps(res,indent=2,allow_nan=False))
