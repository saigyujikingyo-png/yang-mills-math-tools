"""Paired homogeneous contrasts for two fixed magnetic-face rulers. Retrospective only."""
from pathlib import Path
from fractions import Fraction as Q
from scipy.stats import t
import numpy as np,json
HERE=Path(__file__).resolve().parent
def main():
    src=json.loads((HERE.parent.parent/'2026-12-02/joint515-volume/volume.json').read_text())['purity']
    data=np.load(HERE/'blocks.npz',allow_pickle=False)['frames']
    z=Q(43,100)
    crit=float(t.isf(.02/20,31))
    out=[]
    for box,x in zip(src,data):
        l=box['side'];V=l**3
        pur=Q(box['endpoints']['0.015']['purity_lower'])
        assert (1+z*z)/(1+z)**2<pur<1 and box['thermal_steps']<=8
        a=x.mean(1);w=a[:,114:]
        def line(y,cap):
            m=float(y.mean());s=float(y.std(ddof=1)/np.sqrt(len(y)))
            pad=float((z**33+z**36)*V*cap)+1e-10
            return dict(mean=m,se=s,pad=pad,lo=m-crit*s-pad,hot=float(y[1::2].mean()),cold=float(y[::2].mean()))
        lower=line(w[:,0],36)
        assert lower['lo']>0
        steps=[]
        for col,b in [(0,1),(57,4)]:
            v=Q(9,16);p=Q(1,64)
            # |D M| <= 4 sqrt V, |F_L-F_R| <= 12 sqrt V.
            def gain(r,k):return 2*float(r)*a[:,col+21+6*k]-float(r*r)*a[:,col]
            def cap(r):return 48*r+8*r*r
            cost0=gain(v,0);cost1=gain(p,1)
            r0=Q(23,25) if b==1 else Q(24,25)
            r1=Q(1,2000);r2=Q(1,50)
            checks=dict(v_difference=line(cost0-float(r0)*w[:,0],cap(v)+36*r0),
                        Pv_floor=line(cost1-float(r1)*w[:,0],cap(p)+36*r1),
                        Pv_difference=line(cost1-float(r2)*w[:,2],cap(p)+36*r2),
                        Pv_absolute=line(-w[:,2]+cost1,36+cap(p)))
            assert all(t['lo']>0 for t in list(checks.values())[:3])
            steps.append(dict(b=b,Wb_over_W0_upper=str(1-r0),W2plusb_over_W2_upper=str(1-r2),
                W2_over_W0_lower=str(r1),W2plusb_absolute_upper=-checks['Pv_absolute']['lo'],lines=checks))
        out.append(dict(side=l,heat_input=str(pur),W0=lower,steps=steps))
    return dict(crit=crit,rows_used=18,rows_reserved=20,scope='retrospective one-sided, two 0.015 heat inputs plus 0.020 for chains, not independent confirmation',boxes=out)
if __name__=='__main__':print(json.dumps(main(),indent=2))
