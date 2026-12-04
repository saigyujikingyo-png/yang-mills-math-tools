"""Use the archived same-box temporal marginals and the new true single-layout costs."""
from fractions import Fraction
from hashlib import sha256
import json
import numpy as np
from scipy.stats import t

from analysis import HERE,tail
DAY=HERE.parent
PINS={"time42/inputs.json":"cf940efe6e802e8fb498221e7a4b84b346b43cd988c5d521ad55701a46b62d3d",
      "denom48/frames.npz":"3573ded2c8dc2ad40b51f9343add763f16bc976aaca8b3abbba5edd1b75d15cd",
      "six-strip-response/time.npz":"c346b38f8e3328976cd33b10099c7340e4adb22fed741bd52251d226ee71f25f"}

def denominator(l):
    name="denom48/frames.npz" if l==4 else "six-strip-response/time.npz"
    with np.load(DAY/name,allow_pickle=False) as z:
        if l==4:m=z["arms"][:,:,:,0]
        else:m=z["blocks"][...,:15].reshape(32,16,48,5,3)
    c=np.array([1,-44,256])/256
    left=np.roll(m,1,axis=2)[...,[4,3,2],:]
    right=m[...,:3,:]
    chain=((left*c[:,None]).sum(axis=-2)*(right*c[:,None]).sum(axis=-2)).mean(axis=(1,2,3))
    risk,pad=(.025,1e-9) if l==4 else (.0125,2e-9)
    cap=(chain.mean()+t.isf(risk,31)*chain.std(ddof=1)/np.sqrt(32)+pad*abs(c).sum()**2)*(1+tail(l,288))
    assert cap<({4:2.752611e-7,6:4.050350e-7}[l])
    return cap,risk

def analyze(study):
    for path,h in PINS.items():assert sha256((DAY/path).read_bytes()).hexdigest()==h
    result={}
    ref=json.loads((DAY/"time42/inputs.json").read_text())["groups"]
    for l in (4,6):
        entry=study[str(l)]
        arms=entry["two_readers"]; fitted=entry["fitted"]
        rows=arms["rows"]
        gamma=entry["old_tangent_coefficients"][0]
        values=np.array([[float(Fraction(x)) for x in row] for row in ref[str(l)]])
        delta=1e-9+24*l**3*(tail(l,283)+tail(l,288))
        def end(a,d,pad):return a.mean()+d*(6*a.std(ddof=1)/np.sqrt(24)+pad)
        w1=end(values[:,7],-1,delta); w2=end(values[:,8],1,delta)
        w0=end(values[:,0]+values[:,8],1,3*delta)
        # X is the unscaled layer G. Its mean along the normal is M/sqrt(L).
        shift=max(gamma*rows["old_overlap"][s][0] for s in ("lo","hi"))
        u=rows["fork"]["hi"][2][2]        # fixes all endpoints beyond the six-step boundary
        cost=rows["G"]["hi"][0][0]       # includes every transverse cross term
        r=max(0,w1/np.sqrt(l)-shift-np.sqrt(w2*u))
        risk=.045+2*t.sf(6,23)
        weak_cap,old_risk=denominator(l)
        z=fitted["rows"]["G0"]["lo"][1][1]
        v=fitted["rows"]["fork"]["hi"][3][3]
        lower=max(0,np.sqrt(max(0,z))-np.sqrt(v))**2
        threshold=4*weak_cap/l
        floor=lower/threshold
        scale=(threshold/lower)**.5 if lower>0 else None
        kg=arms["population_bounds"]["innovation_cost"]
        cc=max(abs(kg["lo"][0][1]),abs(kg["hi"][0][1]))
        min_cost=np.linalg.eigvalsh([[kg["lo"][0][0],cc],[cc,kg["lo"][1][1]]])[0]
        # An optional signed weak row, now using the old 24-group first-column contact.
        base=(1+1/256)*values[:,7]-11*values[:,8]/64-values[:,1]
        bare=[end(base,d,(1+1/256+11/64+2)*delta)/np.sqrt(l) for d in (-1,1)]
        weak=[]
        for i in range(2):
            lo,hi=[arms["population_bounds"]["signed_residual"][s][1][i] for s in ("lo","hi")]
            pen=np.sqrt(weak_cap*rows["fork"]["hi"][2+i][2+i])
            zmax=np.sqrt(weak_cap*rows["G0"]["hi"][i][i])
            cl=max(-zmax,rows["contact"]["lo"][1][i])
            ch=min(zmax,rows["contact"]["hi"][1][i])
            if i==0:
                er=[gamma*rows["old_overlap"][s][1] for s in ("lo","hi")]
                cl=max(cl,bare[0]-max(er));ch=min(ch,bare[1]-min(er))
            weak.append([max(lo,cl-pen),min(hi,ch+pen)])
        result[str(l)]=dict(W0_cap=w0,W1_lower=w1,W2_cap=w2,old_subtraction_upper=shift,
            true_fixed_endpoint_old_cost_upper=u,single_layout_uncentered_cost_upper=cost,
            pm_signed_lower=r,pm_fraction=r*r/(w2*cost),pm_box_risk=risk,
            pm_fraction_with_W0=r*r/(w2*min(w0,cost)),pm_box_risk_with_W0=risk+t.sf(6,23),
            two_reader_cost_eigenvalue_lower=min_cost,weak_A=weak_cap,
            projected_after_old_lower=lower,twice_target_square=threshold,
            scale_obstruction_ratio=floor,absolute_multiplier_necessary_below=scale,
            relative_error_over_alpha_lower=max(0,2*np.sqrt(floor)-1),
            weak_scale_risk=.045+old_risk,weak_row_recalibrated=weak,
            weak_row_risk=.045+old_risk+2*t.sf(6,23))
    return result

if __name__=="__main__":
    print(json.dumps(analyze(json.loads((HERE/"report.json").read_text())),indent=2))
