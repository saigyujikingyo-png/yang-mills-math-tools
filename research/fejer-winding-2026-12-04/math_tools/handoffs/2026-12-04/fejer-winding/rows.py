"""Eight simultaneous signed chain rows in each box, including the nonadditive budget."""
import math

import numpy as np
from scipy.stats import t
from algebra import additive_coeffs, cheb_pair

WAVE = np.array([1.,-44.,256.])/256

def analyze(archive):
    with np.load(archive,allow_pickle=False) as data:
        frames=data["frames"]
    poly=np.array(list(map(float,additive_coeffs(5)))[1:])
    T=cheb_pair(5)[0]
    output={}
    for side,raw in zip((4,6),frames):
        gg=raw[:,:,113:118]
        gm=raw[:,:,100:113]
        fg=gm[:,:,:3]@WAVE
        pcross=sum(poly[j]*(gm[:,:,2*j+2:2*j+5]@WAVE) for j in range(5))
        gupper=raw[:,:,118]
        signedexcess=gupper-(gg@poly)/(1+1/T)
        signatures=[fg,pcross,fg-pcross,signedexcess,raw[:,:,56],raw[:,:,57],
                    gg[:,:,0],gupper]
        period,r,z=(8,.42,.898) if side==4 else (6,.256,.797)
        def thermal(h):
            return r**(h//period)*z**(h%period)
        def budget(lag,sup,number):
            return number+sup*(thermal(288-lag)+thermal(288))
        M,G=2*math.sqrt(side**3),3*side
        crosscost=lambda h: budget(h,M*G,2e-9)
        selfcost=lambda h: budget(h,G**2,2e-9)
        fpad=sum(abs(a)*crosscost(j) for j,a in enumerate(WAVE,1))
        ppad=sum(abs(a*b)*crosscost(j+2*i) for j,a in enumerate(WAVE,1) for i,b in enumerate(poly,1))
        gpad=sum(abs(b)*selfcost(2*i) for i,b in enumerate(poly,1))
        scanpad=budget(2,G**2,2e-8)
        Apad=sum(abs(a*b)*budget(i+j,M*M,2e-9)
                 for i,a in enumerate(WAVE,1) for j,b in enumerate(WAVE,1))
        pads=[fpad,ppad,fpad+ppad,scanpad+gpad/(1+1/T),Apad,selfcost(0),selfcost(2),scanpad]
        names=["raw_fg","additive_polynomial_fg","signed_raw_minus_polynomial",
               "interaction_upper_row","wave_norm_sq","mean_winding_norm_sq",
               "one_endpoint_norm_sq","two_scan_cost_upper_row"]
        margins={}
        critical=float(t.ppf(1-.035/(2*8),7))
        for name,values,pad in zip(names,signatures,pads):
            means=values.mean(axis=1)
            m=float(means.mean())
            se=float(means.std(ddof=1)/math.sqrt(8))
            margins[name]={"mean":m,"chain_se":se,"interval":[m-critical*se-pad,m+critical*se+pad],
                           "thermal_and_numerical_padding":pad}
        hi=lambda name: margins[name]["interval"][1]
        lo=lambda name: margins[name]["interval"][0]
        A=max(0.,hi("wave_norm_sq"))
        G2=max(0.,hi("mean_winding_norm_sq"))
        innovation=max(0.,hi("interaction_upper_row"))
        trunc=math.sqrt(A*G2)/T
        remainder=math.sqrt(A*innovation)
        def enlarge(name,cost):
            return [lo(name)-cost,hi(name)+cost]
        def intersect(first,second):
            result=[max(first[0],second[0]),min(first[1],second[1])]
            assert result[0]<=result[1], "empty simultaneous working envelope"
            return result
        onecap=math.sqrt(A*max(0.,hi("one_endpoint_norm_sq")))
        additive=intersect(enlarge("additive_polynomial_fg",trunc),[-onecap,onecap])
        fullcap=math.sqrt(A*min(G2,max(0.,hi("two_scan_cost_upper_row"))))
        full=intersect([additive[0]-remainder,additive[1]+remainder],[-fullcap,fullcap])
        residual=intersect(enlarge("signed_raw_minus_polynomial",trunc+remainder),
                           [lo("raw_fg")-full[1],hi("raw_fg")-full[0]])
        output[str(side)]={"independent_chain_count":8,"frames_per_chain":12,
            "risk_working":.05,"critical":critical,"primitive":margins,
            "polynomial_truncation":trunc,"interaction_cross_budget":remainder,
            "full_true_endpoints_cross":full,"signed_central_minus_true_endpoints_cross":residual,
            "additive_true_cross":additive,"scan_only_absolute_cap":fullcap,
            "nonadditive_variance_upper":innovation,"one_endpoint_floor":max(0.,lo("one_endpoint_norm_sq")),
            "no_independent_confirmation":True}
    return output
