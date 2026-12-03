"""Apply the later physical normalization to the four frozen archives, without generating rows."""
import json
from fractions import Fraction as F
from math import ceil, floor, sqrt

from rows import HERE


def haar(beta):
    term = z = F(1)
    for j in range(1,41):
        term*=beta**2/(j*(j+1))
        z+=term
    ratio=beta**2/(41*42)
    return z,z+term*ratio/(1-ratio)


def constants(beta, d=1):
    zl,zu=haar(F(beta))
    ql,qu=(zl-1)/(zl+1),(zu-1)/(zu+1)
    rl,ru=1/(zu+1),1/(zl+1)
    # With m=E[x^d], E[x^(d+1)] >= m^(1+1/d).
    # At q >= d/(d+1) the maximum is attained at m=q^d.
    vertex=F(d,d+1)
    improved=2*d*vertex**d*(1-vertex)
    if ql>=vertex:
        improved=2*d*ql**d*(1-ql)
    return dict(r_lower=floor(rl*10**12)/1e12,r_upper=ceil(ru*10**12)/1e12,
                scaled_cap_upper=ceil(improved*10**12)/1e12,
                q_upper=ceil(qu*10**12)/1e12,tube4_factor_lower=floor((1-qu**4)**2*10**12)/1e12)


def report():
    inp=lambda name:json.loads((HERE/(name+".json")).read_text())["boxes"]
    ref,paths,confirm,wall=map(inp,("reference","results","confirmation","wall-results"))
    cc=constants("2.299188"); c_lo=4*cc["r_lower"];c_hi=4*cc["r_upper"]
    boxes={}
    for side in ("4","6"):
        w=wall[side]
        N=ref[side]["z2_norm_sq"]
        finite={}
        for name,wave in w["waves"].items():
            origin,inf=wave["single_slice_score_lower"],wave["column_lower"]
            tube=0.
            for row,cost in zip(wave["rows"],w["costs"]):
                g=cost["g"]["hi"]
                c=max(0.,cost["c"]["lo"],-cost["c"]["hi"])
                # Conditional centring applies at each time strictly inside +/-4.
                pivot=g
                for _ in range(2):
                    pivot=g-c*c/pivot
                denom=g-2*c*c/pivot
                jl=max(0.,row["J"][0],-row["J"][1])
                tube=max(tube,jl*jl/denom)
            finite[name]={"one_slice_floor":origin,"tube4_lower":max(tube,cc["tube4_factor_lower"]*inf),
                          "full_column_lower":inf}
        lo=max(finite["Pz2"]["tube4_lower"],finite["Pz2"]["full_column_lower"],
               paths[side]["source"]["true_color"][0],confirm[side]["true_source"]["true_color"][0])
        tube4_upper=w["physical_endpoint_scaled_upper"]/4
        norm_upper=min(w["physical_endpoint_true_norm_upper"],
                       confirm[side]["true_source"]["true_norm"]["hi"],paths[side]["source"]["true_norm_sq"]["hi"])
        col_upper=min(tube4_upper/cc["tube4_factor_lower"],norm_upper)
        frac=[c_lo*lo/N[1],min(cc["scaled_cap_upper"],c_hi*col_upper/N[0])]
        k=.25
        margin=[max(c_lo*lo-k*N[1],(frac[0]-k)*(N[1] if frac[0]<k else N[0])),
                min(c_hi*col_upper-k*N[0],(frac[1]-k)*(N[1] if frac[1]>=k else N[0]))]
        boxes[side]=dict(finite_tube=finite,Pz2_tube4=[finite["Pz2"]["tube4_lower"],tube4_upper],
                         column_from_tube_upper=tube4_upper/cc["tube4_factor_lower"],
                         physical_scaled_fraction=frac, signed_physical_margin=margin,
                         analytic_fixed_x_scaled_fraction_floor_multiplier=cc["r_lower"],
                         analytic_fixed_x_scaled_fraction_floor_power=ref[side]["log10_fixed_x_floor"],
                         analytic_note="Multiply the stated power of ten by r_lower, since Bwall >= Bx.",
                         separate_microstep_margin=paths[side]["signed_margin_kappa_1_4"])
    return {"normalization":"4d/(Z+1), d=1", "betas":{"2.299188":cc,"2.510363":constants("2.510363")},
            "boxes":boxes}


if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
