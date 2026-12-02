"""Vacuum and full finite-volume spectral certificates from the ordinary sewn trace."""
from decimal import Decimal, localcontext
from fractions import Fraction
import json
from math import exp, floor, isqrt
from pathlib import Path


def certify(p, inverse_a_tc, n):
    half = Fraction(1,2)
    if not half<p<1:
        raise ValueError("this complete-spectrum interval requires a purity strictly between 1/2 and 1")
    scale=10**14
    z=2*p-1
    u=Fraction(isqrt((z.numerator*scale**2)//z.denominator),scale)
    assert u**2<=z<(u+Fraction(1,scale))**2
    ground=(1+u)/2
    ratio=(1-u)/(1+u)
    terms=sum((u**(2*i+1)/(2*i+1) for i in range(32)),Fraction(0))
    energy=Fraction(2*inverse_a_tc,n)*terms
    return dict(purity_input=str(p),vacuum_probability_lower=float(ground),
                excited_trace_to_vacuum_upper=float(ratio),
                energy_over_Tc_lower_six_decimal=floor(energy*10**6)/10**6,
                energy_lattice_lower_six_decimal=floor(energy*10**6/inverse_a_tc)/10**6,
                doubled_excited_probability_upper=float(ratio**2/(1+ratio**2)),
                quadrupled_excited_probability_upper=float(ratio**4/(1+ratio**4)))


def coupling_band(base_lower):
    import numpy as np
    from scipy.stats import t as student
    from scalar.mixed_paired_expansion import read
    from scalar.mixed_wilson_measure import influence_se

    radius=.000061
    faces=12*6*6**3
    panels=np.stack([read("sewn",i)["plaquette"] for i in range(16)])
    deviations=faces*np.abs(panels-.60)
    # Each measured plaquette was written with 12 significant digits; all lie in [-1,1].
    deviations+=faces*1e-11
    values={"long_absolute_action":deviations[:,:,1],
            "two_short_exponential":np.exp(radius*deviations[:,:,0])}
    stats={}
    for label,rows in values.items():
        mean=float(rows.mean())
        error=float(influence_se(rows,4))
        stats[label]=dict(mean=mean,se=error,upper=mean+student.isf(.0125,15)*error)
    p_lower=float(base_lower)*exp(-radius*stats["long_absolute_action"]["upper"])/stats["two_short_exponential"]["upper"]
    # Round the working purity endpoint down before applying rational spectral arithmetic.
    outward=Fraction(floor(p_lower*10**12)-1,10**12)
    return dict(beta_center=2.299188,half_width=radius,center_per_face=.60,faces=faces,
                nominal_union_failure=.05,endpoint_inputs=stats,uniform=certify(outward,4,6))


def main():
    here=Path(__file__).parent
    archive=json.loads((here/"mixed_paired_expansion_data/sewn.json").read_text(),
                       parse_float=Decimal)
    result={key:certify(Fraction(archive[field]),4,6)
            for key,field in (("expanded_event","working_lower"),("three_box_event","union_lower"))}
    gaussian=json.loads((here/"mixed_paired_massless_control.json").read_text(),parse_float=Decimal)
    result["massless_finite_boxes"]=[certify(Fraction(row["purity"]),row["inverse_a_tc"],row["side"])
                                      for row in gaussian["finite"]]
    result["calibration_band"]=coupling_band(archive["working_lower"])
    # The two-level spectrum attains the exact square-root formula.
    for odds in (Fraction(1,4),Fraction(1,9),Fraction(37,211)):
        p=(1+odds**2)/(1+odds)**2
        u=(1-odds)/(1+odds)
        assert u**2==2*p-1 and (1-u)/(1+u)==odds
    with localcontext() as ctx:
        ctx.prec=70
        beta=Decimal(".001")
        Q=128*Decimal(1).exp()*(beta.exp()-1)
        strong={}
        for L in (8,16,32):
            n=L//2
            A=Decimal(n*L**3)/4*Q**(4*n)
            strong[str(L)]=dict(shift_defect_log_upper=str(A),negative_log_purity_upper=str(2*A),
                                V_upper=str((1-(-A).exp())*(2*A).exp()))
        result["strong_coupling_example"]=dict(beta=str(beta),Q=str(Q),boxes=strong)
    (here/"mixed_paired_full_gap.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result["expanded_event"],result["three_box_event"])


if __name__=="__main__":
    main()
