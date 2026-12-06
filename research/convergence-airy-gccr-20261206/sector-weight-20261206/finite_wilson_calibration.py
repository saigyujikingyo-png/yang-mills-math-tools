"""Complete infinite-spin strong-coupling Wilson control on spatial 2^3.

No matrix cutoff substitutes for the magnetic multiplier. All accepted
inequalities use exact rational arithmetic and an analytic positive tail.
This does not establish any continuum/volume-uniform or chimney ascent gate.
"""
from decimal import Decimal,localcontext,ROUND_FLOOR
from fractions import Fraction as Q
from pathlib import Path
import importlib.util,json,time

spec=importlib.util.spec_from_file_location('electric_bounds',Path(__file__).with_name('electric_homology_tail.py'))
e=importlib.util.module_from_spec(spec);spec.loader.exec_module(e)


def exp_upper(x,terms=48):
    t=Q(1);s=t
    for k in range(1,terms):t*=x/k;s+=t
    nxt=t*x/terms;ratio=x/(terms+1)
    e.need(ratio<1,'positive exponential remainder')
    return s+nxt/(1-ratio)


def lower_decimal(x):
    with localcontext() as c:
        c.prec=25;c.rounding=ROUND_FLOOR
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def main():
    started=time.perf_counter();poly,_,meta=e.coefficients();results=[]
    for beta in (Q(1,10),Q(1,5),Q(1,4)):
        gh,th=e.weights(beta,8,1,0);gr,tr=e.weights(beta,8,1,2)
        ah=[a+b for a,b in zip(gh,th)];ar=[a+b for a,b in zip(gr,tr)]
        electric=[e.polynomial(p,ah,ar) for p in poly]
        tau=sum(electric)-1; tau_charged=sum(electric[1:])
        norm_tail=(beta/4)**2
        inv_vacuum=exp_upper(24*beta)
        q=norm_tail*inv_vacuum
        ratio=tau*inv_vacuum
        case={'beta':str(beta),'electric_trace_tail_upper':e.upper_decimal(tau),
            'charged_electric_trace_upper':e.upper_decimal(tau_charged),
            'electric_operator_tail_upper':str(norm_tail),
            'true_Perron_lower':lower_decimal(1/inv_vacuum),
            'all_excited_relative_radius_upper':e.upper_decimal(q),
            'proof_scope':'all center sectors; exact Wilson magnetic multiplier; fixed spatial 2^3; arbitrary static center plaquette signs'}
        accepted=None
        if q<1:
            for n in range(2,257,2):
                S=ratio*q**(n-1);u=1/(1+S)**2
                if u>=Q(4097,4098):
                    accepted={'heat_time':n,'aspect_ratio':str(Q(n,2)),
                        'full_excited_heat_weight_upper':e.upper_decimal(S),
                        'charged_to_neutral_trace_ratio_upper':e.upper_decimal(tau_charged*inv_vacuum*q**(n-1)),
                        'full_purity_lower':lower_decimal(u),
                        'exact_gate_u_ge_4097_over_4098':True,
                        'implies_psi_le_1_over_4097':True}
                    break
        case['accepted_full_purity_gate']=accepted
        if beta==Q(1,4):e.need(q>1 and accepted is None,'weak coarse estimate must reject')
        else:e.need(accepted is not None,'strong-coupling full trace gate')
        results.append(case)
    print(json.dumps({'scope':'rigorous finite Wilson strong-coupling calibration only; no continuum or infinite-volume claim',
        'arithmetic':'exact Fraction; display lower bounds rounded down, upper bounds rounded up',
        'geometry':meta,'cases':results,'elapsed_seconds':time.perf_counter()-started},indent=2))


if __name__=='__main__':main()
