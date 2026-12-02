"""Read-only audit of the stored local and projected zero-momentum Wilson certificates."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import gzip
import json

from scalar.energy_range_loop_bound import bessel_upper, heatbath_edges
from scalar.ward_overlap_attack.attack import signed_row, thermal_bound, wilson_amplitude
from scalar.ward_overlap_attack.local_sd import objective_for, primal_certificate


DATA = Path(__file__).with_name('ward_overlap_attack')


def fractions(pairs):
    return {i:F(v) for i,v in pairs}


def audit_midcircle():
    raw = [F(1,4),F(-5,2),F(83,12),F(-22,3),F(8,3)]
    # Both sides after clearing the removable x=0 singularity have degree at most eight.
    for i in range(1,10):
        x = F(i,10)
        numerator = sum(c*(x**(k-2)+x**(10-k)) for k,c in enumerate(raw,start=2))
        v = (1-x)**2/x
        assert (1+x**8)/4-numerator == x**4*(6+26*v+97*v*v+30*v**3)/12
    signed = signed_row(1,'overlap',F(3,2),F(1,4))
    w = {k:v for k,v in enumerate(raw,start=2)}
    amp = wilson_amplitude(4,1,F('2.299188'))
    bound = thermal_bound(signed,w,12,amp)
    assert F(bound['upper_per_W2_exact'])==F(1,4)
    assert F(bound['best_upper_exact'])*F(4,9) < F('90.812246650')
    assert F(bound['best_upper_exact']) < F('204.327554962')


def audit_projected(bundle):
    info = bundle['summary']
    target = fractions(bundle['target'])
    raw = [r['entries'] for r in bundle['raw_rows']]
    witness = fractions(bundle['feasible_w_scaled'])
    beta_radius = bessel_upper(6*F(info['beta']))
    periods = info['periods']
    words = bundle['word_table']
    def radius(i):
        return beta_radius**len(heatbath_edges(tuple(words[i]),periods))
    assert all(abs(v)<=radius(i) for i,v in witness.items())
    for entries in raw:
        assert sum(c*witness[i] for i,c in entries if i in witness)==0
    assert sum(v*witness.get(i,0) for i,v in target.items())==F(info['full_system_positive_feasible_exact'])>0
    total = 0
    duals = iter(map(F,bundle['direct_dual']))
    residual_direct,residual_all = defaultdict(F,target),defaultdict(F,target)
    assert len(bundle['projected'])==len(bundle['projected_dual'])
    for pr,y in zip(bundle['projected'],map(F,bundle['projected_dual'])):
        lhs = defaultdict(F)
        for j,multiple in fractions(pr['multipliers_of_raw_rows']).items():
            for i,c in raw[j]:
                lhs[i] += multiple*c
        lhs = {i:v for i,v in lhs.items() if v}
        assert lhs==fractions(pr['row']) and lhs.keys()<=target.keys()
        yd = next(duals) if pr['direct'] else 0
        for i,c in lhs.items():
            residual_all[i]-=y*c
            residual_direct[i]-=yd*c
        total += 1
    assert next(duals,None) is None
    for residual,name in ((residual_all,'exact_upper_with_indirect'),(residual_direct,'exact_upper_direct')):
        assert sum(abs(v)*radius(i) for i,v in residual.items() if v)==F(bundle[name])
    print(info['channel'],len(raw),'raw identities,',total,'projected identities; both dual budgets verified')


if __name__=='__main__':
    audit_midcircle()
    compressed = (DATA/'local_loop_certificates.json.gz').read_bytes()
    assert sha256(compressed).hexdigest()==json.loads((DATA/'local_loops.json').read_text())['gzip_sha256']
    for row in json.loads(gzip.decompress(compressed)):
        raw = {int(k):F(v) for k,v in row['raw_W_coefficients'].items()}
        obj = objective_for(row['reader'],raw)
        assert obj['objective_by_loop']==row['objective']['objective_by_loop']
        assert primal_certificate(obj,row['dual'])==row['primal']
        signed = signed_row(2**row['j'],row['kind'],F(row['cap']),F(row['z']))
        side = row['native_square_side']
        # A single spatial origin has no relative-position volume multiplier.
        amp = wilson_amplitude(1,side,F(row['beta']))
        assert F(amp['W2_two_reader_heat_exact'])==F(amp['W2_best_exact'])
        bound = thermal_bound(signed,raw,row['length']//side,amp)
        print('local paired heat bound',row['length'],row['kind'],row['beta'],bound['best_upper_round_up'])
    print('all eight single-site certificates verified',flush=True)
    with gzip.open(DATA/'indirect_certificate.json.gz','rt') as source:
        for bundle in json.load(source):
            audit_projected(bundle)
