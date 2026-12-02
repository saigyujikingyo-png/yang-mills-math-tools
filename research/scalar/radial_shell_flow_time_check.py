"""Recompute archived means, C and Q from CSV with independent standard-library arithmetic."""
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, stdev


DATA=Path(__file__).with_name('radial_shell_flow_time_data')


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_geometry(L):
    archive=json.loads((DATA/f'results_L{L}.json').read_text())
    d=2 if L==24 else 1;n=L//d;errors=dict(mean=0.,C=0.,Q=0.,Q_se=0.)
    for key in ('B1','B2','plaquette1','plaquette2'):
        chain_mu=[];chain_cov=[];chain_q=[]
        for c in range(12):
            path=DATA/f'L{L}_chain{c:02d}.csv'
            assert file_hash(path)==archive['raw_sha256'][path.name]
            with path.open() as f:
                rows=[r for r in csv.DictReader(f) if r['denominator']=='16' and (not key.endswith('2') or r['both']=='1')]
            f=[float(r[key]) for r in rows]
            fields=[f[t:t+L] for t in range(0,len(f),L)];chain_mu.append(mean(f))
            base=0.1
            chain_cov.append([mean((s[i]-base)*(s[(i+j)%L]-base) for s in fields for i in range(L)) for j in range(0,L//2+1)])
            amp=d**4 if key.startswith('plaquette') else 1
            chain_q.append([n**3*amp**2*mean((s[(i+d)%L]-s[i])*(s[(i+(j+1)*d)%L]-s[(i+(j+2)*d)%L]) for s in fields for i in range(L)) for j in range(n)])
        chain_means=mean(chain_mu);removed=mean((x-.1)*(y-.1) for i,x in enumerate(chain_mu) for k,y in enumerate(chain_mu) if i!=k)
        errors['mean']=max(errors['mean'],abs(chain_means-archive['sources'][key]['mean']['value']))
        for j,obs in enumerate(zip(*chain_cov)):
            independent=n**3*(mean(obs)-removed);ref=archive['sources'][key][f'C{j}']['value']
            errors['C']=max(errors['C'],abs(independent-ref))
        vals=archive['Q'][key]['points']
        for j,obs in enumerate(zip(*chain_q)):
            errors['Q']=max(errors['Q'],abs(mean(obs)-vals['value'][j]))
            errors['Q_se']=max(errors['Q_se'],abs(stdev(obs)/math.sqrt(12)-vals['se'][j]))
    assert max(errors.values())<1e-10
    return errors


def main():
    recovery=json.loads((DATA/'resume_manifest.json').read_text())
    for fname,digest in recovery['reused'].items():assert file_hash(DATA/fname)==digest
    bytes_checked=0
    for fn,metadata in recovery['prior_partial'].items():
        path=DATA/fn;prefix=path.read_bytes()
        assert file_hash(path)==metadata['sha256'] and len(prefix)==metadata['bytes']
        assert path.with_suffix('.csv').read_bytes().startswith(prefix);bytes_checked+=len(prefix)
    paired={str(L):check_geometry(L) for L in (12,24,16)}
    out={'original_complete_files_verified':len(recovery['reused']),'newly_completed':len(recovery['pending']),
         'old_partial_files_verified':len(recovery['prior_partial']),'old_prefix_bytes_verified':bytes_checked,'arithmetic':paired}
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
