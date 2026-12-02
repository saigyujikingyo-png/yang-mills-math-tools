"""A fixed dense D4 star from an archived Wilson field. Assess conditional acceptance cost."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta as beta_law

from .d4_tree_refresh import CONJ, EDGES, WilsonStar, multiply


ROOT=Path(__file__).resolve().parents[1]
CARD=ROOT/'math_tools/handoffs/2026-12-02/signed-shift-audit'


def measure():
    spec=json.loads((CARD/'tree-example-design.json').read_text())
    raw=(ROOT/spec['field']).read_bytes()
    assert sha256(raw).hexdigest()==spec['field_sha256']
    u=np.frombuffer(raw,dtype='<f4').reshape(6,12,12,12,4,4).astype(float)
    u/=np.linalg.norm(u,axis=-1,keepdims=True)
    o=np.array(spec['site_txyz']); ext=np.array([6,12,12,12]); k=np.eye(4,dtype=int)
    arms=[o+sign*d for d in k for sign in (1,-1)]
    def link(a,b):
        delta=b-a; j=int(np.argmax(abs(delta))); assert abs(delta).sum()==1
        t,x,y,z=(a if delta[j]>0 else b)%ext
        q=u[t,z,y,x,j];return q if delta[j]>0 else q*CONJ
    rng=np.random.default_rng(spec['auxiliary_seed']);coupling=spec['beta'];fields={}
    for a,b in EDGES:
        x,y=arms[a],arms[b];other=x+y-o
        path1=multiply(link(x,o),link(o,y));path2=multiply(link(x,other),link(other,y))
        fields[a,b]=coupling*(path1+path2)+np.sqrt(coupling)*rng.normal(size=4)
    star=WilsonStar(fields)
    rng=np.random.default_rng(spec['proposal_seed']);coins=np.random.default_rng(spec['acceptance_seed'])
    n=spec['proposal_count'];batch=spec['batch']; assert n%batch==0
    successes=0;weights=[]
    for _ in range(n//batch):
        _,log_accept=star.propose(batch,rng)
        successes+=int(np.count_nonzero(-coins.exponential(size=batch)<=log_accept))
        weights.append(np.exp(log_accept))
    upper=float(beta_law.ppf(.95,successes+1,n-successes)) if successes<n else 1.
    return {'site_txyz':o.tolist(),'active_edges':len(fields),'chords':len(star.chords),
            'total_strength':sum(float(np.linalg.norm(q)) for q in fields.values()),
            'residual_strength':star.R,'jensen_log_acceptance_lower':star.residual_mean()-star.R,
            'proposals':n,'accepted':successes,'conditional_binomial_upper_95':upper,
            'conditional_expected_proposals_lower_95':1/upper,
            'descriptive_mean_acceptance_weight':float(np.mean(weights)),
            'fields':{f'{a},{b}':q.tolist() for (a,b),q in fields.items()}}


if __name__=='__main__':
    print(json.dumps(measure(),indent=2))
