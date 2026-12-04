"""Simultaneous lower matrices for shifts of the same finite Wilson sources."""
from importlib.util import module_from_spec, spec_from_file_location
from fractions import Fraction as F
from pathlib import Path
import json
import hashlib

ROOT = Path(__file__).resolve().parents[4]
TEAM = ROOT/'math_tools/handoffs/2026-12-03/corner-team'
spec = spec_from_file_location('archive', TEAM/'seed32-evidence.py')
archive = module_from_spec(spec)
spec.loader.exec_module(archive)

def analyze(run):
    length, side = run['period'], run['side']
    data = [[[F.from_float(v) for v in t] for t in row['conditional']] for row in run['rows']]
    block, rate = (8,F(43,100)) if side == 4 else (6,F(27,100))
    eps = [8*side**3*rate**((length-j)//block)+F(1,10**10) for j in range(len(data[0]))]
    g = F(17,16)
    cols = ([1,0,0,0],[-g,1,0,0],[g*g,-2*g,1,-1])
    def row(weights):
        vals = [sum(v*t[j][k] for (j,k), v in weights.items()) for t in data]
        pad = sum(abs(v)*eps[j] for (j,k),v in weights.items())
        return archive.interval(vals,pad)[1:]
    def spatial_bound(q):
        entries=[]
        for col in cols:
            weights = {(j,k):c*t for j,t in enumerate([-q,1,q,-1]) for k,c in enumerate(col) if c}
            entries.append(row(weights))
        a, b, c = entries
        return a[0], c[0], a[0]*c[0]-max(x*x for x in b)
    q = F(1,1000) if length==288 else F(1,125)
    print(side,length,'spatial threshold',q,[float(v) for v in spatial_bound(q)])
    assert min(spatial_bound(q)) > 0
    if length != 288:
        return
    past = archive.linear_rows(6)
    lo = row(past['D0'])[0]
    dlow = row(past['Dcenter'])[0] - max(x*x for x in row(past['t']))/lo
    alpha = row(past['D1'])[1]/lo
    beta = F(2299188,1000000)
    neg = 208/beta**2
    trace = neg/lo + (alpha**2*neg-row(past['D1'])[0])/dlow
    rho = 1/trace
    det0 = dlow*lo
    rho2 = det0/(neg*row(past['D1'])[1]-lo**2)
    print(side,'nu0 min',float(lo),'residual min',float(dlow),'forward ratios',
          float(rho),float(det0),float(rho2))
    assert lo>0 and dlow>0 and rho>F(1,1000) and det0>F(1,120000) and rho2>F(1,20000)

if __name__ == '__main__':
    path=TEAM/'seed32-evidence-chains.json'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==archive.CHAIN_SHA256
    for run in json.loads(path.read_bytes())['runs']:
        analyze(run)

