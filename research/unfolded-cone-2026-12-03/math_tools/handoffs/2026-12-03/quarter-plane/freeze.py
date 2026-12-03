"""Optional high precision proposal. Verification uses only fractions and integers."""
from pathlib import Path
import mpmath as mp
import json

def proposal(d=9,m=64,precision=96,bits=224):
    mp.mp.dps=precision
    w=[mp.mpf(i)/(m+1) for i in range(1,m+1)]
    a=mp.mpf(8)/7
    # Normalize each auxiliary vector by its radius and the tangent half angle.
    M=mp.matrix([[a/(1-u*v)**(2*d)+8/(u+v)**(2*d) for v in w] for u in w])
    x=mp.lu_solve(M,mp.matrix([a]*m))
    return dict(d=d,m=m,bits=bits,numerators=[int(mp.nint(t*2**bits)) for t in x])
if __name__=='__main__':
    Path(__file__).with_name('frozen.json').write_text(json.dumps(proposal(),indent=2)+'\n')
