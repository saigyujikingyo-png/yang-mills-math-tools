"""Read-only replay. Python -B, NumPy, SciPy, SymPy, with optional Lean 4."""
import json
import os
from pathlib import Path
import subprocess
import sys
import re

BASE=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('normal Python with assertions is required')
sys.dont_write_bytecode=True
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'

import arms
import bridge
import calibrate
import fields
import geometry
import order
import pressure
import radial
import shift


def run():
    return {mod.__name__:mod.verify() for mod in (arms,bridge,calibrate,fields,geometry,order,pressure,radial,shift)}

def compare(a,b,path=''):
    if type(a)!=type(b):
        raise AssertionError((path,type(a),type(b)))
    if isinstance(a,dict):
        assert a.keys()==b.keys(),path
        for k in a:
            compare(a[k],b[k],path+'/'+k)
    elif isinstance(a,list):
        assert len(a)==len(b),path
        for i,(x,y) in enumerate(zip(a,b)):
            compare(x,y,path+'/'+str(i))
    elif isinstance(a,float):
        assert abs(a-b)<=2e-10*max(1,abs(b)),(path,a,b)
    else:
        assert a==b,(path,a,b)


def main(args):
    root=None
    if '--fields' in args:
        i=args.index('--fields')
        root=Path(args[i+1]).resolve()
        args=args[:i]+args[i+2:]
    if any(x not in ('--json','--lean') for x in args):
        raise SystemExit('use --lean, --fields DIR or --json')
    out=json.loads(json.dumps(run(),allow_nan=False))
    raw=json.loads((BASE/'field-report.json').read_text())
    assert len(raw['hashes'])==len(raw['table'])==16 and raw['atoms']==165888
    assert raw['aggregate']==fields.ARCHIVE_HASH
    import numpy as np
    G=np.array(raw['gram'])
    assert np.max(abs(G-np.mean(raw['table'],axis=0)))<2e-13
    assert np.max(abs(G[:,2]-G[:,3]-G[:,4]))<3e-13
    if root:
        compare(fields.original(root),raw,'archived')
    if '--json' in args:
        print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False))
        return
    compare(out,json.loads((BASE/'report.json').read_text()))
    lean=(BASE/'ReplicaShift.lean').read_text()
    assert not re.search(r'\b(sorry|admit|axiom)\b',lean)
    count=len(re.findall(r'^theorem ',lean,re.M))
    assert count==30
    print('PASS',', '.join(out))
    if '--lean' in args:
        subprocess.run(['lean','ReplicaShift.lean'],cwd=BASE,check=True)
        print('PASS',count,'Lean scalar checks')
    print('No continuum gap is inferred.')


if __name__=='__main__':
    main(sys.argv[1:])
