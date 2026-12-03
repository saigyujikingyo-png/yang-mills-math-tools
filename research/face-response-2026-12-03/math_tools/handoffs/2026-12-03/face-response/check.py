"""Read-only audits. Standard library, NumPy, SciPy. Optionally Lean without mathlib."""
import json,os,subprocess,sys
from pathlib import Path
root=Path(__file__).resolve().parent
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    items=['gate','chaos','ops','third']
    for f in items:
        raw=subprocess.check_output([sys.executable,'-B',str(root/(f+'.py'))],
                             env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
        assert raw==(root/(f+'.json')).read_bytes(),f
    for i in (1,2):
        j=json.loads(subprocess.check_output([sys.executable,'-B',str(root/'gate.py'),'--lags','1',str(i),'--projected']))
        assert [row[0] for row in j['mixed_c']]==([1,3,5,7] if i==1 else [1,3,5,7,9,11])
    lean=0
    if '--lean' in sys.argv:
        src=(root/'Face.lean').read_text()
        names=[l.split()[1] for l in src.splitlines() if l.startswith('theorem ')]
        assert len(names)==20
        src+='\n'+'\n'.join('#print axioms FaceResponse.'+x for x in names)+'\n'
        o=subprocess.check_output(['lean','-DwarningAsError=true','--stdin'],input=src,text=True)
        assert 'sorryAx' not in o and all('FaceResponse.'+x in o for x in names)
        lean=len(names)
    print(json.dumps(dict(checked=items,lean=lean,raw_rows=6144,diagnostic=12800,columns=151)))
