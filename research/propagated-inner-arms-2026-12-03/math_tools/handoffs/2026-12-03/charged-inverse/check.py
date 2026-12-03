"""Read-only checks in project or offline archive."""
from pathlib import Path
import json,os,subprocess as sp,sys,re
base=Path(__file__).resolve().parent
root=base.parents[3]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for item in ('bounds','audit','frames'):
        data=sp.check_output([sys.executable,'-B',base/(item+'.py')],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
        assert json.loads(data)==json.loads((base/(item+'.json')).read_bytes()),item
        print(item,'OK')
    if '--lean' in sys.argv:
        src=(base/'Charged.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==15
        src+=''.join('\n#print axioms Charged.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('Charged.'+x in p.stdout for x in names)
        print('15 Lean scalar checks OK')
