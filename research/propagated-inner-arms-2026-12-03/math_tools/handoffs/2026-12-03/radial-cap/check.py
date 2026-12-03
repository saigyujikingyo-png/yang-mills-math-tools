"""Read-only audit of the radial bounds."""
from pathlib import Path
import subprocess as sp,sys,re
base=Path(__file__).resolve().parent
root=base.parents[3]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    assert sp.check_output([sys.executable,'-B',base/'cap.py'])==(base/'report.json').read_bytes()
    print('Two radial trials, 801 rational points and endpoint bounds OK')
    if '--lean' in sys.argv:
        src=(base/'Cap.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==9
        src+=''.join('\n#print axioms RadialCap.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('RadialCap.'+x in p.stdout for x in names)
        print('9 Lean scalar identities OK')
