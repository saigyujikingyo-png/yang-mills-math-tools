"""Read-only audit of the star deletion estimates."""
from pathlib import Path
import subprocess as sp,sys,re
base=Path(__file__).resolve().parent
root=base.parents[3]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for job in ('geometry','thermal','read'):
        data=sp.check_output([sys.executable,'-B',base/(job+'.py')],cwd=root)
        if data!=(base/(job+'.json')).read_bytes():raise RuntimeError(job+' result changed')
        print(job,'OK',flush=True)
    if '--lean' in sys.argv:
        src=(base/'Deletion.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==11
        src+=''.join('\n#print axioms StarDeletion.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('StarDeletion.'+x in p.stdout for x in names)
        print('11 Lean scalar identities OK')
