"""Read-only replay of midpoint compression and the archived stage 265 summaries."""
from pathlib import Path
import subprocess as sp,sys,os,re
base=Path(__file__).resolve().parent
root=base.parents[3]
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions must be enabled")
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1')
    result=sp.check_output([sys.executable,'-B','-m','scalar.shear_midpoint_cells'],cwd=root,env=env)
    assert result==(base/'report.json').read_bytes()
    print('504 power and 672 lag minors, 4 sign reversals, 4 normal grids, 24 stage-265 root summaries OK')
    if '--lean' in sys.argv:
        src=(base/'Cells.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==12
        src+=''.join('\n#print axioms MidpointCells.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('MidpointCells.'+x in p.stdout for x in names)
        print('12 Lean scalar checks OK')
