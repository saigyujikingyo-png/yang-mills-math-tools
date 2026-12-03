"""Read-only comparison with archived rational values and optional Lean audit."""
from pathlib import Path
import re
import subprocess
import sys

base = Path(__file__).resolve().parent
root = base.parents[3]
if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    out = subprocess.check_output([sys.executable, '-B','-m','scalar.shear_wall_martingale'],cwd=root)
    assert out == (base/'report.json').read_bytes()
    print('12 open-pair and 72 ordered-prefix cases, SU(2) constants and controls OK')
    if '--lean' in sys.argv:
        src = (base/'Martingale.lean').read_text()
        names = re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names) == 8
        src += ''.join('\n#print axioms WallMartingale.'+s for s in names)+'\n'
        audit = subprocess.check_output(['lean','--stdin'],input=src,text=True,cwd=root/'math_tools/lean')
        assert 'sorryAx' not in audit and all('WallMartingale.'+s in audit for s in names)
        print('8 Lean scalar checks OK')
