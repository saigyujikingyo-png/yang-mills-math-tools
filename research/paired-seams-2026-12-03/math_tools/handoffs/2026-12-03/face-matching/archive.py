"""Recreate old four/eight-slice trajectories. Check all old bytes before returning new columns."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess as sp
import tempfile
import hashlib
import sys
here=Path(__file__).resolve().parent
old=here.parent/'circle-pins'
def run(jobs=2):
    src=(old/'probe.cpp').read_text()
    inc='#include "../../../../slabs/heatbath.cpp"'
    assert src.count(inc)==1
    src=src.replace(inc,'#include "'+str(here.parents[3]/'slabs/heatbath.cpp')+'"')
    needle='    std::array<double,9> out{};'
    assert src.count(needle)==1
    src=src.replace(needle,(here/'labels.inc').read_text()+'\n'+needle)
    original=(old/'frames.csv').read_bytes().splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as t:
        path=Path(t)
        (path/'probe.cpp').write_text(src)
        binary=path/'probe'
        sp.run(['g++','-std=c++17','-ffp-contract=off','-O3',path/'probe.cpp','-o',binary],check=True)
        def one(args):
            n,i=args
            r=sp.run(['nice','-n','15',binary,str(n),str(i)],capture_output=True,check=True)
            idx=((n-4)*16+i)*96
            if r.stdout!=b''.join(original[idx:idx+96]):raise ValueError(('frame mismatch',args))
            if len(r.stderr.splitlines())!=96:raise ValueError(('column mismatch',args))
            return r.stderr
        with ThreadPoolExecutor(max_workers=jobs) as ex:
            return b''.join(ex.map(one,[(n,i) for n in (4,8) for i in range(16)]))
if __name__=='__main__':
    z=run()
    if sys.argv[1:]==['--stdout']:sys.stdout.buffer.write(z)
    else:
        assert z==(here/'labels.csv').read_bytes()
        print('32 original chains 3072 frames OK',hashlib.sha256(z).hexdigest())
