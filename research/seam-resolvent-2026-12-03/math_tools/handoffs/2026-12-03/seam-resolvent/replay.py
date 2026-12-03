"""Reconstruct the old-root protocol using isolated compilation and independent probe RNGs."""
import argparse, json, subprocess as sp, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[3]
cfg=json.loads((here/'protocol.json').read_text())
data=root/'scalar/mixed_paired_cover_probe_data'
def build(d):
    src=(root/'scalar/mixed_paired_seam_alignment.cpp').read_text()
    slab=(root/'slabs/heatbath.cpp').read_text()
    assert slab.count('class Slab {')==1
    src=src[:src.rindex('int main(')].replace('#include "../slabs/heatbath.cpp"',slab.replace('class Slab {','class Slab {\npublic:'))
    arm=(here.parent/'seam-motion/motion.cpp').read_text().split('void output(')[0]+'\n}\n'
    (d/'trial.cpp').write_text(src+'\n'+arm+(here/'node.cpp').read_text())
    sp.run(['g++','-std=c++17','-O3','-march=x86-64-v3','-ffp-contract=off',str(d/'trial.cpp'),'-o',str(d/'trial')],check=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--smoke',action='store_true')
    p.add_argument('--one',action='store_true')
    a=p.parse_args()
    n,b,L,nodes=[cfg[k] for k in ('grid','block','last_lag','nodes')]
    if a.smoke:n,L,nodes=64,2,[8,32,56]
    with tempfile.TemporaryDirectory() as td:
        d=Path(td);build(d)
        def run(q):
            args=[q[0],cfg['draw'],*q[1:],cfg['seed'],n,b,L,*nodes]
            out=sp.check_output([str(d/'trial'),str(data),*map(str,args)],text=True)
            assert len(out.strip().split(','))==10+len(nodes)*(L+3)
            return out
        rows=[(i,f,r,o) for f in range(cfg['branches']) for i in cfg['pairs'] for r in (0,1) for o in (1,-1)]
        if a.smoke:rows=rows[:8]
        if a.one:rows=rows[:1]
        cols=['pair','draw','sign','fork','replica','direction','seed','aligned']
        for t in range(len(nodes)):cols+=['node'+str(t),'prefix'+str(t)]+[f'jump{t}_{k}' for k in range(L+1)]
        print(','.join(cols+['work','error']),flush=True)
        with ThreadPoolExecutor(max_workers=min(max(1,a.jobs),5)) as pool:
            for x in pool.map(run,rows):print(x,end='',flush=True)
if __name__=='__main__':main()
