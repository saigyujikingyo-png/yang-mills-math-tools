"""Long path after the fixed 16384 pilot. Requires replay.py, GCC and AVX2."""
from replay import cfg,data,root,here,sp,Path,ThreadPoolExecutor,argparse,tempfile
import csv

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--check',action='store_true')
    p.add_argument('--smoke',action='store_true')
    p.add_argument('--rest',action='store_true',help='additional six archived pairs, same 65536 protocol')
    a=p.parse_args()
    if a.rest and (a.smoke or a.check):raise ValueError('choose just one mode')
    n=cfg['grid'] if a.check else 65536
    seed=cfg['seed'] if a.check else 823515498219
    if a.smoke:n=64;seed=cfg['seed']
    src=(root/'scalar/mixed_paired_seam_alignment.cpp').read_text()
    slab=(root/'slabs/heatbath.cpp').read_text()
    src=src[:src.rindex('int main(')].replace('#include "../slabs/heatbath.cpp"',slab.replace('class Slab {','class Slab {\npublic:'))
    arm=(here.parent/'seam-motion/motion.cpp').read_text().split('void output(')[0]+'\n}\n'
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        (d/'test.cpp').write_text(src+'\n'+arm+(here/'pack.cpp').read_text())
        sp.run(['g++','-std=c++17','-O3','-march=x86-64-v3','-ffp-contract=off',str(d/'test.cpp'),'-o',str(d/'test')],check=True)
        def worker(q):
            z=[*q,seed,n,cfg['block']]
            return sp.check_output([str(d/'test'),str(data),*map(str,z)],text=True)
        anchors=[(i,cfg['draw']) for i in cfg['pairs']]
        if a.rest:anchors=[(2,16),(3,16),(0,48),(1,48),(2,48),(3,48)]
        rows=[(i,t,r,o) for i,t in anchors for r in (0,1) for o in (1,-1)]
        print('pair,draw,sign,fork,replica,direction,seed,work',flush=True)
        if a.check and not a.smoke:
            with (here/'arms.csv').open() as f:old={d['seed']:d['work'] for d in csv.DictReader(f)}
        with ThreadPoolExecutor(max_workers=min(max(1,a.jobs),5)) as pool:
            for b in pool.map(worker,rows):
                if a.check and not a.smoke:
                    for s in b.splitlines():
                        x=s.split(',')
                        assert old[x[-2]]==x[-1],x
                print(b,end='',flush=True)
if __name__=='__main__':main()
