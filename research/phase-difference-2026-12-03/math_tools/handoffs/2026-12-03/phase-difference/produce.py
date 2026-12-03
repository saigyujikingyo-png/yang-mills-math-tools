"""No writes to captured data. Independent streams only within this run."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse, tempfile, sys, subprocess as sp
p=Path(__file__).resolve().parent
def build(exe):
    sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',p/'circle.cpp','-o',exe],check=True)
def run(exe,i,fixture=False):
    return sp.check_output(['nice','-n','16',exe,str(i),str(int(fixture))])
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--jobs',type=int,default=2)
    o=a.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        exe=Path(folder)/'ten'
        build(exe)
        with ThreadPoolExecutor(max_workers=max(1,min(10,o.jobs))) as pool:
            for i,data in enumerate(pool.map(lambda j:run(exe,j),range(32))):
                assert len(data.splitlines())==64
                sys.stdout.buffer.write(data)
                sys.stdout.buffer.flush()
                print(i,file=sys.stderr,flush=True)
