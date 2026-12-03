"""Replay first and last cold/hot pairs from each frozen archive, or all rows."""
from pathlib import Path
import tempfile,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from generate import build,run,here,runall
def corners(jobs=12):
    with tempfile.TemporaryDirectory() as d,ThreadPoolExecutor(jobs) as pool:
        todo=[]
        for L in (4,6,8,12):
            exe=Path(d)/str(L)
            build(exe,L)
            for i in (0,1,46,47):
                todo.append((L,i,pool.submit(run,exe,i,1)))
        for L,i,fut in todo:
            a=np.load(here/f'box{L}.npz',allow_pickle=False)['x'][i]
            assert fut.result()==a.tobytes(),(L,i)
            print(L,i,'bitwise OK',flush=True)
if __name__=='__main__':
    if '--all' in sys.argv:runall(here,18)
    else:corners()
