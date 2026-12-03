"""Independent ten-displacement sample, in chain/frame order. Archive on stdout."""
import numpy as np
from produce import Path, p, sp, argparse, ThreadPoolExecutor, run, tempfile, sys
import io
def build(exe):
    code=(p/'circle.cpp').read_text()
    assert code.count('int main(')==1
    unit=code.split('int main(')[0]+(p/'line.cpp').read_text()
    sp.run(['g++','-std=c++17','-O3','-ffp-contract=off','-I',p,'-x','c++','-','-o',exe],
           input=unit.encode(),check=True)
def produce(jobs):
    with tempfile.TemporaryDirectory() as folder:
        exe=Path(folder)/'line'
        build(exe)
        data=[]
        with ThreadPoolExecutor(max_workers=max(1,min(10,jobs))) as pool:
            for i,v in enumerate(pool.map(lambda j:run(exe,j),range(48))):
                data.append(np.frombuffer(v,dtype='=f8').reshape(72,35))
                print(i,file=sys.stderr,flush=True)
        return np.array(data)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--jobs',type=int,default=2)
    d=produce(a.parse_args().jobs)
    assert np.isfinite(d).all()
    b=io.BytesIO()
    np.savez_compressed(b,rows=d)
    sys.stdout.buffer.write(b.getvalue())
