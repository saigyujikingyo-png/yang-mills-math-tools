from pathlib import Path
import subprocess as sp,sys,hashlib,concurrent.futures as cf
base=Path(__file__).resolve().parent
root=base.parents[3]
def run(exe,j):
    return sp.check_output([str(exe),str(j),'192','512','6','256','710713440423','0'])
def build(exe):
    sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',root/'scalar/shear_corner_arms.cpp','-o',exe],check=True)
if __name__=='__main__':
    dest=Path(sys.argv[1])
    dest.mkdir(exist_ok=True)
    exe=dest/'worker'
    build(exe)
    def get(i):
        name=dest/f'part-{i:02d}.csv'
        data=run(exe,i)
        assert len(data.splitlines())==192
        name.write_bytes(data)
        print(i,hashlib.sha256(data).hexdigest()[:12],flush=True)
        return data
    with cf.ThreadPoolExecutor(int(sys.argv[2])) as pool:data=b''.join(pool.map(get,range(32)))
    (dest/'chains.csv').write_bytes(data)
    print(hashlib.sha256(data).hexdigest())
