"""Fresh ordinary six-circles for the single odd difference."""
from source import read,compile_sources,ThreadPoolExecutor,Path,np,sys,sp,tempfile,argparse
from produce import replace

def run(jobs):
    probe,_=compile_sources()
    probe=replace(probe,'71803669175313ULL','753117431627703ULL')
    probe=replace(probe,'u.size()*sizeof(Q));break;','u.size()*sizeof(Q));')
    with tempfile.TemporaryDirectory() as d:
        q=Path(d);f=q/'seed.cpp'
        f.write_text(probe)
        sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',f,'-o',q/'seed'],check=True)
        def one(i):
            p=sp.run(['nice','-n','14',q/'seed','6',str(i)],capture_output=True,check=True)
            diag=np.fromstring(p.stdout.decode().strip().replace('\n',','),sep=',').reshape(96,9)
            states=np.frombuffer(p.stderr,dtype='=f8').reshape(96,6,216,4,4)
            a=np.array([read(x).mean(0) for x in states])
            return np.column_stack((np.full(96,i),np.arange(96),a[:,:4],diag[:,0]))
        with ThreadPoolExecutor(max_workers=min(4,jobs)) as pool:
            for block in pool.map(one,range(64)):
                np.savetxt(sys.stdout,block,fmt='%.12g',delimiter=',')
if __name__=='__main__':
    opt=argparse.ArgumentParser();opt.add_argument('--jobs',type=int,default=2)
    run(opt.parse_args().jobs)
