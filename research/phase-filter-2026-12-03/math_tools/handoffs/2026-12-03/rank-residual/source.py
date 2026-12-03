"""64 previously fixed six-layer circles. Keep all spatial cross terms in K and S."""
from produce import here,base,compile_sources,sp,sys,np,Path,tempfile,ThreadPoolExecutor,argparse,ids,step,mul

def words(f):
    def P(i,j):
        e=f[:,:,i+1,:];g=f[:,:,j+1,:]
        return np.sum(mul(e,g[:,step[:,i],:])*mul(g,e[:,step[:,j],:]),-1)
    return .5*(P(0,2)-P(1,2))
def read(f):
    v=words(f)
    def shift(k):return np.roll(v,-k,axis=0)
    a,b,c,d,e=[shift(k) for k in range(5)]
    def pair(x,y):return (x*y).mean(axis=1)
    u=pair(a,b);r=pair(a,d)
    trial=d/8
    out=np.column_stack((pair(a,a),u,pair(a,c),r,pair(c,e),pair(c-trial,e-trial),
        u*np.roll(u,-3),r*r,pair((c+e)/2-trial,(c+e)/2-trial),
        pair(c-trial,c-trial),pair(c-trial,e-trial)-pair(c,e),pair(c-trial,d),pair(e-trial,d)))
    assert abs((out[:,2]-out[:,4]).mean())<1.e-14
    assert abs(out[:,5].mean()-(out[:,2].mean()-out[:,1].mean()/4+out[:,0].mean()/64))<1.e-14
    assert np.max(abs(out[:,6]-np.roll(out[:,6],3)))<1e-14
    return out
def run(jobs):
    ref=np.loadtxt(base/'middle.csv',delimiter=',')
    probe,_=compile_sources()
    with tempfile.TemporaryDirectory() as d:
        q=Path(d)
        f=q/'seed.cpp';f.write_text(probe)
        sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',f,'-o',q/'seed'],check=True)
        def one(i):
            p=sp.run(['nice','-n','14',q/'seed','6',str(i)],capture_output=True,check=True)
            raw=np.fromstring(p.stdout,sep=',')
            assert np.array_equal(np.array([float('%.12g'%u) for u in raw]),ref[i%32,9+i//32*9:18+i//32*9])
            field=np.frombuffer(p.stderr,dtype='=f8').reshape(6,216,4,4)
            a=read(field)
            return np.column_stack((np.full(6,i),np.arange(6),a))
        with ThreadPoolExecutor(max_workers=min(4,jobs)) as pool:
            for block in pool.map(one,range(64)):
                np.savetxt(sys.stdout,block,fmt='%.12g',delimiter=',')
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--jobs',type=int,default=2)
    run(cli.parse_args().jobs)
