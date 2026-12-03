"""Single frozen follow-up; one full transport per new pair. Write to stdout only."""
from replay_paths import ThreadPoolExecutor,Path,sp,tempfile,np,sys,root,here,up,replace,gauge,rotated,inv,argparse
from transport import seams

def sources():
    raw=(root/'slabs/heatbath.cpp').read_text()
    probe=replace((up/'probe.cpp').read_text(),'#include "../../../../slabs/heatbath.cpp"',raw)
    for a,b in [('9830219485237ULL','612039013776351ULL'),('i>=16','i>=32'),
                ('i%2?768:512','i%2?2048:1536'),('        circle::record(lat,n);',
                  '        circle::record(lat,n);\n        auto u=lat.snapshot();std::cerr.write(reinterpret_cast<const char*>(u.data()),u.size()*sizeof(Q));break;')]:
        probe=replace(probe,a,b)
    body=(here/'paths.cpp').read_text()
    for a,b in [('43897179ULL','7381290400171ULL'),('for(int steps=1;','for(int steps=maxlevel;'),
                ('    int n;','    double left=0;\n    int n;'),('double c=0;','double c=0;left=0;'),
                ('c+=logz(dot(a,a));','double ell=logz(dot(a,a));c+=ell;if(i/(4*V)<n/2)left+=ell;'),
                ('double work=0','double leftwork=0,work=0'),
                ('const double old=sum(x),now=sum(y);',
                 'const double old=sum(x);leftwork+=a.left+b.left;\n            const double now=sum(y);leftwork-=a.left+b.left;'),
                ('<<maxterm<<','<<maxterm<<","<<leftwork<<')]:
        body=replace(body,a,b)
    engine=replace(raw,'class Slab {','class Slab {\npublic:')
    return probe,'#define main inherited_slab_main\n'+engine+'\n#undef main\n'+body

def run(jobs):
    with tempfile.TemporaryDirectory() as d:
        q=Path(d)
        for name,src in zip(('seed','path'),sources()):
            f=q/(name+'.cpp')
            f.write_text(src)
            sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',f,'-o',q/name],check=True)
        def start(n,i):
            p=sp.run(['nice','-n','12',q/'seed',str(n),str(i)],capture_output=True,check=True)
            return np.frombuffer(p.stderr,dtype='=f8').reshape(n,216,4,4),np.fromstring(p.stdout,sep=',')
        def one(i):
            s,ss=start(4,i);l,ll=start(8,i)
            x=s[[0,2],:,1:,:];y=l[[0,4],:,1:,:]
            g=gauge(x,y)
            assert np.max(abs(gauge(y,x)-inv(g)))<1.e-10
            y1=rotated(y,g);x1=rotated(x,inv(g))
            chunks=[s,y1,l,x1]
            base=seams(s[None],x[None])+seams(l[None],y[None])
            new=seams(s[None],y1[None])+seams(l[None],x1[None])
            buf=b''.join(np.ascontiguousarray(z,dtype='=f8').tobytes() for z in chunks)
            p=sp.run(['nice','-n','12',q/'path',str(i),'4096','1'],input=buf,capture_output=True)
            if p.returncode:raise RuntimeError((i,p.stderr[:400]))
            row=np.fromstring(p.stdout,sep=',')
            assert len(row)==7 and tuple(row[:3])==(i,1,4096) and len(ss)==len(ll)==9
            arr=np.r_[row,(base-new)[0],ss,ll]
            assert np.isfinite(arr).all() and arr.size==27
            return arr
        with ThreadPoolExecutor(max_workers=max(1,min(jobs,4))) as pool:
            for row in pool.map(one,range(32)):
                np.savetxt(sys.stdout,row[None],fmt='%.12g',delimiter=',')
                sys.stdout.flush()
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--jobs',type=int,default=2)
    run(cli.parse_args().jobs)
