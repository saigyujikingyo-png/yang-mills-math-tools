"""Two independent ordinary 6-circles, cuts at 2 and 4, matched adjoint order coins."""
from confirm import sources,replace,ThreadPoolExecutor,Path,sp,tempfile,np,sys,gauge,rotated,inv,argparse
from transport import cross

def build():
    probe,engine=sources()
    probe=replace(probe,'612039013776351ULL','71803669175313ULL')
    probe=replace(probe,'i>=32','i>=64')
    for a,b in [('7381290400171ULL','89997131287779ULL'),
        ('    int n;','    int n,cut;\n    std::vector<int> half[2];'),
        ('Arm(int n_,Random& random)','Arm(int n_,int cut_,Random& random)'),
        ('n(n_){','n(n_),cut(cut_){'),
        ('t==0||t==n/2','t==0||t==cut'),('t==n/2-1','t==cut-1'),
        ('else other.push_back(i);','else {other.push_back(i);half[t>=cut].push_back(i);}'),
        ('if(i/(4*V)<n/2)','if(i/(4*V)<cut)'),
        ('Arm a(4,init),b(8,init);','Arm a(6,2,init),b(6,4,init);'),
        ('void sweep(Random& random,bool backward,bool reflect){',
         'void scan(Random& random,bool backward,bool reflect,const std::vector<int>& other){'),
        ('for(auto i:even) update(i,random,false);',''),
        ('a.reset();b.reset();','''a.reset();b.reset();
        std::vector<int> shortcoin(steps),longcoin(steps);
        for(int k=1;k<steps;k++){
            shortcoin[k]=random.uniform()<.5; longcoin[k]=random.uniform()<.5;
        }'''),
        ('''a.sweep(random,random.uniform()<.5,mode!=0);
                b.sweep(random,random.uniform()<.5,mode!=0);''',
         '''for(auto i:a.even)a.update(i,random,false);
                for(auto i:b.even)b.update(i,random,false);
                int k=j+1;
                a.scan(random,shortcoin[k],true,a.half[0]);
                b.scan(random,longcoin[k],true,b.half[0]);
                a.scan(random,!longcoin[steps-k],true,a.half[1]);
                b.scan(random,!shortcoin[steps-k],true,b.half[1]);''')]:
        engine=replace(engine,a,b)
    return probe,engine

def cost(s,x,i):
    a=s[None,:,:,1:,:];u=s[None,:,:,0,:];j=np.array([0,i])
    return (cross(x[None],a[:,j+1],u[:,j])+cross(a[:,j-1],x[None],u[:,j-1])).sum(1)[0]

def run(jobs):
    with tempfile.TemporaryDirectory() as d:
        q=Path(d)
        for name,src in zip(('seed','path'),build()):
            f=q/(name+'.cpp')
            f.write_text(src)
            sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',f,'-o',q/name],check=True)
        def start(i):
            p=sp.run(['nice','-n','12',q/'seed','6',str(i)],capture_output=True,check=True)
            return np.frombuffer(p.stderr,dtype='=f8').reshape(6,216,4,4),np.fromstring(p.stdout,sep=',')
        def one(i):
            s,ss=start(i);l,ll=start(i+32)
            x=s[[0,2],:,1:,:];y=l[[0,4],:,1:,:]
            g=gauge(x,y)
            assert np.max(abs(gauge(y,x)-inv(g)))<1e-10
            y1=rotated(y,g);x1=rotated(x,inv(g))
            buf=b''.join(np.ascontiguousarray(z,dtype='=f8').tobytes() for z in [s,y1,l,x1])
            p=sp.run(['nice','-n','12',q/'path',str(i),'4096','1'],input=buf,capture_output=True)
            if p.returncode:raise RuntimeError((i,p.stderr[:400]))
            row=np.fromstring(p.stdout,sep=',')
            assert len(row)==7 and tuple(row[:3])==(i,1,4096) and len(ss)==len(ll)==9
            arr=np.r_[row,cost(s,x,2)+cost(l,y,4)-cost(s,y1,2)-cost(l,x1,4),ss,ll]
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
