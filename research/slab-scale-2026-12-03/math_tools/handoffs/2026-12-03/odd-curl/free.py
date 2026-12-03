"""Massless four-dimensional scalar stress. Integer enclosures, no floating decisions."""
import json

def intervals(n,c):
    S=1<<(3*n+96)
    a=b=0;den=m=sum(c)
    for i,v in enumerate(c):
        x=2*i
        num=m*(1 if i==0 else 2)*(-1)**i*(n*n-4*x*x)*S
        d=(n*n+x*x)**6
        a+=num//d
        b-=-num//d
        m-=v
    assert m==0 and a>0
    return a,b,S*den

def run():
    a,b=[1],[1,2]
    out=[];runs=[];last=None
    for n in range(1,781):
        lo,hi,D=intervals(n,b)
        p,q=5**n,4**n*n**10
        assert (hi*p<D or lo*p>D) and (hi*q<D or lo*q>D)
        signs=(hi*p<D,lo*q>D)
        if signs!=last:
            runs.append([n,n,*signs]);last=signs
        else:runs[-1][1]=n
        if n in (2,64,144,145) or 769<=n<=775:
            out.append([n,format(lo*p/D,'.10g'),format(lo*q/D,'.10g')])
        c=[0]*(len(b)+1)
        for j,x in enumerate(b):
            c[j]+=2*x;c[j+1]+=4*x
        for j,x in enumerate(a):c[j]-=x
        a,b=b,c
    assert runs[1]==[2,144,True,True] and runs[2][0]==145 and not any(runs[-1][2:])
    return dict(columns=['first','last','absolute','ratio'],runs=runs,sample=out)
if __name__=='__main__':print(json.dumps(run(),indent=2))
