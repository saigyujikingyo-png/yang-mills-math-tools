"""Check real-weight finite forward/reverse moments on nonsymmetric finite kernels."""
import json
import numpy as np

def main():
    rng=np.random.default_rng(23801)
    rows=paid=nonsym=0
    for K in (2,3,5,12,30):
        for j in range(14):
            n=5
            size=(j%5+1)/2
            a,b=rng.normal(size=(2,n))*size
            s=np.linspace(0,1,K+1)[:,None]
            w=np.exp((1-s)*a+s*b)
            p=w/w.sum(1,keepdims=True);f=np.sqrt(p)
            c=(f[1:]*f[:-1]).sum(1)
            weights=np.r_[np.cumprod(c[::-1])[:-1][::-1],1.]
            B=1-np.prod(c)
            assert -np.log(1-B)<=((p[-1]-p[0])@(b-a))/(4*K)+2e-12
            v=f[0].copy();t=0.
            cases=(np.ones(1),np.ones(4),np.array([1.,-.5,1.75]),np.zeros(1))
            CE=np.zeros((len(cases),2))
            for i in range(1,K):
                x=p[i];d=f[i+1]-c[i]*f[i]
                flux=np.diag(x)*.2+np.outer(x,x)*.8
                flow=.55*flux.min()
                for k in range(n):
                    l=(k+1)%n
                    flux[k,l]+=flow;flux[l,k]-=flow
                G=flux.T/np.outer(f[i],f[i])
                assert np.allclose(G@f[i],f[i]) and np.allclose(G.T@f[i],f[i])
                assert np.linalg.norm(G-G.T)>1e-9
                nonsym+=1
                L=G.T@G;D=np.eye(n)-L;u=G.T@d
                t+=weights[i]*(u@v)
                v=G@v
                # Independent stationary computation with kernel on functions.
                A=flux/x[:,None];R=flux.T/x[:,None]
                y=A@(d/f[i])
                series=[y]
                for _ in range(8):series.append(A@(R@series[-1]))
                m=np.array([(x*y)@z for z in series])
                for j,alpha in enumerate(cases):
                    phi=sum(z*np.linalg.matrix_power(L,k)@u for k,z in enumerate(alpha))
                    ii=np.arange(len(alpha));ij=ii[:,None]+ii
                    cost=alpha@(m[ij]-m[ij+1])@alpha
                    rem=m[0]-2*alpha@(m[ii]-m[ii+1])+alpha@(m[ij]-2*m[ij+1]+m[ij+2])@alpha
                    assert abs(cost-phi@D@phi)<1e-11 and abs(rem-np.linalg.norm(u-D@phi)**2)<1e-11
                    if j<2:assert abs(rem-m[2*len(alpha)])<1e-11
                    CE[j]+=np.array([weights[i]**2*cost,weights[i]*np.sqrt(max(0.,rem))])
            h=f[-1]@v
            assert abs(h-(1-B+t))<1e-11
            for C,E in CE:
                assert 1-h<=B+E+np.sqrt(max(0,C*(1-h*h)))+1e-10
                a=max(0,1-B-E)
                lower=max(0.,a-np.sqrt(max(0,C*(1+C-a*a))))/(1+C)
                assert lower<=h+1e-10
                rows+=1;paid+=int(lower>0)
    print(json.dumps(dict(ordered_kernels=nonsym,finite_rows=rows,positive_lower=paid,
          order_max=8,stationary_input=True,production_moments=False),indent=2))
if __name__=='__main__':main()
