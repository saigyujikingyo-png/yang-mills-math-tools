"""Integrated two-bridge covariance checks, including four-dimensional transverse free modes."""

import json
from pathlib import Path

import numpy as np


def finite_transfer():
    t=np.array([[3.,.82,.42],[.82,1.8,.51],[.42,.51,1.33]])
    cap=np.array([.7,1.83,.35])
    m=6
    power=lambda n:np.linalg.matrix_power(t,n)
    q=(cap@power(2*m-1)@cap)/((cap@power(m-1)@cap)*np.trace(power(m)))
    j_old,info_old=0,np.inf
    report=[]
    for h in range(1,m):
        l=(m-1-h)//2;r=m-1-h-l
        k=power(h)
        dlogs=[];nlogs=[];jd=zd=zn=0.
        for x,y,u,v in np.ndindex((3,)*4):
            common=power(m-h)[x,y]*(power(l)@cap)[u]*(power(r)@cap)[v]
            d=common*k[y,x]*k[u,v];n=common*k[y,v]*k[u,x]
            omega=np.log(d/n)
            dlogs.append(d*omega);nlogs.append(n*omega)
            zd+=d;zn+=n;jd+=d*n/(d+n)
        upper=sum(dlogs)/zd;lower=sum(nlogs)/zn;j=jd/zd
        assert abs(q-zn/zd)<1e-13 and lower<=-np.log(q)+1e-13<=upper+2e-13
        assert upper<=info_old+1e-13 and j>=j_old-1e-13 and j<=q/(1+q)+1e-13
        j_old,info_old=j,upper
        report.append([h,j,lower,upper])
    return {'q':float(q),'h_switch_N_mean_D_mean':report}


def one_mode(m,h,frequency):
    """Return D mean log cross ratio, minus log q, minus log p for a real mode."""
    left=(m-1-h)//2
    r=lambda n:np.exp(-n*frequency)
    period=r(m)
    circular=(r(h)+r(m-h))/(1-period)
    free=(r(h)+r(2*m-h)+r(2*left+h+1)+r(2*m-2*left-h-1))/(1-period**2)
    omega=r(h)/(1-r(2*h))*(circular+free)
    neg_q=-np.log1p(-period)+.5*np.log1p(period**2)
    neg_p=np.log1p(period)-np.log1p(-period)
    return omega,neg_q,neg_p


def gaussian_check():
    for m in (6,8):
        for mass2 in (.11,.55,2.,8.):
            freq=np.arccosh(1+mass2/2)
            def precision(n,closed):
                matrix=mass2*np.eye(n)
                for i in range(n if closed else n-1):
                    edge=np.zeros(n);edge[i]=1;edge[(i+1)%n]=-1
                    matrix+=np.outer(edge,edge)
                return matrix
            d=np.linalg.inv(precision(m,True));a=np.linalg.inv(precision(m,False))
            logdet=lambda p:np.linalg.slogdet(p)[1]
            neg_q=.5*(logdet(precision(2*m,False))-logdet(precision(m,True))-logdet(precision(m,False)))
            neg_p=.5*logdet(precision(2*m,True))-logdet(precision(m,True))
            for h in range(1,m):
                l=(m-1-h)//2
                block=precision(h+1,False);block[0,0]-=mass2/2;block[-1,-1]-=mass2/2
                ends=[0,h];inside=np.arange(1,h)
                schur=block[np.ix_(ends,ends)]
                if len(inside):
                    coupling=block[np.ix_(ends,inside)]
                    schur=schur-coupling@np.linalg.solve(block[np.ix_(inside,inside)],coupling.T)
                interp=-schur[0,1]*(d[0,h]+a[l,l+h])
                analytic=one_mode(m,h,freq)
                assert np.max(np.abs(np.array([interp,neg_q,neg_p])-analytic))<6e-14


def spectrum(m,physical_mass):
    L=2*m
    spatial=(2*np.sin(np.arange(L)*np.pi/L))**2
    values=spatial[:,None,None]+spatial[None,:,None]+spatial[None,None,:]+(physical_mass/m)**2
    # Remove the spatially uniform mode for every mass, so the two tests count identical modes.
    return (2*np.arcsinh(np.sqrt(values.ravel()[1:])/2))


def summary():
    results={}
    for m in (6,12,24,48):
        for mass in (0.,8.,10.):
            freq=spectrum(m,mass)
            group={}
            for h in sorted(set([m//3,m//2,2*m//3,5*m//6,m-1])):
                entropies=[float(6*v.sum()) for v in one_mode(m,h,freq)]
                omega,neg_q,neg_p=entropies
                assert 2*omega>=2*neg_q-1e-12 and 2*neg_q>=neg_p-1e-12
                group[h]={'mean_omega':omega,'neg_log_q':neg_q,'neg_log_p':neg_p,
                          'Jensen_p_lower':float(np.exp(-2*omega)),'p':float(np.exp(-neg_p))}
            results[f'm{m}_mass{mass:g}']=group
    return results


if __name__=='__main__':
    gaussian_check()
    finite=finite_transfer()
    results=summary()
    output=Path(__file__).with_name('mixed_paired_internal_bridges_data')/'kernel_checks.json'
    output.write_text(json.dumps({'finite_transfer':finite,'transverse_free_modes':results},indent=2)+'\n')
    for key,group in results.items():
        print(key,'full p',next(iter(group.values()))['p'],'p lower by h',
              [(h,round(v['Jensen_p_lower'],7)) for h,v in group.items()])
