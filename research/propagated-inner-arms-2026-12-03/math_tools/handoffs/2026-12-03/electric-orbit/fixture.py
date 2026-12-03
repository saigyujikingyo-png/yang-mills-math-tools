"""Independent complex-matrix Wilson action, coupled orbits, and angular quadrature."""
import numpy as np
from scipy.special import softmax
from orbit import adj,axes,dot,mul,take,unit,setup,transport,parts,reflect,evaluate
from coupled import flip,enumerate_orbit,support
import json


def mat(q):
    a,b,c,d=np.moveaxis(q,-1,0)
    return np.stack([a+1j*b,c+1j*d,-c+1j*d,a-1j*b],axis=-1).reshape(q.shape[:-1]+(2,2))


def action(q):
    u=mat(q)
    v=np.zeros(2)
    for i in range(4):
        for j in range(i+1,4):
            a=u[...,i,:,:]@take(u[...,j,:,:],i)
            b=u[...,j,:,:]@take(u[...,i,:,:],j)
            v[int(i!=0)]+=(a*b.conj()).real.sum()/2
    return v


def direct_word(q,t,loops):
    w=mat(q)
    result=0
    for coeff,s,i,j,n in loops:
        a=np.eye(2)
        x=np.array(s)
        for u,sgn in [(i,1)]+[(j,1)]*n+[(i,-1)]+[(j,-1)]*n:
            if sgn<0:x[u-1]-=1
            x%=len(q[0])
            b=w[(t,*x[::-1],u)]
            a=a@(b if sgn>0 else b.conj().T)
            if sgn>0:x[u-1]+=1
        result+=coeff*np.trace(a).real
    return result


def angular(path,mag,g,beta):
    n,t,ok=axes(path)
    m=len(path)//2
    u=np.arange(256)*2*np.pi/256
    logs=[]
    values=[]
    fields=[]
    for arm in (path,reflect(path,n)):
        x,y,z=parts(arm,n,t,ok)
        f=x[None]+np.cos(u)[:,None,None]*y[None]+np.sin(u)[:,None,None]*z[None]
        assert abs(dot(f,f)-1).max()<1e-11
        assert abs(dot(f[:,1:],f[:,:-1]).sum(axis=1)-dot(path[1:],path[:-1]).sum()).max()<1e-11
        logs.extend(beta*dot(f[:,1:-1],mag[1:-1]).sum(axis=1))
        values.extend(dot(g,f[:,m]))
        fields.append(f)
    x=np.asarray(values)
    w=softmax(logs)
    var=w@((x-w@x)**2)
    assert abs(var-evaluate(path,mag,g,beta)['combined'])<1e-11
    # Integration by parts on the circle. The signed electric term vanishes identically.
    y=fields[0]
    x0,y0,z0=parts(path,n,t,ok)
    vel=-np.sin(u)[:,None,None]*y0[None]+np.cos(u)[:,None,None]*z0[None]
    force=beta*dot(vel[:,1:-1],mag[1:-1]).sum(axis=1)
    assert abs(dot(vel[:,1:],y[:,:-1])+dot(y[:,1:],vel[:,:-1])).max()<1e-11
    a=dot(y[:,m]-x0[m],g)-force*dot(vel[:,m],g)
    p=softmax(logs[:256])
    assert abs(p@a)<2e-10
    assert abs(p@(a*x[:256]-dot(vel[:,m],g)**2))<2e-10


def transform(q,g):
    return np.stack([mul(mul(g,q[...,i,:]),adj(take(g,i))) for i in range(4)],axis=-2)


def report():
    rng=np.random.default_rng(30671293)
    q=unit(rng.normal(size=(16,4,4,4,4,4)))
    gauge=unit(rng.normal(size=q.shape[:-2]+(4,)))
    rot=transform(q,gauge)
    theta=2.299188
    tests=actions=0
    raw=setup(q)
    for m in (1,2,4,7):
        path,mag,g=transport(raw,m)
        a=evaluate(path,mag,g,theta)
        p,r,h=transport(setup(rot),m)
        b=evaluate(p,r,h,theta)
        for k in a:
            assert abs(a[k]-b[k]).max()<3e-10
        for t,j in [(0,2),(5,1),(15,9)]:
            angular(path[:,t,j],mag[:,t,j],g[t,j],theta)
            tests+=1
    # Jointly moved adjacent loop edges share plaquettes. Check the genuine total action.
    for m,t0,loops in ((4,0,[(1.,(0,0,0),1,3,1),(-1.,(0,0,0),1,2,1)]),
                         (5,14,[(.7,(3,3,3),3,1,2)])):
        edges=support(loops,4)
        ref=enumerate_orbit(q,t0,m,loops,theta)
        r=enumerate_orbit(rot,t0,m,loops,theta)
        for k in ('log_weights','values','mean','variance'):
            assert np.max(abs(ref[k]-r[k]))<2e-10
        initial=action(q)
        for j in (0,1,2,3,7,13,len(ref['masks'])-1):
            selected=[e for e,pick in zip(edges,ref['masks'][j]) if pick]
            y=flip(q,t0,m,selected)
            assert abs(flip(y,t0,m,selected)-q).max()<1.e-11
            assert abs(transform(y,gauge)-flip(rot,t0,m,selected)).max()<1.e-11
            cost=action(y)-initial
            assert abs(cost[0])<1.e-10 and abs(theta*cost[1]-ref['log_weights'][j])<1.e-10
            assert abs(direct_word(y,t0,loops)-ref['values'][j])<1.e-11
            other=enumerate_orbit(y,t0,m,loops,theta)
            assert abs(other['mean']-ref['mean'])<1.e-10
            assert abs(other['variance']-ref['variance'])<1.e-10
            actions+=1
        # The projected score is centered for the actual magnetic weights.
        probs=softmax(ref['log_weights'])
        assert abs(probs@(ref['values']-ref['mean']))<1.e-12
        assert abs(probs@(ref['values']*(ref['values']-ref['mean']))-ref['variance'])<1.e-12
    p=unit(rng.normal(size=(9,4)))
    for s in (-1,1):
        p[-1]=s*p[0]
        n,t,ok=axes(p)
        assert np.max(abs(reflect(reflect(p,n),n)-p))<1e-11
        angular(p,unit(rng.normal(size=(9,4))),p[3],theta)
    return dict(angular_cases=tests+2,angles_per_sector=256,full_action_checks=actions,
                complete_joint_groups=[128,64],boundaries=['wrap','coincident','antipodal'],
                tests=['electric','magnetic','gauge','involution','conditional mean',
                       'variance','angular Ward identity','mixed magnetic faces'])


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
