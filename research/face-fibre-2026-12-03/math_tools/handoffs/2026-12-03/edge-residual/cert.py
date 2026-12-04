"""Simultaneous rational tests for the edge-residual card. Standard library only."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'momentum-rank'))
from pair import parse,psd

def constants(beta,colors=6):
    if beta<=0 or type(colors)!=int or not 1<=colors<=6:
        raise ValueError('positive beta and 1..6 colors required')
    k=2/(4+6*beta)
    D=3+12*beta
    return dict(k=k, cond=min(4,12/beta)/k, D=D, gram=4*k/(6*D),
                compatibility=1+3*min(4,12/beta)*D, L=colors*D/k)

def matrix(obj,n,rows=None,symmetric=False):
    x,r=([[parse(v) for v in row] for row in obj[name]] for name in ('center','radius'))
    if not x or len(x)!=len(r) or (rows is not None and len(x)!=rows) or any(len(row)!=n for row in x+r):
        raise ValueError('bad shape')
    if min(map(min,r))<0:raise ValueError('negative radius')
    if symmetric and any(v!=list(map(list,zip(*v))) for v in (x,r)):
        raise ValueError('nonsymmetric data')
    return x,r

def decide(m,u):
    n=len(m)
    # Lower/upper quadratic enclosures by absolute row sums.
    for s in (-1,1):
        v=[r[:] for r in m]
        for i in range(n):
            v[i][i]+=s*sum(u[i])
        w=psd(v)
        if w is None:
            return {'result':('pass' if s<0 else 'unresolved')}
        if s>0:
            value=sum(a*b*t for a,line in zip(w,v) for b,t in zip(w,line))
            if value>=0:raise ArithmeticError('witness')
            return dict(result='excluded',direction=list(map(str,w)),upper=str(value))

def certify(obj):
    eta,tau,beta=[parse(obj[k]) for k in ('eta','tau','beta')]
    if not 0<eta<=1 or tau<=0:raise ValueError('eta or tau')
    L=constants(beta,obj['colors'])['L']
    n=len(obj['A']['center'])
    A,a=matrix(obj['A'],n,n,True)
    C,c=matrix(obj['C'],n,n,True)
    R,r=matrix(obj['R'],n,n)
    B,b=matrix(obj['b'],n)
    if len(B)%4 or len(B)//4<obj['colors']:raise ValueError('require four rows per edge')
    def core(t):
        center=[[ (1+t)*(R[i][j]+R[j][i]-C[i][j])-(eta+t)*A[i][j]
                  for j in range(n)] for i in range(n)]
        radius=[[ (1+t)*(r[i][j]+r[j][i]+c[i][j])+(eta+t)*a[i][j]
                  for j in range(n)] for i in range(n)]
        return center,radius
    # The off-diagonal b block can be tall. For exact b use its Schur product.
    m,u=core(tau)
    q=(1+1/tau)*L
    for i in range(n):
        for j in range(n):
            m[i][j]-=q*sum(z[i]*z[j] for z in B)
            u[i][j]+=q*sum(abs(z[i])*e[j]+abs(z[j])*e[i]+e[i]*e[j] for z,e in zip(B,b))
    return dict(raw_time=decide(*core(0)),calibrated=decide(m,u),L=str(L))

def test():
    if not __debug__:raise ValueError('assertions required')
    def block(a,eps='0'):
        return {'center':a,'radius':[[eps]*len(x) for x in a]}
    I=[[1,0],[0,1]]
    low=[['1/2',0],[0,'1/2']]
    obj=dict(A=block(I),C=block(low),R=block(low),b=block([[0,0]]*4),
             colors=1,eta='1/4',tau='1/4',beta=2)
    def run(r):
        z=certify(obj)
        assert z['calibrated']['result']==r,z
        return z['raw_time']['result']
    assert run('pass')=='pass'
    obj['b']=block([[0,0]]*4,'1/10000')
    assert run('pass')=='pass'
    obj['b']=block([['1/64',0]]+[[0,0]]*3)
    assert run('excluded')=='pass'
    obj['b']=block([[0,0]]*4)
    obj['R']=block(low,'1/10')
    assert run('unresolved')=='unresolved'
    obj['R']=block([['1/2','3/20'],['3/20','1/2']])
    assert run('excluded')=='excluded'
    print('five interval decisions passed')
if __name__=='__main__':
    if sys.argv[1:]==['--test']:test()
    else: print(json.dumps(certify(json.loads(Path(sys.argv[1]).read_text())),indent=2))
