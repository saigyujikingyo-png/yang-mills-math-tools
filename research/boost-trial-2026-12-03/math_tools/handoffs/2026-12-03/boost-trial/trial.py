"""One spatial translate, one time comparison. All rows use one reflected norm."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
import json,sys
from rational import tr,matrix,add,sc,mul,sq,block,psd,project


def read(data):
    t,h,n,k=[Q(data[key]) for key in ('T','h','D','Dh')]
    if min(t,h,n,k)<=0 or k>n:
        raise ValueError('need positive times and 0 < Dh <= D')
    a=list(map(Q,data['a']))
    J=tr([list(map(Q,data['J']))])
    C=matrix(data['C'])
    if not(len(C)==len(C[0])==len(a)==len(J) and psd(block(C,J,[[n]]))):
        raise ValueError('invalid joint Gram')
    response=mul([a],J)[0][0]
    fee=sq(C,a)
    score=2*response-fee
    b=4*h/11
    excess=4*max(b-1,Q(0))**2-2*h-h*h/t
    time=n/16-k
    signed=score-n/8
    return dict(D=n,source_shift_over_root_T=b,score=score,fee=fee,
                time_margin=time,signed_margin=signed,ratio=score/n,
                optimal_ratio=project(C,J)[0][0]/n,
                physical_GE_exclusion=excess>=0 and time>=0,
                raw_pair_pass=time>=0 and signed>=0,
                conflict_in_physical_limit=excess>=0 and score>k,
                infinite_sequence_verified=False)


def audit():
    # Full joint near/far features and independent completions.
    count=0
    for r,f in product(range(1,6),range(1,5)):
        exact=est=cost=raw=truth=D=0
        for x,y,z in product((-1,1),repeat=3):
            w=Q(8+x*y+y*z+x*z,64)
            F=Q(x+2*z+r*x*y,8)
            G=Q(2*x-y+f*x*y,11)
            D+=w*F**2
            truth+=w*(2*F*G-G**2-F**2/8)
            for a,b,c,d in product((-1,1),repeat=4):
                pos=F+Q(a*(x+z),4)
                neg=F+Q(b*(x+z),4)
                B=G+Q(c*(r+x*y),6)
                Bp=G+Q(d*(r+x*y),6)
                raw+=w*pos*neg/16
                est+=w*((B+Bp)*(pos+neg)/2-B*Bp-pos*neg/8)/16
        assert D==raw and est==truth
        count+=1
    assert Q(8,7)**18<16
    assert 4*(Q(4,11)-Q(7,64))**2>Q(15,64)
    assert 4*(Q(4,11)-Q(1,12))**2>Q(1,6)+Q(1,64)
    # log(16) = 8 * atanh(1/3).
    z=Q(1,3)
    y=8*sum(z**(2*k+1)/(2*k+1) for k in range(5))
    upper=y+8*z**11/(11*(1-z*z))
    assert Q(11,4)<y<upper<Q(14,5)
    # Phi(-sqrt(2)) < 1/(2e sqrt(pi)) < 1/8 by the Gaussian tail bound.
    assert 4**2<Q(8,3)**2*3
    assert Q(1,2)-(8*upper/11-2)/2>Q(48,100)
    example=read(dict(T=64,h=3,D=1,Dh='1/20',a=[1,1],J=['7/20','1/5'],
                 C=[['3/10','1/10'],['1/10','1/5']]))
    assert example['ratio']==Q(2,5) and example['raw_pair_pass']
    assert not example['conflict_in_physical_limit']
    null=read(dict(T=64,h=3,D=1,Dh='1/20',a=[1,0],J=['1/3','1/3'],C=[[1,1],[1,1]]))
    assert null['optimal_ratio']==Q(1,9)
    try:
        read(dict(T=64,h=3,D=1,Dh='1/20',a=[1,0],J=['1/3','1/4'],C=[[1,1],[1,1]]))
    except ValueError:
        pass
    else:
        raise AssertionError('singular cost with nonzero response')
    return dict(joint_models=count,massless_cut=64,example=example,rank_one=null)


if __name__=='__main__':
    a=read(json.load(sys.stdin)) if sys.argv[1:]==['row'] else audit()
    print(json.dumps(a,sort_keys=True,default=str,indent=2))
