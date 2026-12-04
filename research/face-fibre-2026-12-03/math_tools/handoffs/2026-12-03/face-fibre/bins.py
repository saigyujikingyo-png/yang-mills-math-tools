"""Price genuinely disjoint, centrally measurable bins for the same path score."""
import json,sys
from bounds import Q,add,gap,isum,sc,sq,sub,times
def cell(spec):
    if len(spec)!=2 or any(type(v) not in (str,int) for v in spec):raise ValueError('use two rational endpoints')
    a,b=map(Q,spec)
    if a>b:raise ValueError('reversed interval')
    return a,b
def use(spec):
    A=[[cell(v) for v in row] for row in spec['A']]
    if len(A)!=2 or any(len(row)!=2 for row in A) or A[0][1]!=A[1][0]:raise ValueError('two targets with symmetric joint denominator required')
    if min(A[0][0][1],A[1][1][1])<0 or A[0][0][1]+A[1][1][1]<=0 or gap(A[0][1])**2>A[0][0][1]*A[1][1][1]:
        raise ValueError('incompatible or wholly zero denominator')
    rows=[]
    for group in spec['bins']:
        k=group['cost_upper']
        if type(k) not in (str,int) or Q(k)<0:raise ValueError('negative or inexact cost upper')
        b=[cell(v) for v in group['response']]
        if len(b)!=2:raise ValueError('two responses are required')
        if Q(k)==0:
            if any(not lo<=0<=hi for lo,hi in b):raise ValueError('nonzero response at zero cost')
            continue
        rows.append((b,1/Q(k)))
    H=[[isum(sc(sq(r[i]) if i==j else times(r[i],r[j]),w) for r,w in rows)
        for j in range(2)] for i in range(2)]
    def pays(q):
        M=[[sub(H[i][j],sc(A[i][j],q)) for j in range(2)] for i in range(2)]
        a=M[0][0][0];b=M[1][1][0]
        return a>=0 and b>=0 and a*b>=sq(M[0][1])[1]
    scale=10**12
    lo,hi=0,scale+1
    while hi-lo>1:
        mid=(lo+hi)//2
        if pays(Q(mid,scale)):lo=mid
        else:hi=mid
    return {'min':str(Q(lo,scale))}
def fixture():
    zero=[0,0];one=[1,1]
    A=[[one,zero],[zero,one]]
    shape={'A':A,'bins':[{'response':[['1/2','1/2'],[s,s]],'cost_upper':'1/2'} for s in ('-1/2','1/2')]}
    full=use(shape)
    assert full['min']=='1'
    assert use({'A':A,'bins':[{'response':[one,zero],'cost_upper':1}]})['min']=='0'
    return dict(merged_min=0,split_exact_min=1,split_certified_min=full['min'])
if __name__=='__main__':
    print(json.dumps(use(json.load(sys.stdin)) if sys.argv[1:]==['row'] else fixture(),sort_keys=True,indent=2))
