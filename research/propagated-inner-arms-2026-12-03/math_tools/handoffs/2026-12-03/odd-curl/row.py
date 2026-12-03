"""Rational coefficients on the SAME physical curl. h is the unit of translation."""
import argparse,json
from fractions import Fraction as Q
from audit import row, coeff

def rows(n):
    if n<1:raise ValueError('n must be positive')
    w=row(n)
    # Sorted offsets include both signs. A witness row must be nonnegative.
    A={(n,2*k):w[abs(k)] for k in range(-n,n+1)}
    def compile_line(sign,key,ref):
        out={k:sign*v for k,v in A.items()}
        out[key]=out.get(key,0)+ref
        return [[*k,str(v)] for k,v in sorted(out.items()) if v]
    return dict(units='h',columns=['time','axis3','coefficient'],sign='>=0',
                absolute=compile_line(-1,(1,0),Q(1,5**n)),ratio=compile_line(1,(n,0),-Q(1,4**n)),
                error_per_K=str(Q(2,sum(coeff(n)))),A_l1=str(sum(map(abs,A.values()))))
def evaluate(r,data):
    # One interval per actual joint input. The box bound is safe for simultaneous endpoints.
    a={}
    for t,k,L,U in data:
        if (t,k) in a or Q(L)>Q(U):raise ValueError('duplicate or reversed input')
        a[t,k]=(Q(L),Q(U))
    out={}
    for key in ('absolute','ratio'):
        lo=hi=0
        for t,k,v in r[key]:
            L,U=a[t,k];c=Q(v)
            lo+=min(c*L,c*U);hi+=max(c*L,c*U)
        out[key]=[str(lo),str(hi)]
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('n',type=int)
    p.add_argument('--intervals',help='JSON rows [t,k,lo,hi] in h units; endpoints are rational strings or integers')
    args=p.parse_args()
    d=rows(args.n)
    if args.intervals:
        with open(args.intervals) as f: d['joint_box']=evaluate(d,json.load(f))
    print(json.dumps(d,indent=2))
