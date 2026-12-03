"""A single rational certificate for every integer j >= 3 in the retained moment relaxation."""
from fractions import Fraction as Q
import json
from pathlib import Path
from decimal import Decimal,localcontext

HERE=Path(__file__).resolve().parent
def fmt(x):
    with localcontext() as ctx:
        ctx.prec=17
        return str(Decimal(x.numerator)/Decimal(x.denominator))
def bracket(g,left,right):
    assert g(left)<0<g(right)
    for _ in range(96):
        t=(left+right)/2
        if g(t)>0:right=t
        else:left=t
    return left,right
def main():
    ref=json.loads((HERE.parent/'spatial-tail/validation.json').read_text())
    old=[[Q(x) for x in row] for row in ref['benchmark']['normalized_old_moments']]
    low,high=map(Q,ref['norm_bounds'])
    a=Q(ref['benchmark']['tangent']); b=Q(4,5); l=old[0][0]
    h=b*b/(2*a)*Q(next(v['paid_endpoint'] for v in ref['rows'] if v['name']=='quadratic_2'))
    assert h==b*b/(2*a)*Q('4.781939e-8')
    al=Q(15,16); rho=Q('.803728741')
    p=Q('.583473007')
    assert 1+2*rho**16<p*(1+2*rho**8)**2
    R0=(a*b)**2
    def H(t):return t**3-2*(a+b)*t**2+(a*a+4*a*b+b*b)*t-2*a*b*(a+b)
    def H1(t):return 3*t*t-4*(a+b)*t+a*a+4*a*b+b*b
    def D(t):return R0+l*H(t)
    def C(t):return t/(al-t)+t*l*H1(t)/D(t)
    L,U=Q('.02653'),Q('.02656')
    assert l<L<U<rho<al
    assert D(L)>0 and H(U)<0<H1(U) and 6*U<4*(a+b)
    assert h/low<R0 and rho+2*U<2*(a+b)
    assert 2*U/rho*al<al-rho and 3*U<2*al
    for k in (1,2):
        assert old[k][0]<l*L**k<l*U**k<old[k][1]
    derivative_bound=al/(al-U)**2 + l*H1(L)/D(L)-L*(l*H1(U)/D(U))**2
    assert derivative_bound<0
    mn=bracket(lambda t:high*D(t)-h,L,U)
    mx=bracket(lambda t:low*D(t)-h,L,U)
    assert 37<C(mx[1])<=C(mx[0])<38<C(mn[1])<=C(mn[0])<39
    assert mn[0]>Q('.026535215009')
    mid=bracket(lambda t:38-C(t),mn[1],mx[0])
    def entry(j):
        assert j>=3
        x,y=mx if j<=38 else mid if j==39 else mn
        nl,nr=h/D(y),h/D(x)
        # Strict rational enclosures even at an irrational optimizing node.
        lo=nl*l*x**(j-1)*(al-y)
        hi=nr*l*y**(j-1)*(al-x)
        assert lo>low*l*Q('.026535215009')**(j-1)*(al-Q('.026535215009'))
        if j==4:assert Q('2.4134137294e-8')<lo<hi<Q('2.4134137295e-8')
        return dict(j=j,n=fmt((nl+nr)/2),t=fmt((x+y)/2),target=fmt(lo),
                    gain_over_uniform=fmt(lo/(low*l*Q('.026535215009')**(j-1)*(al-Q('.026535215009')))),
                    rel_width=fmt((hi-lo)/lo))
    return dict(assumptions='support, W0, three normalized rectangles, scalar quadratic_2 only',
                first=[3,38],interior=39,last=40,derivative_max=fmt(derivative_bound),
                C_at_n_low=fmt(C(mx[1])),C_at_n_high=fmt(C(mn[0])),
                ratio_inf_all_j_ge_1=fmt(mn[0]),samples=[entry(j) for j in (3,4,8,16,38,39,40,100)])
if __name__=='__main__':print(json.dumps(main(),indent=2))
