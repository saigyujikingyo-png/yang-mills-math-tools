"""Exact homogeneous tests for an adjacent transfer order and a physical Gram direction."""
import argparse
from fractions import Fraction as F
import json


def adjacent_margin(w, n, next_w, next_n, loss=F(0)):
    """Sign for N_next/W_next >= N/W - loss, in one vacuum and one time unit."""
    if min(w,next_w)<=0 or loss<0:
        raise ValueError("positive source moment weights and nonnegative loss required")
    return w*next_n-next_w*n+loss*w*next_w


def residual_balance(w0,w1,w2,n0,n1):
    """Source-moment determinant and the two exact remainder squares for one word."""
    r0=w0-w1-n0
    r1=w1-w2-n1
    variance=w0*w2-w1*w1
    if not (0<w1<=w0 and 0<=w2<=w1 and 0<=r1<=r0 and variance>=0):
        raise ValueError("incompatible exact moments or fixed-word residuals")
    relative_slack=w1*r0-w0*r1
    gap=adjacent_margin(w0,n0,w1,n1)
    assert gap==relative_slack-variance
    return {"row_increment":gap,"residual_weight_difference":relative_slack,
            "source_moment_determinant":variance,"E_k":r0,"E_next":r1}


def direction_margin(w,k,c,b,d):
    """Real frozen word. w=||g||², k=||J||², c=||B J||², b=<g,J>."""
    if not (w>0 and k>0 and 0<=c<=k and b*b<=w*k and 0<d<=1):
        raise ValueError("incompatible Gram data or requested positive margin")
    witness=b*b+w*c-(1+d)*w*k
    return {"row":witness,"delta":witness/(w*k)+d,
            "relative_lower_if_paid":d*d if witness>=0 else F(0)}


def intervals(fields):
    """Parse a flat list of ordered, exact two-endpoint intervals."""
    pairs=list(zip(fields[::2],fields[1::2]))
    if any(lo>hi for lo,hi in pairs):
        raise ValueError("interval endpoints out of order")
    return pairs


def adjacent_box(w,n,next_w,next_n,loss):
    """Sharp bottom on a rectangle; its coverage is supplied by the caller."""
    if min(w[0],next_w[0])<0 or loss<0:
        raise ValueError("supply nonnegative source weight intervals and loss")
    return min(u*next_n[0]-v*n[1]+loss*u*v for u in w for v in next_w)


def direction_box(w,k,c,b,d):
    """Conservative rank-one test on a joint rectangle with nonzero target and word."""
    if w[0]<=0 or k[0]<=0 or not 0<d<=1:
        raise ValueError("certify W,K positive and choose a positive margin <=1")
    low_square=F(0) if b[0]<=0<=b[1] else min(x*x for x in b)
    cost=c[0]-(1+d)*k[1]
    return low_square+min(x*cost for x in w)


def product_from_chains(first,second,*,same_chains):
    """Unbiased product for independent outer chains with common equilibrium means.

    In paired mode the two lists must refer to exactly the same ordered cohort.
    Otherwise the two entire cohorts must be independent. No confidence interval
    is inferred by this operation.
    """
    first=tuple(map(F,first))
    second=tuple(map(F,second))
    n,m=len(first),len(second)
    if not n or not m:
        raise ValueError("empty cohort")
    total=sum(first)*sum(second)
    if not same_chains:
        return total/(n*m)
    if n!=m or n<2:
        raise ValueError("paired estimator requires at least two matching chains")
    return (total-sum(x*y for x,y in zip(first,second)))/(n*(n-1))


def toy():
    eta=F(1,16)
    x,y=F(1,2),F(31,32)
    def w(j):
        return F(2,5)*x**j+F(3,5)*y**j
    # J=Tv. The full solution of the variational square has zero remainder.
    W3,W4,W5=w(3),w(4),w(5)
    n1,n2=W3-W4,W4-W5
    d1,d2=n1-eta*W3,n2-eta*W4
    assert d1>0>d2
    book=residual_balance(W3,W4,W5,n1,n2)
    assert book["E_k"]==book["E_next"]==0 and book["row_increment"]<0
    # With a nonzero residual, the signed term can offset some spectral spreading.
    r0,r1=F(1,50),F(1,100)   # r supported on an eigenvalue 1/2
    with_r=residual_balance(W3,W4,W5,n1-r0,n2-r1)
    assert with_r["residual_weight_difference"]>0
    # Multiplication by x on uniform [0,1], with no atom at the upper endpoint.
    def gapless(k):
        return F(1,k+3)*(F(1,k+4)-eta)
    gapless_examples={str(k):gapless(k) for k in (1,2,12,13)}
    assert gapless(1)>0 and gapless(2)>0 and gapless(12)==0 and gapless(13)<0
    # A one-dimensional projection in R² saturates the sharp angular inequality.
    good=direction_margin(F(1),F(1),F(12,13)**2,F(4,5),F(2,5))
    actual=F(33,65)**2
    assert 0<good["relative_lower_if_paid"]<=good["delta"]**2<=actual
    blind=direction_margin(F(1),F(1),F(4,5)**2,F(3,5),F(1,100))
    assert blind["delta"]==blind["relative_lower_if_paid"]==0
    exact=lambda x:(x,x)
    assert adjacent_box(exact(W3),exact(n1),exact(W4),exact(n2),F(0))==book["row_increment"]
    assert direction_box(exact(F(1)),exact(F(1)),exact(F(12,13)**2),exact(F(4,5)),F(2,5))==good["row"]
    assert direction_box(exact(F(1)),exact(F(1)),exact(F(1)),(F(-1,10),F(1,10)),F(1,10))<0
    prod=product_from_chains((1,2,4),(5,7,11),same_chains=True)
    assert prod==sum(F(x*y,6) for i,x in enumerate((1,2,4)) for j,y in enumerate((5,7,11)) if i!=j)
    assert product_from_chains((1,2),(4,6,8),same_chains=False)==9
    return {"gapped_two_atoms_perfect_word":{"transfer_top":y,"D1":d1,"D2":d2,
                "W3":W3,"W4":W4,"balance":book},"nonzero_remainder":with_r,
            "gapless_uniform_perfect_word":gapless_examples,
            "physical_direction":{"paid_example":good,"actual_q":actual,"blind_example":blind},
            "distinct_chain_product_example":prod}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest="mode",required=True)
    commands.add_parser("controls")
    a=commands.add_parser("adjacent",help="W_k+2, N_k, W_k+3, N_k+1, allowed loss")
    a.add_argument("data",nargs=5,type=F,metavar="rational")
    b=commands.add_parser("direction",help="||g||², ||J||², ||B J||², <g,J>, desired delta")
    b.add_argument("data",nargs=5,type=F,metavar="rational")
    for name in ("adjacent-box","direction-box"):
        cmd=commands.add_parser(name,help="four ordered lower/upper pairs, then loss or desired margin")
        cmd.add_argument("data",nargs=9,type=F,metavar="rational")
    args=parser.parse_args()
    if args.mode=="controls":
        result=toy()
    elif args.mode.endswith("-box"):
        evaluate=adjacent_box if args.mode=="adjacent-box" else direction_box
        result={"rectangle_lower":evaluate(*intervals(args.data[:-1]),args.data[-1])}
    elif args.mode=="direction":
        result=direction_margin(*args.data)
    else:
        result={"cross_product_row":adjacent_margin(*args.data)}
    print(json.dumps(result,indent=2,default=str))
