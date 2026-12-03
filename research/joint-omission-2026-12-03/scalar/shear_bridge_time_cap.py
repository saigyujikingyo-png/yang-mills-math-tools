"""Exact reach of all interior time translates of a nearest-neighbour score dictionary."""
import argparse
from fractions import Fraction as Q
import json


def envelope(m,alpha):
    """tanh(m atanh(alpha)), including both endpoints and rational arithmetic."""
    if m<1 or not 0<=alpha<=1:
        raise ValueError("positive whole half-width and fraction in [0,1] required")
    a,b=(1+alpha)**m,(1-alpha)**m
    return (a-b)/(a+b)


def threshold(m,kappa,bits=56):
    """A dyadic enclosure of the minimum single-layer coverage for a desired certificate."""
    if not 0<=kappa<=1 or m<1:
        raise ValueError("target in [0,1] and m positive required")
    if kappa in (0,1):return [kappa,kappa]
    lo,hi=Q(0),Q(1)
    for _ in range(bits):
        mid=(lo+hi)/2
        if envelope(m,mid)<kappa:lo=mid
        else:hi=mid
    assert envelope(m,lo)<=kappa<=envelope(m,hi)
    return [lo,hi]


def diagonal(m,lam):
    """Schur elimination of the two length m-1 arms in the whitened time Gram."""
    if not (m>=1 and abs(lam)<=Q(1,2)):
        raise ValueError("nearest-lag correlation outside the stationary range")
    if m==1:return Q(1)
    end=Q(1)
    for _ in range(m-2):end=1-lam*lam/end
    return 1/(1-2*lam*lam/end)


def triangle(m,lam):
    """Optimized even/odd triangular profile for a single whitened eigenmode."""
    if m<1 or abs(lam)>Q(1,2):
        raise ValueError("incompatible stationary temporal data")
    return m/(1+Q(m*m-1,3)*(1-4*lam*lam))


def triangle_row(m,even,odd,goal=Q(0)):
    """Affine 16-column r1 witness; the last entry multiplies the true r1 norm."""
    if m<1 or len(even)!=3 or len(odd)!=3 or not 0<=goal<=1:
        raise ValueError("positive half-width, three coordinates per leg and target in [0,1] required")
    e,o=Q(m*m+2,3*m),Q(m*m-1,3*m)
    w=[2*x for x in even]
    for near in (False,True):
        for i in range(3):
            for j in range(i,3):
                if near:
                    a=even[i]*odd[j]+(even[j]*odd[i] if i!=j else 0)
                    w.append(-4*o*a)
                else:
                    a=e*even[i]*even[j]+o*odd[i]*odd[j]
                    w.append(-a*(1 if i==j else 2))
    return w+[-goal]


def dyadic(m):
    if m<1:raise ValueError("positive bridge half-width required")
    return [2**k for k in range(m.bit_length())]


def dyadic_row(m,weights,goal):
    """One conservative row combining all the overlapping triangular subfamilies."""
    scales=dyadic(m)
    if len(weights)!=6*len(scales) or not 0<=goal<=1:
        raise ValueError("supply six coefficients for each dyadic half-width and a valid target")
    row=[Q(0)]*16
    for i,L in enumerate(scales):
        x=weights[6*i:6*i+6]
        local=triangle_row(L,x[:3],x[3:])
        row=[a+Q(3,32)*b for a,b in zip(row,local)]
    row[-1]=-goal
    return row


def direction(m,W,G0,G1,b):
    if W<=0 or G0<=0 or abs(2*G1)>G0 or b*b>W*G0:
        raise ValueError("incompatible norm, score moments or response")
    lam=G1/G0
    a=b*b/(W*G0)
    if a*a>1-4*lam*lam:
        raise ValueError("the stationary translate family is incompatible with this response")
    return {"one_slice":a,"best_temporal_lower":a*diagonal(m,lam),
            "triangular_lower":a*triangle(m,lam),
            "upper_using_only_one_slice":envelope(m,a)}


def binary_bridge(pi,p,m):
    """True bridge for a reversible binary chain with transition p I+(1-p) Pi."""
    if not (0<pi<1 and 0<=p<1 and m>=1):
        raise ValueError("nondegenerate stationary binary chain required")
    s=p**m
    def prob(x,y):
        return (1-s)*(pi if y else 1-pi)+s*(x==y)
    total=Q(0)
    for i in (0,1):
        for j in (0,1):
            a=pi*prob(1,i)*prob(1,j)
            b=(1-pi)*prob(0,i)*prob(0,j)
            total+=a*b/(a+b)
    return total/(pi*(1-pi))


def controls():
    n=0
    for m in range(1,17):
        assert diagonal(m,Q(1,2))==diagonal(m,Q(-1,2))==m
        for i in range(16):
            p=Q(i,16)
            lam=-p/(1+p*p)
            delta=(1-p*p)/(1+p*p)
            norm=diagonal(m,lam)
            true=binary_bridge(Q(1,2),p,m)
            assert norm==diagonal(m,-lam) and norm*delta==envelope(m,delta)==true
            tri=triangle(m,lam)
            assert tri<=norm and norm*norm<=m*tri
            dyad=sum(triangle(k,lam) for k in dyadic(m))
            assert Q(3,32)*dyad<=norm<=Q(8,3)*dyad
            if m==4:
                assert norm==(1-2*lam**2)/(1-4*lam**2+2*lam**4)
                assert 3*tri>=2*norm
            n+=1
        # Check the two-profile compiler against explicit time sums, including
        # every mixed Gram cost and both temporal signs.
        even=[Q(1,5),Q(-1,7),Q(1,2)]
        odd=[Q(1,4),Q(1,3),Q(-1,6)]
        ts={s:[Q(m-abs(s),m)*x for x in (even if s%2==0 else odd)] for s in range(1-m,m)}
        gram={(i,j):idx for idx,(i,j) in enumerate((i,j) for i in range(3) for j in range(i,3))}
        w=[2*x for x in even]+[Q(0)]*13
        for s,t in ts.items():
            for k in (s-1,s,s+1):
                if k not in ts:continue
                for i in range(3):
                    for j in range(3):
                        w[3+6*abs(k-s)+gram[min(i,j),max(i,j)]]-=t[i]*ts[k][j]
        assert w==triangle_row(m,even,odd)
        assert dyadic_row(m,(even+odd)*len(dyadic(m)),Q(1,4))[-1]==-Q(1,4)
    mixes=0
    for m in (1,2,4,8,16):
        for j in range(1,10):
            d1,d2=Q(j,10),Q(10-j,10)
            for a,b in ((Q(1,4),Q(1,2)),(Q(1,3),Q(2,3)),(Q(3,5),Q(0))):
                alpha=a*d1+b*d2
                power=a*envelope(m,d1)+b*envelope(m,d2)
                assert alpha<=power<=envelope(m,alpha)<=m*alpha
                mixes+=1
    # Even the largest full one-slice dictionary need not exhaust a two-slice bridge.
    first=binary_bridge(Q(1,4),Q(1,2),1)
    later=binary_bridge(Q(1,4),Q(1,2),2)
    cap=envelope(2,first)
    assert later>cap
    cut=threshold(4,Q(1,4))
    return {"sharp_binary_controls":n,"mixtures":mixes,
            "all_signed_triangular_coefficients_at_widths":16,
            "four_step_quarter_threshold":cut,
            "four_step_quarter_decimal":float(sum(cut)/2),
            "full_bridge_outside_score_cap":{"pi":Q(1,4),"p":Q(1,2),"V1":first,
                "time_translate_upper":cap,"true_V2":later,"excess":later-cap}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    ops=parser.add_subparsers(dest="mode",required=True)
    ops.add_parser("controls")
    for name in ("cap","threshold","diagonal"):
        sub=ops.add_parser(name)
        sub.add_argument("m",type=int)
        sub.add_argument("x",type=Q)
    triangle_cli=ops.add_parser("triangle",help="three even and three odd coefficients, then optional target")
    triangle_cli.add_argument("m",type=int)
    triangle_cli.add_argument("weights",type=Q,nargs=6)
    triangle_cli.add_argument("--target",type=Q,default=Q(0))
    multiscale=ops.add_parser("dyadic",help="six coefficients per half-width, in increasing dyadic order")
    multiscale.add_argument("m",type=int)
    multiscale.add_argument("weights",type=Q,nargs="+")
    multiscale.add_argument("--target",type=Q,default=Q(0))
    scalar=ops.add_parser("direction",help="half-width, W, G0, G1 and response")
    scalar.add_argument("m",type=int)
    scalar.add_argument("moments",nargs=4,type=Q)
    args=parser.parse_args()
    if args.mode=="controls":answer=controls()
    elif args.mode=="direction":answer=direction(args.m,*args.moments)
    elif args.mode=="triangle":
        answer={"coefficients":triangle_row(args.m,args.weights[:3],args.weights[3:],args.target)}
    elif args.mode=="dyadic":
        answer={"scales":dyadic(args.m),"coefficients":dyadic_row(args.m,args.weights,args.target)}
    else:answer={"value":{"cap":envelope,"threshold":threshold,"diagonal":diagonal}[args.mode](args.m,args.x)}
    print(json.dumps(answer,indent=2,default=str))
