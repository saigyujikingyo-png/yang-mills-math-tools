"""Old finite-box diagnostics. No fit, no new draws, no joint confidence claim."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from math import comb, prod, sqrt, fsum
from itertools import product
import argparse
import struct
import json
from spectrum import require, root, log_hi, outward, coarse

BASE=Path(__file__).resolve().parent
DIGEST="9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
A51="ebc9047780c5cc48d4283e76ff6777567641b8966e3e842d8d5b630d2570d87a"
L=(6,12,12,12)
STEP=(4*12**3,4,4*12,4*12**2)


def mul(q,r):
    a,b,c,d=q
    e,f,g,h=r
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def matrix(q):
    a,b,c,d=q
    return (complex(a,b),complex(c,d),complex(-c,d),complex(a,-b))


def mm(x,y):
    a,b,c,d=x
    f,g,h,j=y
    return a*f+b*h,a*g+b*j,c*f+d*h,c*g+d*j


def raw_signs(folder):
    total=sha256()
    frames=[]
    delta=1.0
    for c,d in product(range(8),(16,48)):
        filename=folder/f"chain{c}_draw{d}.f32"
        raw=filename.read_bytes()
        total.update(raw)
        require(len(raw)==prod(L)*4*16,"wrong shape")
        u=[]
        for q in struct.iter_unpack("<4f",raw):
            norm=sqrt(fsum(z*z for z in q))
            require(abs(norm-1)<2e-6,"link norm")
            u.append(tuple(z/norm for z in q))
        sums={(a,b,j):[] for a in range(4) for b in range(4) if a!=b for j in range(L[a])}
        for b in range(4):
            for coords in product(*(range(L[m] if m!=b else 1) for m in range(4))):
                start=b+sum(i*j for i,j in zip(coords,STEP))
                q=(1.,0.,0.,0.)
                mat=matrix(q)
                for z in range(L[b]):
                    e=u[start+z*STEP[b]]
                    q=mul(q,e)
                    mat=mm(mat,matrix(e))
                tr=(mat[0]+mat[3]).real/2
                require(abs(tr-q[0])<2e-14,"loop implementations disagree")
                for a in range(4):
                    if a!=b:
                        sums[a,b,coords[a]].append(tr)
        val={k:fsum(z)/len(z) for k,z in sums.items()}
        delta=min(delta,min(abs(t) for t in val.values()))
        orient=[]
        for a in range(4):
            axes=[b for b in range(4) if b!=a]
            labels=[sum(int(val[a,b,j]<0)<<i for i,b in enumerate(axes)) for j in range(L[a])]
            orient.append(labels)
        frames.append(dict(chain=c,draw=d,sha=sha256(raw).hexdigest(),labels=orient))
    require(total.hexdigest()==DIGEST and delta>1e-10,"raw input mismatch or near-zero sign")
    return dict(sha=total.hexdigest(),min_absolute_mean_floor_1e10=int(delta*10**10),frames=frames)


def upper(hist):
    # Convolution on Z2^3. Sum of square roots is the Perron singular value times sqrt(8).
    y=sum(root(z) for z in hist)
    return min(Q(1),y*y/len(hist))


def fourier_check(p):
    vals=[sum((-1)**((i&j).bit_count())*v for j,v in enumerate(p))
          for i in range(len(p))]
    require(vals[0]==1,"zero character")
    radius=max(0,-min(vals[1:]))
    return dict(coefficients=vals, min_uniform_radius=radius,
                uniform_law_inside_at_minimum=max(map(abs,vals[1:]))<=radius)


def axis_table(allframes,skip=-1):
    ts=[0]*4
    xs=[0]*6
    for row in allframes:
        if row["chain"]==skip:
            continue
        for a,l in enumerate(row["labels"]):
            m=L[a]//2
            require(len(l)==2*m,"number of slice labels")
            for i in range(m):
                x=l[i]^l[i+m]
                if a:
                    xs[3*(x&1)+(x>>1).bit_count()]+=1
                else:
                    ts[x.bit_count()]+=1
    pt=[Q(ts[j.bit_count()],sum(ts)*comb(3,j.bit_count())) for j in range(8)]
    px=[Q(xs[3*(j&1)+(j>>1).bit_count()],sum(xs)*comb(2,(j>>1).bit_count())) for j in range(8)]
    require(sum(pt)==sum(px)==1,"normalization")
    tbit=[Q(sum(xs[:3]),sum(xs)),Q(sum(xs[3:]),sum(xs))]
    # In the true law, independent noise on each end increases the spectral upper bound.
    require(upper(px)<=upper(tbit)+Q(1,10**31),"single-bit direction")
    return {"short_hist":ts,"long_hist":xs,"short_top_coarse":upper(pt),
            "short_fourier":fourier_check(pt),"long_fourier":fourier_check(px),
            "long_top_coarse":upper(px),"long_timebit":upper(tbit),
            "long_timebit_corr":tbit[0]-tbit[1]}


def report():
    raw=(BASE/'data51.json').read_bytes()
    require(sha256(raw).hexdigest()==A51,"upstream table changed")
    old=json.loads(raw)
    vals=[((r[2]+r[3])/2+r[4]+r[5])/2 for r in old["roots"]]
    require(len(vals)==24 and all(0<=r[1]<=3457 for r in old["roots"]),"old roots")
    mean=fsum(vals)/24
    sd=sqrt(fsum((x-mean)**2 for x in vals)/(24*23))
    budget=3457*(mean+1.713871527747*sd)
    require(abs(budget-.568582712)<1e-8,"reference budget")
    g=Q(43141728,100000000)
    require(float(g)<=1-budget,"rounding")
    f=json.loads((BASE/'signs64.json').read_text())
    require(f['sha']==DIGEST,"provenance")
    frames=f['frames']
    require(len(frames)==16,"wrong frame count")
    a=axis_table(frames)
    for axis,radius in (("short_fourier",Q(1,6)),("long_fourier",Q(1,16))):
        require(a[axis]["min_uniform_radius"]==radius and
                a[axis]["uniform_law_inside_at_minimum"],"positivity diagnostic")
    leave=[axis_table(frames,i) for i in range(8)]
    U=a["long_top_coarse"]
    require(g<U,"plug-in sign")
    # These diagnostics are not a confidence interval.
    a.update(whole_chain_range=[min(z["long_top_coarse"] for z in leave),
                               max(z["long_top_coarse"] for z in leave)],
             old24_3457_SE_model=round(budget,10),
             short_trial_proxy=g, no_long_tag=log_hi(1/g),
             with_long_tag=log_hi(U/g), label_log_saved_proxy=log_hi(1/U))
    h=[sum(row[i] for row in old["chains"][0]) for i in range(4)]
    require(h==[2856,2568,664,56] and sum(old["equal"])==578,"legacy histograms")
    cap=Q(h[0]**2*16*192,sum(h)**2*8*sum(old["equal"]))
    require(cap==Q(147,1024),"cap")
    b={"short_Hamming":h,"double_same":578,"purity_proxy_upper":cap,
       "gate_min_within_loss_if_cap_valid":{str(k):max(Q(0),1-k*cap) for k in (1,2,4,8)}}
    return outward(dict(four_d_12_6=a, four_d_6_4=b))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,help="Directory of the 16 original f32 fields")
    p.add_argument("--dump-signs",action="store_true",help="Print computed small table only")
    args=p.parse_args()
    if args.raw:
        tab=raw_signs(args.raw)
        if args.dump_signs:
            print(json.dumps(tab,indent=2,sort_keys=True))
            raise SystemExit()
        require(tab==json.loads((BASE/'signs64.json').read_text()),"signs differ")
    require(not args.dump_signs,"--dump-signs requires --raw")
    print(json.dumps(report(),indent=2,sort_keys=True))
