"""Check raw doubled-circle switching diagnostics. Optional bitwise rebuild with g++."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import argparse, gzip, json, math, os, statistics, subprocess, tempfile
from pathlib import Path
from floors import ROOT,HERE

def names():
    for L in (3,6):
        for c in range(6):yield 'single',L,c
        for c in range(4):yield 'ladder',L,c
def group(l,c):return l==6 and c>=2
def key(t,l,c):return f'{t}.{l}.{c}'
def rebuild(jobs):
    with tempfile.TemporaryDirectory() as s:
        for t,src in [('single','seam_pilot'),('ladder','seam_temper')]:
            subprocess.run(['g++','-std=c++17','-O2','-ffp-contract=off','-fno-fast-math',str(HERE/(src+'.cpp')),'-o',s+'/'+t],check=True)
        def run(spec):
            t,l,c=spec
            opts=['grouped'] if t=='ladder' and group(l,c) else []
            return key(t,l,c),subprocess.check_output([s+'/'+t,str(l),str(c),*opts])
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            return dict(pool.map(run,names()))
def raw():
    table=json.loads(gzip.decompress((HERE/'switch.json.gz').read_bytes()))
    return {k:v.encode() for k,v in table.items()}

def one(w,L,c):
    a=[row.split() for row in w.decode().splitlines()]
    assert len(a)==128
    switches=0
    for i,r in enumerate(a):
        assert len(r)==9 and int(r[0])==128+i and -1<=float(r[8])<=1
        if i:assert r[1]==a[i-1][2]
        switches+=int(r[1])//8!=int(r[2])//8
    return dict(n=len(a),switches=switches,initial_q=int(a[0][1])//8,
                median_raw=round(statistics.median(float(r[4]) for r in a),6),
                median_integrated=round(statistics.median(float(r[5]) for r in a),6),
                max_integrated=round(max(float(r[5]) for r in a),6))
def ladder(w,L,c):
    a=[row.split() for row in w.decode().splitlines()]
    K=12 if L==3 else 36
    warm,keep=(512,2048) if group(L,c) else ((256,1024) if L==3 else (128,384))
    assert len(a)==warm+keep
    walkers=list(range(K+1));last=[-1]*(K+1)
    counts=Counter();accept=[0]*K;trips=0;events=set();visits=0
    touched=set();waiting=set();lastq=None;switches=0
    for step,r in enumerate(a):
        t,meas,rev,mask,top,label,reset,bot,zero_label=map(int,r[:9])
        assert t==step and meas==(t>=warm) and 0<=mask<2**K
        assert len(r)==10 and -1<=float(r[9])<=1 and rev in (0,1)
        assert 0<=label<24 and 0<=zero_label<24
        if group(L,c) and t%64:assert rev==int(a[t-1][2])
        def reset_zero():
            j=walkers[0];last[j]=t
            if meas and j in touched:
                touched.remove(j);waiting.add(j)
        if not rev:reset_zero()
        for parity in (rev,1-rev):
            for i in range(parity,K,2):
                if mask>>i&1:
                    walkers[i],walkers[i+1]=walkers[i+1],walkers[i]
                    if meas:accept[i]+=1
        if rev:reset_zero()
        assert top==walkers[K] and bot==walkers[0] and reset==last[top]
        if not meas:continue
        if top in waiting:
            trips+=1;waiting.remove(top)
        touched.add(top)
        if reset>=warm:
            events.add((top,reset));visits+=1
        q=label//8
        counts[q]+=1
        if lastq is not None:switches+=lastq!=q
        lastq=q
    return dict(n=keep,tag_counts=[counts[j] for j in range(3)],top_switches=switches,
        distinct_zero_to_top=len(events),top_frames_after_zero=visits,top_zero_top=trips,
        min_accept_count=min(accept),max_accept_count=max(accept),accept=accept)
def summary(data):
    assert set(data)=={key(*s) for s in names()}
    out={}
    for t,L,c in names():
        k=key(t,L,c)
        out[k]=(one if t=="single" else ladder)(data[k],L,c)
        out[k]['sha256']=sha256(data[k]).hexdigest()
    return out
def verify():
    data=raw()
    assert summary(data)==json.loads((HERE/'switch.json').read_text())
    return data
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions required")
    p=argparse.ArgumentParser()
    p.add_argument('--rebuild',action='store_true')
    p.add_argument('--jobs',type=int,default=2)
    a=p.parse_args()
    data=verify()
    if a.rebuild:
        fresh=rebuild(a.jobs)
        assert fresh.keys()==data.keys()
        for k in data:assert data[k]==fresh[k],k
        print("All 20 seed streams matched byte for byte")
    for k,row in summary(data).items():
        print(k,*(f'{n}={v}' for n,v in row.items() if n not in ('sha256','accept')))
