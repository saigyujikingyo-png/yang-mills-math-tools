"""Deterministic closed cover for the ninefold sufficient test."""
from orbit import F,job,check
import argparse
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent
LOW=(17,19,21,23,26,29,32,36)
HIGH=(18,21,24,27,32,38,44)

def intervals():
    grid=[0,350,456,469,470,473,478,485,500,525,550,600,635,690,742,790,815,835,
          845,860,885,900,916,933,950]
    grid=[F(i,1000) for i in grid]
    for j in range(5,20):
        n={5:2,6:4,7:8,8:4,9:2}.get(j,1)
        for i in range(n):
            grid.append(1-F(1,2**j)+F(i,n*2**(j+1)))
    grid.extend([1-F(1,2**20),F(1)])
    check(grid[0]==0 and grid[-1]==1 and all(a<b for a,b in zip(grid,grid[1:])),"grid")
    return list(zip(grid,grid[1:]))

def row(i):
    l,u=intervals()[i]
    js=LOW if l<F(55,100) else HIGH
    kw=dict(N=(F(7,4),),Z=(F(2,3),F(3,4))) if l>=F(31,32) else {}
    meta=job(9,l,u,run=True,js=js,stages=4 if js==LOW else 3,**kw)
    check(meta["rule"]!="open","open interval")
    return dict(id=i,left=str(l),right=str(u),**meta)

def run():
    return [row(i) for i in range(len(intervals()))]

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--row",type=int)
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    data=[row(a.row)] if a.row is not None else run()
    if a.verify:
        gold=json.loads((ROOT/"cycle-results.json").read_text())
        check(data==([gold[a.row]] if a.row is not None else gold),"reproduction")
        print("validated",len(data),"intervals,",sum(v.get("leaves",0) for v in data),"leaves")
    else:
        print(json.dumps(data,ensure_ascii=False,indent=2))
