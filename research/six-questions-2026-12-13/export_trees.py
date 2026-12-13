"""Optional re-creation of the proof strings. Use recheck.py to verify them without this search."""
import json
from math import isqrt
from hashlib import sha256
import orbit
from cycle_table import ROOT,row,check

original=orbit.Triangles

class Writer(original):
    def prove(self,maxleaves,stages):
        out=[]
        tape=sha256()
        counts=[0]*stages
        kinds=dict(j=0,t=0,x=0)
        stack=[(*self.start,0)]
        depth=0
        while stack:
            l,u,h,t,n=stack.pop()
            depth=max(depth,n)
            result=self.reject(l,u,h,t,stages)
            if result:
                r,i,j,k=result
                counts[r]+=1
                tape.update((str(result)+";").encode("ascii"))
                tag="j" if i<0 else ("t" if i else "x")
                kinds[tag]+=1
                out.append(tag+str(r)+("".join(str(self.js.index(a)) for a in (abs(i),j,k)) if i else ""))
                check(sum(counts)<=maxleaves,"leaf count")
                continue
            check(n<58,"depth")
            from cycore import prod
            if (t*100<prod(l,l) and t*20<prod(prod(l,l),l)) or u*u*h**3>l*l*t**3:
                mid=(l+u)//2
                out.append("v")
                stack.extend([(mid,u,h,t,n+1),(l,mid,h,t,n+1)])
            else:
                mid=isqrt(h*t)
                out.append("d")
                stack.extend([(l,u,mid,t,n+1),(l,u,h,mid,n+1)])
            tape.update(out[-1].encode("ascii"))
        self.trees.append("".join(out))
        return dict(tree_sha256=tape.hexdigest(),leaves=sum(counts),depth=depth,coupled=kinds['j'],
                    iterations={str(i):v for i,v in enumerate(counts)},ratio_conflicts=kinds['x'],
                    cycles=kinds['j']+kinds['t'])

def main():
    proof=[]
    orbit.Triangles=Writer
    try:
        for case in json.loads((ROOT/"cycle-results.json").read_text()):
            Writer.trees=[]
            i=case["id"]
            check(row(i)==case,"changed witness at id "+str(i))
            if Writer.trees:
                proof.append(str(i)+" "+Writer.trees[0])
    finally:orbit.Triangles=original
    print("\n".join(proof))

if __name__=="__main__":main()
