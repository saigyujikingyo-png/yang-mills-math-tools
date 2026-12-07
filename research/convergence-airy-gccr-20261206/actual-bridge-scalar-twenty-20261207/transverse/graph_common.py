"""Finite transverse induced graph with its actual six-direction boundary staples."""
from itertools import product
import sympy as s

def graph(coords):
 coords=list(coords); ix={x:i for i,x in enumerate(coords)};n=len(coords);A=s.zeros(n);edges=[]
 for x,i in ix.items():
  for k in range(3):
   y=list(x);y[k]+=1;y=tuple(y)
   if y in ix:
    j=ix[y];A[i,j]=A[j,i]=1;edges.append((i,j))
 return coords,edges,6*s.eye(n)-A,[6-sum(A[i,j] for j in range(n)) for i in range(n)]
def incidence(n,marks):
 B=s.zeros(n,len(marks))
 for k,(i,j) in enumerate(marks):B[i,k]=1;B[j,k]=-1
 return B
