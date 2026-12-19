"""Slow independent per-mask checks: direct 7! sums, canonical relabelings, eight corrections."""
from pathlib import Path
from itertools import combinations as C,permutations as P
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
import sys,numpy as np
root=Path(__file__).resolve().parent
stage=Path(sys.argv[1])
T=lambda n:tuple(C(range(n),3)); E=lambda n:tuple(C(range(n),2))
def rm(x):return tuple(sorted(x))
def remap(source,target):
 return sum(1<<j for j,e in enumerate(source) if rm(e) in target)
def edges(n,g):return {e for j,e in enumerate(T(n)) if (g>>j)&1}
def legal(n,ee):
 return not any(all(t in ee for t in C(s,3))for s in C(range(n),5))
def xtuple(bits,p):
 return tuple(bits.index(rm(p[i] for i in e)) for e in bits)
def tr(z,idx):
 return sum(((z>>k)&1)<<j for j,k in enumerate(idx))
def vec(z,idx):
 return sum(((z>>k)&1)<<j for j,k in enumerate(idx))
def single(n,r):
 core=T(r);ext=tuple(t for t in T(n) if t[-1]>=r)
 A=1<<len(core);B=1<<len(ext);U=np.arange(A,dtype='<i4');V=np.arange(B,dtype='<i4')
 mn=np.arange(A*B,dtype='<i4').reshape(A,B)
 for p in P(range(r)):
  for q in P(range(r,n)):
   u=p+q;s=xtuple(core,u);t=xtuple(ext,u)
   a=vec(U,s) if s else U
   np.minimum(mn,a[:,None]*B+vec(V,t)[None,:],out=mn)
 vals,ix=np.unique(mn,return_inverse=True);Y=ix.reshape(A,B)+1
 assert len(vals)=={2:148,4:25136}[r]
 return core,ext,Y
H={r:single((8+r)//2,r) for r in (2,4)}
# Six-graph representatives via adjacent transpositions; independent of the C++ table generator.
def h6():
 x=T(6);bad=[sum(1<<x.index(e) for e in C(s,3)) for s in C(range(6),5)]
 a=np.arange(1<<20,dtype='<i4');seen=bytearray(len(a));swap=[]
 for i in range(5):
  p=list(range(6));p[i],p[i+1]=p[i+1],p[i]
  swap.append(vec(a,xtuple(x,p)))
 roots=[]
 for g in range(len(a)):
  if seen[g] or any(g&k==k for k in bad):continue
  roots.append(g);seen[g]=1;stack=[g]
  while stack:
   z=stack.pop()
   for mp in swap:
    w=int(mp[z])
    if not seen[w]:seen[w]=1;stack.append(w)
 assert len(roots)==2102 and sum(seen)==1042642
 v=np.array(roots,dtype='<i4')
 reps=np.tile(np.arange(6,dtype='<i4'),(len(v),1))
 for p in P(range(6)):
  k=vec(v,xtuple(x,p))==v
  reps[k]=np.minimum(reps[k],p)
 M={};j=0
 for z,b in enumerate(reps):
  for i in range(6):
   M[z,i]=M[z,int(b[i])] if b[i]<i else j
   if b[i]==i:j+=1
 assert j==10569
 return {k:i for i,k in enumerate(roots)},M
roots,marks=h6()
print('Direct six-point orbit generation',len(roots),len(set(marks.values())),flush=True)
data=list(map(int,(stage/'coef.txt').read_text().split()))
q=F(data[0],10**7);a=[F(x,10**12)for x in data[1:10570]]
d=[F(y,10**9)+1 for y in data[10570:10606]]
assert max(map(abs,a))<=F(1,4) and min(d)>=0
it=iter(data[10606:]);GS=[]
for r in range(4):
 g={}
 for _ in range(next(it)):
  key=next(it);assert key not in g;g[key]=tuple(next(it)for _ in range(8))
 GS.append(g)
OR={}
for _ in range(next(it)):
 key=next(it);assert key not in OR
 OR[key]=tuple(next(it) for _ in range(15))
assert next(it)==10569
L=[1+F(next(it),10**7) for _ in range(10569)]
assert next(it)==1040
L13=[1+F(next(it),10**7) for _ in range(1040)]
assert next(it)==10569
W3=[tuple(F(next(it),10**6)for _ in range(3))for _ in range(10569)]
assert max(abs(z)for row in W3 for z in row)<=F(1,4)
assert all(int(z*10**6)%3==0 for row in W3 for z in row)
assert next(it,None) is None
@lru_cache(None)
def l1(k):
 return L13[(k&8)+((1<<(k&7).bit_count())-1)]
fb3=tuple((*e,i)for i in (3,4)for e in E(3))+tuple((k,3,4)for k in range(3))
act3=[xtuple(fb3,p+q)for p in P(range(3))for q in P((3,4))]
@lru_cache(None)
def l3(h,k):
 return L13[16+h*512+min(tr(k,p)for p in act3)]
def D(r,i,j):
 v=GS[r//2];return F(sum(x*y for x,y in zip(v.get(i,()),v.get(j,()))),10**16)
V={}
with np.load(root/'ref'/'integer-squares.npz',allow_pickle=False) as f:
 for j in range(36):
  r,h,*labels=map(int,f[f't{j}'])
  n=(7+r)//2
  bits={1:((0,1,2),(0,1,3),(0,2,3),(1,2,3)),3:tuple((*e,i)for i in (3,4)for e in E(3))+tuple((k,3,4)for k in range(3)),5:tuple((*e,5)for e in E(5))}[r]
  k={};w=f[f'w{j}'].T
  for l in P(range(r,n)):
   u=tuple(range(r))+l;tr0=xtuple(bits,u)
   for i,lab in enumerate(labels):
    t=tr(lab,tr0);assert t not in k or k[t]==i;k[t]=i
  V[r,h]=(k,w,{5:j+3,3:j-32,1:0}[r])
@lru_cache(None)
def gram(r,h,x,y):
 if (r,h) not in V:return 0
 k,w,j=V[r,h];assert x in k and y in k
 return int(w[k[x]]@w[k[y]])*d[j]
def ceiling(v):return -(-v.numerator//v.denominator)
@lru_cache(None)
def b7(g):
 ee=edges(7,g);assert legal(7,ee)
 N=0; V5=Counter();W5={};V3=Counter();W3={}
 m={}
 for i in range(7):
  h,p=min((sub(ee,p),p)for p in P([k for k in range(7) if k!=i]))
  for j,z in enumerate(p):m[i,z]=marks[roots[h],j]
 for p in P(range(7)):
  def U(*ids):return int(rm(p[i]for i in ids)in ee)
  x1=U(0,1,2)+2*U(0,1,3)+4*U(0,2,3)+8*U(1,2,3)
  y1=U(0,4,5)+2*U(0,4,6)+4*U(0,5,6)+8*U(4,5,6)
  def flag3(i,j):return sum(U(*e)<<l for l,e in enumerate([(*z,k)for k in (i,j)for z in E(3)]+[(k,i,j) for k in range(3)]))
  def flag5(i):return sum(U(*z,i)<<l for l,z in enumerate(E(5)))
  u0,w0,j0=V[1,0]
  N+=d[j0]*ceiling(l1(x1)*l1(y1)*int(w0[u0[x1]]@w0[u0[y1]]))
  if p[3]<p[4] and p[5]<p[6] and p[3]<p[5]:
   h=U(0,1,2); x=flag3(3,4);y=flag3(5,6)
   u3,w3,j3=V[3,h];key=(rm(p[:3]),p[3:])
   V3[key]+=int(w3[u3[x]]@w3[u3[y]])
   spec=(d[j3],l3(h,x)*l3(h,y))
   if key in W3:assert W3[key]==spec
   W3[key]=spec
  if p[5]<p[6]:
   h=sum(U(*e)<<l for l,e in enumerate(T(5)))
   if (5,h) in V:
    k,w,j=V[5,h]
    key=p[5:]
    V5[key]+=int(w[k[flag5(5)]]@w[k[flag5(6)]])
    if key in W5:assert W5[key]==d[j]
    W5[key]=d[j]
 assert len(W5)==21 and len(W3)==105
 for key,val in V3.items():
  ww,mu=W3[key];N+=8*ww*ceiling(mu*val)
 for key,val in V5.items():
  i,j=key;N+=2*W5[key]*ceiling(L[m[i,j]]*L[m[j,i]]*val)
 return F(ceiling((F(len(ee),35)+N/F(5040*(1<<48)))*10**12),10**12)
def sub(ee,ii):
 return remap(C(ii,3),ee)
def check(mask):
 ee=edges(8,mask);assert legal(8,ee)
 all8=tuple(range(8));base=sum(b7(sub(ee,p))for p in C(all8,7))/8
 total=base;bound=base
 slot={tri:[]for tri in T(8)}
 interior={}
 for r in (0,2,4,6):
  X=Y=0;n=0
  for c in C(all8,r):
   rest=tuple(x for x in all8 if x not in c)
   if r==6:
    autos=[(sub(ee,p),p) for p in P(c)]
    best=min(z for z,p in autos)
    cc=roots[best];A=[p for z,p in autos if z==best]
    i,j=rest
    for t,v in enumerate(A[0]):
     w=a[marks[cc,t]]
     total+=w*(q-int(rm((i,j,v))in ee))/168
     triple=rm((i,j,v));slot[triple].append(W3[marks[cc,t]])
     z=sum(t*t for t in W3[marks[cc,t]])
     w0=w+F(2,3)*z
     bound+=(max(w0*q,w0*(q-1))+F(8,25)*z)/168
    def o6(v):
     link,p=min((remap(((*u,v) for u in C(b,2)),ee),b)for b in A)
     vec=OR.get(32768*cc+link,(0,)*15)
     return {rm(e):z for e,z in zip(C(p,2),vec)}
    c0=o6(i);c1=o6(j)
    X+=F(sum(c0[e]*c1[e] for e in c0),10**16)
    Y+=F(sum(c0[e]**2+c1[e]**2 for e in c0),2*10**16)
   def flag(y):
    if r==6:return 32768*cc+min(remap(((*u,y[0])for u in C(p,2)),ee) for p in A)
    if r==0:return sum(e in ee for e in C(y,3))
    u=c+y;core,ext,L=H[r]
    return int(L[sub(ee,c),remap((tuple(u[i]for i in t)for t in ext),ee)])
   for b in C(rest,len(rest)//2):
    if rest[0] not in b:continue
    l=flag(b);m=flag(tuple(x for x in rest if x not in b))
    X+=D(r,l,m);Y+=(D(r,l,l)+D(r,m,m))/2;n+=1
  assert n=={0:35,2:280,4:210,6:28}[r]
  total+=X/n;bound+=Y/n
 for tri,row in slot.items():
  assert len(row)==3
  for x,y,z in zip(*row):
   total+=(q-int(tri in ee))*(x*y+y*z+z*x+x*y*z)/168
 assert total<=bound
 return total-q, bound-q
line=(stage/'replay.log').read_text().splitlines()[-1].split()
assert line[0:2]==['EXACT','max'];mask=int(line[6]);res=F(int(line[2]),int(line[4]))
v,b=check(mask)
assert v==res<0 and b>=v,(v,res,b)
print('INDEPENDENT DIRECT MAXIMUM MATCH',mask,v,'unrounded cap excess',b,flush=True)
for z in ([0]+list(map(int,sys.argv[2:]))):
 v,b=check(z);assert v<0
 print('direct sample',z,v,'projected unrounded',b,flush=True)
