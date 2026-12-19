"""Prepare an independently rounded exact Gram expansion from the authors' flat certificate."""
import argparse
from itertools import combinations,permutations
from decimal import Decimal,localcontext,ROUND_HALF_EVEN
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
BITS=24
S=1<<BITS
def C(n,k):return tuple(combinations(range(n),k))
def typebits(r):
 n=(r+7)//2
 if r==5:E=tuple((*a,5) for a in C(5,2))
 if r==3:E=tuple((*a,j) for j in (3,4) for a in C(3,2))+tuple((a,3,4) for a in range(3))
 if r==1:E=tuple((0,*a) for a in ((1,2),(1,3),(2,3)))+((1,2,3),)
 P=C(r,3)
 assert len(P)+len(E)==len(C(n,3))
 return n,P,E
def bits(B,p):
 return tuple(B.index(tuple(sorted(p[i] for i in x))) for x in B)
def transform(x,loc):
 return sum(1<<v for i,v in enumerate(loc) if x>>i&1)
def permdata(r):
 n,P,E=typebits(r)
 def build(ps):
  q=[]
  for p in ps:
   assert len(p)==n
   xp,ep=bits(P,p),bits(E,p)
   q.append((np.asarray([transform(h,xp) for h in range(1<<len(P))]),np.asarray([transform(h,ep) for h in range(1<<len(E))])))
  return q
 A=build(tuple(p+tuple(range(r,n)) for p in permutations(range(r))))
 B=build(tuple(tuple(range(r))+p for p in permutations(range(r,n))))
 return A,B
def read(fn):
 g=iter(t for l in fn.open() if (t:=l.split()) and not t[0].startswith('#'))
 nt=int(next(g)[0]);assert nt==36
 types=[]
 for j in range(nt):
  i,n=map(int,next(g));assert i==j
  flags=[next(g) for _ in range(n)]
  m,r=map(int,flags[0][:2]);m0,P,E=typebits(r);assert m0==m
  core=set();ex=[]
  for f in flags:
   V=[tuple(int(b)-1 for b in a) for a in f[3:]]
   assert len(set(V))==len(V)==int(f[2]);assert f[:2]==flags[0][:2]
   core.add(sum(1<<P.index(t) for t in V if t[-1]<r))
   ex.append(sum(1<<E.index(t) for t in V if t[-1]>=r))
  assert len(core)==1 and len(set(ex))==len(ex)
  types.append((r,core.pop(),ex))
 terms=[[] for _ in types]
 nr=int(next(g)[0])
 with localcontext() as ctx:
  ctx.prec=70
  for _ in range(nr):
   j,b,*rest=next(g);j=int(j);assert 0<=j<nt and len(rest)==len(types[j][2])
   b=Decimal(b);assert b>=0
   k=b.sqrt()*S
   terms[j].append([int((k*Decimal(a)).to_integral_value(rounding=ROUND_HALF_EVEN)) for a in rest])
 assert not list(g)
 return types,terms
def integer_read(fn):
 T=[];W=[]
 with np.load(fn,allow_pickle=False) as z:
  assert len(z.files)==72
  for j in range(36):
   h=z[f't{j}'];w=z[f'w{j}']
   assert h.dtype==w.dtype==np.dtype('<i8')
   r,c,*e=map(int,h)
   assert r in (1,3,5) and 0<=c<1<<len(C(r,3))
   assert w.ndim==2 and w.shape[1]==len(e) and len(e)==len(set(e)) and all(0<=u<1<<len(typebits(r)[2]) for u in e)
   T.append((r,c,e));W.append(w.tolist())
 return T,W
def prep(fn,out):
 out.mkdir(exist_ok=True,parents=True)
 T,W=integer_read(fn)
 for r in (5,3,1):
  n,P,E=typebits(r);NE=1<<len(E);NP=1<<len(P)
  A,B=permdata(r)
  types=[j for j,(s,p,e) in enumerate(T) if s==r]
  routes=np.full((NP,NE),np.iinfo(np.uint32).max,dtype='<u4')
  with (out/f'gram{r}.i64').open('wb') as fw:
   for i,j in enumerate(types):
    _,c,ex=T[j]
    assert W[j]
    V=np.zeros((len(W[j]),NE),dtype=np.int64)
    se=set()
    for k,m in enumerate(ex):
     for _,p in B:
      n0=int(p[m])
      if n0 in se:continue
      se.add(n0);V[:,n0]=[w[k] for w in W[j]]
    # All partial products and sums in float64 are exactly represented:
    # max_i ||v_i||^2 bounds every partial inner product by Cauchy.
    high=max(sum(int(z)*int(z) for z in v) for v in V.T)
    assert high*len(A)<2**63,(r,i,high)
    def mate(U,V):
     U=U.astype(np.float64);V=V.astype(np.float64)
     assert max((U*U).sum(axis=0))<2**52 and max((V*V).sum(axis=0))<2**52
     F=U.T@V
     assert np.array_equal(F,F.astype(np.int64))
     return F.astype(np.int64)
    if high<2**52:F=mate(V,V)
    else:
     h,l=np.divmod(V,4096)
     mid=mate(h,l)
     F=mate(h,h)*4096**2+(mid+mid.T)*4096+mate(l,l)
    assert max(abs(int(x)) for x in F.diagonal())==high
    aut=[e for p,e in A if p[c]==c]
    H=np.zeros_like(F)
    for e in aut:H+=F[np.ix_(e,e)]

    assert np.array_equal(H,H.T)
    assert max(abs(int(H.min())),abs(int(H.max())))*({5:21,3:420,1:2520}[r])<2**63
    H.astype('<i8').tofile(fw)
    for h in range(NP):
     if routes[h,0]!=2**32-1:continue
     ee=[e for p,e in A if p[h]==c]
     if ee:routes[h]=i*NE+ee[0]
    # Independent check of direct NumPy table at representative integer inner product entries.
    for x in (0,1,7,NE//2,NE-1):
     for y in (0,2,6,NE//2,NE-1):
      z=sum(sum(int(u)*int(v) for u,v in zip(V[:,e[x]],V[:,e[y]])) for e in aut)
      assert H[x,y]==z
    print('rank',r,'type',i,'aut',len(aut),'integer squares',len(V),'max diag',high,flush=True)
  bad=[h for h in range(NP) if routes[h,0]==2**32-1]
  assert bad==([1023] if r==5 else [])
  routes.tofile(out/f'route{r}.u32')
  print('RANK TABLES VERIFIED',r,NE,NP,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--flat',type=Path,default=ROOT/'integer-squares.npz');p.add_argument('--out',type=Path,default=ROOT/'exact7-data')
 a=p.parse_args();prep(a.flat,a.out)
