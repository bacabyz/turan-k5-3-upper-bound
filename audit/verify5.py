"""Independent transfer of near-eight residuals to six-point inequalities. Uses only Python standard library."""
from itertools import permutations, combinations
from fractions import Fraction as F
from pathlib import Path
import json,sys
assert __debug__
s=Path(sys.argv[1]) # path to the original eight-vertex certificate
with (s/'coef.txt').open() as f:
    q=int(next(f));al=list(map(int,next(f).split()))
assert len(al)==10569
data=json.loads((Path(__file__).parent/('five'+str(q)+'.json')).read_text())
assert data['q']==q
C=data['marks']
assert len(C)==16 and all(type(i) is int for i in C)
D=[12,8,8,64,64,64,64,64]
G=[[[0]*k for j in range(k)]for k in D]
for i,b,v in data['terms']:
    assert type(b) is int and b>=0 and 0<=i<len(D)
    assert len(v)==D[i] and all(type(x)is int for x in v)
    for j,a in enumerate(v):
        if a:
            for k,z in enumerate(v):G[i][j][k]+=a*b*z
P=list(permutations(range(6)))
T=list(combinations(range(6),3));I={t:i for i,t in enumerate(T)}
bad=[sum(1<<I[t]for t in combinations(S,3))for S in combinations(range(6),5)]
def codes(t):
    return [sum(((u>>i)&1)<<j for i,j in enumerate(t))for u in range(1024)]
maps=[]
for p in P:
    j=[I[tuple(sorted(p[i]for i in t))]for t in T]
    maps.append((codes(j[:10]),codes(j[10:])))
def pair(i,j):return [I[0,1,i],I[0,1,j],I[0,i,j],I[1,i,j]]
def ext(r,z):return [I[t+(z,)]for t in combinations(range(r),2)]
p0,p1=pair(2,3),pair(4,5)
e3=ext(3,3),ext(3,4);e4=ext(4,4),ext(4,5)
r4=[I[t]for t in combinations(range(4),3)]
def pack(y,idx):return sum(((y>>i)&1)<<a for a,i in enumerate(idx))
def code2(y,j):return (y>>j[0]&1)+(y>>j[1]&1)+3*(y>>j[2]&1)+6*(y>>j[3]&1)
rindex={0:3,1:4,3:5,7:6,15:7}
def score(y):
    t=pack(y,r4)
    z=G[0][code2(y,p0)][code2(y,p1)]+G[1+(y&1)][pack(y,e3[0])][pack(y,e3[1])]
    if t in rindex:z+=G[rindex[t]][pack(y,e4[0])][pack(y,e4[1])]
    return z,C[t],C[t]*(y>>I[0,4,5]&1)

import struct,hashlib
assert sys.byteorder=='little'
S=10**12;D=data['delta'];GAP=data['gap'];target=q*10**5-D
assert len(sys.argv)==4 and type(D)is int and 0<D<GAP<=10**10
V=[0]*10569
for k,v in data['v'].items():
    assert 0<=int(k)<len(V)and type(v)is int
    V[int(k)]=v
assert max(map(abs,al))<=25*10**10
assert max(map(abs,V))<10**14 and max(map(abs,C))<10**14
# Read the full verification log and paired little-endian near file produced by that run.
line=Path(sys.argv[2]).read_text().splitlines()
a=next(x.split()for x in line if x.startswith('8 FRONT'))
T=int(a[a.index('cutoff')+1]);assert T==q*10**5-GAP
u=next(x.split()for x in line if x.startswith('8 BASE PASS'))
assert int(u[u.index('lo')+1])==0 and int(u[u.index('hi')+1])==int(a[a.index('FRONT')+1])
z=next(x.split()for x in line if x.startswith('EXACT max'))
assert int(z[z.index('violations')+1])==0
raw=Path(sys.argv[3]).read_bytes()
H=sorted(struct.iter_unpack('<Qq',raw))
assert len(H)==int(z[z.index('near')+1])>0
assert all(M<1<<56 and -GAP<=b<=0 for M,b in H)
assert (int(z[z.index('mask')+1]),-((-int(z[2])*S)//int(z[4]))) in H
sig=hashlib.sha256(b''.join(struct.pack('<Qq',*e)for e in H)).hexdigest()
assert sig==data['near_sha256']
I8={t:i for i,t in enumerate(combinations(range(8),3))}
e8=[(tuple(I8[t]for t in combinations(r,3)),tuple(I8[tuple(sorted((i,x,y)))]for i in r))for x,y in combinations(range(8),2)for r in [tuple(j for j in range(8)if j!=x and j!=y)]]
near=[[(pack(g,t),pack(g,j))for t,j in e8]for g,b in H]
need={w for row in near for w,_ in row}
seen=bytearray(1<<20);k=0;count=0;Y={};cap=720*10**15*(1<<20)
out=None
from collections import defaultdict
b6=defaultdict(list)
for h,n,w,u in data['six']:
    assert type(h)is int and type(n)is int and 1<=n<=720 and type(w)is int and w>0
    v={int(j):k for j,k in u.items()}
    assert all(0<=j<32768 and type(k)is int and abs(k)<=1024 for j,k in v.items())
    b6[h].append((n,w,v))
keys_checked=set();align=defaultdict(list)
# Five-root functions on a marked six-mask (mark = new vertex).
f5=defaultdict(dict);labels={}
for i5,(w,u) in enumerate(data['five']):
    assert type(w)is int and w>0
    for j,f in u.items():
        assert 0<=int(j)<10569 and type(f)is int and abs(f)<=1024
        f5[int(j)][i5]=(w,f)
@__import__('functools').lru_cache(maxsize=1<<19)
def pair5(a,b):
    if len(f5[a])>len(f5[b]):a,b=b,a
    return sum(w*f*f5[b][i][1] for i,(w,f)in f5[a].items()if i in f5[b])
def sum5(t):
    # t[x] is the labelled 6-flag indexing tuple on the seven-set with x deleted.
    return sum(pair5(t[x][y-1],t[y][x])for x,y in combinations(range(7),2))
gramunit=S*720 # u is normalized by 1024
# Every seven-point host with nonzero single-flag norm is isomorphic to H + an active link.
# Generate that finite support directly, without taking any decomposition or order from the fitter.
I7={t:i for i,t in enumerate(combinations(range(7),3))}
e7=[(tuple(I7[t]for t in combinations(r,3)),tuple(I7[tuple(sorted((i,j,x)))]for i,j in combinations(r,2)))for x in range(7)for r in [tuple(j for j in range(7)if j!=x)]]
def extend(h,l):
    return sum(((h>>i)&1)<<I7[t]for t,i in I.items())+sum(((l>>i)&1)<<I7[t+(6,)]for t,i in J6.items())
def legal7(g):
    return not any(all(g>>I7[t]&1 for t in combinations(w,3))for w in combinations(range(7),5))

J6={t:i for i,t in enumerate(combinations(range(6),2))}
all7={extend(h,l)for h,A in b6.items() for n,w,v in A for l,d in v.items() if d}
use7={g:[(pack(g,t),pack(g,j))for t,j in e7]for g in all7 if legal7(g)}
need8=need.copy();need.update(y for rr in use7.values() for y,l in rr)
outside={}
from functools import lru_cache
@lru_cache(maxsize=131072)
def shift(l,p):
    return pack(l,[J6[tuple(sorted((p[x],p[y])))]for x,y in J6])
@lru_cache(maxsize=262144)
def gram6(h,a,b):
    return sum(w*(gramunit//n)*v.get(a,0)*v.get(b,0)for n,w,v in b6[h])
def cost6(y,l,r):
    z=0
    for h,p in align[y]:
        a,b=shift(l,p),shift(r,p)
        z+=gram6(h,a,b)
    return z
for x in range(1<<20):
    if seen[x] or any((x&b)==b for b in bad):continue
    count+=1
    hosts=[a[x&1023]|b[x>>10]for a,b in maps]
    R=[p for p,y in zip(P,hosts)if x==y]
    K=[]
    for i in range(6):
        j=min(p[i]for p in R)
        if j==i:K.append(k);k+=1
        else:K.append(K[j])
    n=sum(al[j]for j in K)
    vals=[0,0,0]
    for y in hosts:
        seen[y]=1
        z,b,g=score(y)
        vals[0]+=z;vals[1]+=b;vals[2]+=g
    z,b,g=vals
    # Common denominator: 720 * 10^27 * 2^20.
    base=D*(6*S-n)*120000*(1<<20)+z*S+(g*S-target*b)*(1<<20)
    upper=base+120*(1<<20)*sum(V[j]*(target-S*(V[j]<0))for j in K)
    if x in b6:
        keys_checked.add(x)
        for n,w,u in b6[x]:
            assert n==len(R)and gramunit%n==0
            # all ordered single-flag diagonals are handled on the seven-point supports below
        for p,y in zip(P,hosts):
            if y in need:align[y].append((x,p))
    for y in hosts:
        if y in need:outside[y]=upper
    for p,y in zip(P,hosts):
        if y in need:
            row=tuple(K[p.index(i)]for i in range(6))
            assert y not in labels or labels[y]==row
            labels[y]=row
    upper+=120*S*sum(pair5(i,i)for i in K)
    assert upper<=GAP*cap,(x,upper,GAP*cap)
    gap=GAP*cap-upper;out=gap if out is None else min(out,gap)
    if any(V[j]for j in K):
        for p,y in zip(P,hosts):
            if y not in need:continue
            a=[None]*6
            for i in range(6):a[p[i]]=V[K[i]]
            rec=base,tuple(a)
            assert y not in Y or Y[y]==rec
            Y[y]=rec
    else:
        for y in hosts:
            if y in need:Y[y]=base,(0,)*6
assert count==2102 and k==10569 and sum(seen)==1042642 and set(Y)==need
assert set(b6)==keys_checked
for y,z0 in align.items():
    assert len(z0)==b6[z0[0][0]][0][0]
margin7=None
for g,row in use7.items():
    score7=sum(outside[y]+cost6(y,l,l)for y,l in row)
    score7+=240*S*sum5([labels[y]for y,l in row])
    slack=7*GAP*cap-score7
    assert slack>=0,(g,slack)
    margin7=slack if margin7 is None else min(margin7,slack)
print('ACTIVE-7 PASS masks',len(all7),'legal',len(use7),'min slack',margin7,flush=True)
link_pairs=[]
for x,y in combinations(range(8),2):
    ab=tuple(i for i in range(8)if i!=x and i!=y)
    link_pairs.append(tuple(tuple(I8[tuple(sorted((i,j,t)))]for i,j in combinations(ab,2))for t in (x,y)))
marg=[]
for (g,b),r in zip(H,near):
    tot=0
    for (y,w),(l1,l2)in zip(r,link_pairs):
        tot+=cost6(y,pack(g,l1),pack(g,l2))
        base,a=Y[y]
        tot+=base+120*(1<<20)*sum(v*(target-S*(w>>i&1))for i,v in enumerate(a))
    t8=[[None]*8 for _ in range(8)]
    for (i,j),(y,w)in zip(combinations(range(8),2),r):
        t8[i][j]=t8[j][i]=labels[y]
    tot+=120*S*sum(sum5([t for t in s if t is not None])for s in t8)
    slack=-b*28*cap-tot
    assert slack>=0,(g,b,slack)
    marg.append(slack)
print('OUTSIDE PASS',q,'hosts',count,'labelled',sum(seen),'ordered checks',720*count)
print('NEAR PASS',len(H),'shadows',28*len(H),'distinct labelled',len(need8),'sorted hash',sig)
print('TERMS V',sum(v!=0 for v in V),'C',sum(v!=0 for v in C),'squares',len(data['terms']))
print('FIVE ROOT SQUARES',len(data['five']),'key count',sum(bool(v)for v in f5.values()))
print('SIX ROOT SQUARES',len(data['six']),'roots',len(b6))
print('MINIMUM NUMERATOR SLACKS',out,min(marg))
print('POST PASS gap',GAP,'delta',D,'exact upper',F(target,S),f'{target//S}.{target%S:012d}')
