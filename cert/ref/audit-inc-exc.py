"""Independent labelled edge-count oracle by inclusion-exclusion."""
from itertools import combinations
from math import comb
from sys import argv
def labeled(n):
 e=list(combinations(range(n),3));m=len(e)
 F=[sum(1<<e.index(t) for t in combinations(S,3)) for S in combinations(range(n),5)]
 av=[0]*(m+1)
 def visit(i,t,p):
  if i==len(F):av[t.bit_count()]+=p;return
  visit(i+1,t,p);visit(i+1,t|F[i],-p)
 visit(0,0,1)
 return [sum(av[u]*comb(m-u,k-u) for u in range(k+1)) for k in range(m+1)]
if __name__=='__main__':
 n6,n7=(labeled(n) for n in (6,7))
 assert sum(n6)==1042642 and n6[18]==10 and not sum(n6[19:])
 assert sum(n7)==33706686149 and n7[30]==1715 and not sum(n7[31:])
 given=[tuple(map(int,l.split())) for l in open(argv[1])]
 assert len(given)==36
 assert [i for i,j,k in given]==list(range(36))
 assert [k for i,j,k in given]==n7
 assert sum(j for i,j,k in given)==6870284
 print('EXACT INCLUSION-EXCLUSION MATCH ALL 36 LABELLED EDGE BUCKETS',sum(n7),'maximum 30-',n7[30])
