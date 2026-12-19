from fractions import Fraction as F
from pathlib import Path
import sys
q=int(Path(sys.argv[1]).joinpath('coef.txt').read_text().splitlines()[0])
m=int(next(l for l in Path(sys.argv[2]).read_text().splitlines()if l.startswith('MARKSUM MIN')).split()[2])
a=F(m,6*10**12)
text=Path(sys.argv[3]).read_text().splitlines()
f=next(l.split()for l in text if l.startswith('8 FRONT'))
z=next(l.split()for l in text if l.startswith('EXACT max '))
u=next(l.split()for l in text if l.startswith('8 BASE PASS '))
assert int(u[u.index('lo')+1])==0 and int(u[u.index('hi')+1])==int(f[2])
assert int(z[z.index('violations')+1])==0
T=F(int(f[f.index('cutoff')+1]),10**12)
v=F(q,10**7)
delta=min(v-T,-F(int(z[2]),int(z[4])))
assert delta>0 and F(-1,4)<=a<=F(1,4)
bound=v-delta/(1-a)
print('LOWER MEAN MARK',a,'SLOPE UPPER',1-a)
print('FULL GAP',delta,'EXACT UPPER',bound,'ROUND OUT',-(-bound*10**12//1))
