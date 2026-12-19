"""Optional provenance check only; the verifier works from integer vectors."""
from pathlib import Path
from hashlib import sha256
from prepare7 import read
from sys import argv
import numpy as np
flat=Path(argv[1])
assert sha256(flat.read_bytes()).hexdigest()=='b43f77cebb78b3f4a68bfc4188e2e6985d55b661699699b68be26f5e8624eb95'
T,W=read(flat)
d={}
for i,((r,h,e),w) in enumerate(zip(T,W)):
 d[f't{i}']=np.asarray([r,h,*e],dtype='<i8')
 d[f'w{i}']=np.asarray(w,dtype='<i8')
if len(argv)==3:
 assert argv[2]=='--create' and not Path('integer-squares.npz').exists()
 np.savez_compressed('integer-squares.npz',**d)
with np.load('integer-squares.npz',allow_pickle=False)as f:
 assert set(f.files)==set(d)
 for a in d:assert np.array_equal(d[a],f[a])
print('Public integer vector reconstruction matches all 36 blocks.')
