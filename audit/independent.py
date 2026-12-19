"""Fresh exact audit of all near records and their seven-subprojections, no original C++ headers, tables, or optimizer.
Run: python -B independent.py CERT NEAR.BIN. Assumes g++ 11+ and Python3+Numpy on little-endian x86-64."""
from pathlib import Path
import sys,tempfile,subprocess
import numpy as np
assert __debug__ and sys.byteorder=='little'
cert=Path(sys.argv[1]);near=Path(sys.argv[2]);here=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory()as t:
 d=Path(t)
 with np.load(cert/'ref/integer-squares.npz',allow_pickle=False)as a,(d/'raw').open('wb')as f:
  for j in range(36):
   r,h,*flags=map(int,a['t%d'%j]);w=a['w%d'%j]
   assert w.shape[1]==len(flags) and w.dtype.kind=='i'
   assert abs(w.astype('int64')).max()<10**9 and w.shape[0]<=4096
   for seq in ([r,h,len(flags),w.shape[0]],flags,w.T):f.write(np.asarray(seq,dtype='<i4').tobytes())
 subprocess.run(['g++','-O3','-std=c++20',str(here/'independent.cpp'),'-o',str(d/'check')],check=True)
 subprocess.run([str(d/'check'),str(cert/'coef.txt'),str(d/'raw'),str(near)],check=True)
