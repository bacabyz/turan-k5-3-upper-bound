"""Reproduce the two certificates on x86-64 Windows using MinGW-w64.

The bundled mman.h implements only offset-zero, read-only mappings by reading
the file into a buffer. The original certificate and transfer sources are unchanged.
Keep the output path ASCII-only and leave at least 2 GiB free on the work volume.
"""
from pathlib import Path
import os,subprocess,sys,shutil,tempfile
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
if os.name != 'nt' or not __debug__:
    sys.exit("Use an x86-64 Windows host with Python assertions enabled.")
root=Path(__file__).resolve().parent.parent
sys.path.insert(0, str(root))
from check import integrity
integrity()
if len(sys.argv)>2 or (len(sys.argv)==2 and sys.argv[1] not in ('1','2','3','4','5','6')):
    sys.exit("Usage: python -I -B windows/replay.py [1-6]")
jobs=int(sys.argv[1]) if len(sys.argv)>1 else 4
if not str(root).isascii():
    sys.exit("For MinGW, clone into a path containing only ASCII characters.")
cert=root/'cert'
audit=root/'audit'
stage=Path(tempfile.mkdtemp(prefix='replay-', dir=root))
print("Replay output:",stage,flush=True)
(stage/'scores').mkdir()
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_STACKSIZE="24M")
py=[sys.executable,'-B','-X','utf8']
cpp=['g++','-I',str(root/'windows/include'),'-std=c++20','-O3','-mbmi2','-mpopcnt','-Wl,--stack,33554432']
def status(*s):
 print(datetime.now().isoformat(timespec='seconds'), *s,flush=True)
def run(cmd,log=None,cwd=stage):
 if log:
  with (stage/log).open('wb') as output:
   subprocess.run(cmd,stdout=output,check=True,cwd=cwd)
 else:subprocess.run(cmd,cwd=cwd,check=True)
def exe(name):
 return str(stage/(name+'.exe'))
def build(s):
 name=s.split('/')[-1]
 extra=['-fopenmp'] if s=='verify' else []
 run(cpp+extra+[str(cert/(s+'.cpp')),'-o',exe(name)])
 status(name,'built')
def score(i):
 run([exe('score7'),'gram',str(i),str(min(i+60,2102)),f'scores/{i}.bin'],f'scores/{i}.log')
 if i%300==0:status('scored start',i)
def lines(fn):return (stage/fn).read_text(encoding='utf-8')
status('compile')
with ThreadPoolExecutor(max_workers=min(jobs,3)) as pool:
 list(pool.map(build,['ref/score7','ref/idx','ref/audit_orbits','verify']))
shutil.copyfile(cert/'coef.txt',stage/'coef.txt')
status('prepare7')
run(py+[cert/'ref/prepare7.py','--out','gram'],'gram.log')
status('scoring')
with ThreadPoolExecutor(max_workers=min(jobs,4)) as pool:list(pool.map(score,range(0,2102,60)))
status('check orbits')
run([exe('audit_orbits')]+sorted((stage/'scores').glob('*.bin')),'orbits.txt')
run(py+[cert/'ref/audit-inc-exc.py','orbits.txt'],'orbits.log')
assert lines('orbits.txt').strip()==(cert/'records/orbits.txt').read_text().strip()
status('index seven')
run([exe('idx'),'scores','index.u32'],'idx.log')
status('eight positions')
os.environ['OMP_NUM_THREADS']=str(jobs)
run([exe('verify'),'coef.txt','23000000','scores','gram','near.bin'],'replay.log')
os.environ['OMP_NUM_THREADS']='1'
assert 'EXACT max ' in lines('replay.log') and 'violations 0' in lines('replay.log').split('EXACT max ')[-1]
status(lines('replay.log').strip().splitlines()[-1])
status('check keys')
original=(cert/'verify.cpp').read_text(encoding='utf-8')
assert original.count('int main(int argc,char**argv)')==1
(stage/'copy.cpp').write_text(original.replace('int main(int argc,char**argv)','int original_entry(int argc,char**argv)'),encoding='utf-8')
run(cpp+['-I',str(cert),'-I',str(stage),str(audit/'keys4.cpp'),'-o',exe('keys')])
run([exe('keys'),cert/'coef.txt'],'keys4.log')
assert lines('keys4.log').strip()==(audit/'keys4.log').read_text().strip()
status('direct and independent')
def direct():
 run(py+[cert/'direct.py','.', '71985574398263229','53970931486816124','8900339394673660','17942103973658575','50462359943362430'],'direct.log')
 assert 'INDEPENDENT DIRECT MAXIMUM MATCH' in lines('direct.log')
def independent():
 run(py+[audit/'independent.py',cert,stage/'near.bin'],'independent.log',cwd=audit)
 assert 'ALL NEAR EXACT MATCH 4530' in lines('independent.log')
def transfer():
 run(py+[audit/'verify5.py',cert,stage/'replay.log',stage/'near.bin'],'transfer.log',cwd=audit)
 assert lines('transfer.log').strip()==(audit/'transfer.log').read_text().strip()
with ThreadPoolExecutor(max_workers=min(jobs,3)) as pool:
 list(pool.map(lambda fn:fn(),[direct,independent,transfer]))
status(lines('transfer.log').splitlines()[-1])
status('Windows PASS')
