from pathlib import Path
import csv, datetime, hashlib, json, os, platform, sys, time
if not __debug__:
    raise RuntimeError('Do not run with -O. Assertions are part of the checks.')
for k in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np
import scipy
ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'src'
CONFIG=ROOT/'config'
INPUTS=ROOT/'inputs'
OUT=Path(os.environ.get('MONOPILE_RESULTS',ROOT/'results')).resolve()
def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='milliseconds')
def digest(f):
    with Path(f).open('rb')as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()
def read_json(f):
    return json.loads(Path(f).read_text('utf-8-sig'))
def cast(v):
    if hasattr(v,'item'):return v.item()
    if isinstance(v,Path):return v.as_posix()
    raise TypeError(repr(v))
def datahash(x):
    return hashlib.sha256(json.dumps(x,sort_keys=True,allow_nan=False,default=cast).encode()).hexdigest()
def save_json(f,x,immutable=False):
    dest=Path(f);dest.parent.mkdir(parents=True,exist_ok=True)
    s=json.dumps(x,indent=1,allow_nan=False,ensure_ascii=False,default=cast)+'\n'
    if immutable and dest.exists():
        if dest.read_text('utf8')!=s: raise FileExistsError(f'Parameter mismatch for {dest}. Use a fresh run folder.')
        return
    tmp=dest.with_suffix(dest.suffix+'.tmp');tmp.write_text(s,encoding='utf8',newline='\n');tmp.replace(dest)
def readrows(f):
    with Path(f).open(encoding='utf-8-sig',newline='')as s:
        return list(csv.DictReader(s))
def table(f,rows,cols=None):
    rows=list(rows);f=Path(f);f.parent.mkdir(exist_ok=True,parents=True)
    if cols is None:cols=list(rows[0])
    tmp=f.with_suffix(f.suffix+'.tmp')
    with tmp.open('w',encoding='utf-8-sig',newline='')as s:
        w=csv.DictWriter(s,cols);w.writeheader();w.writerows(rows)
    tmp.replace(f)
def arrayfile(f,**kw):
    f=Path(f);f.parent.mkdir(exist_ok=True,parents=True)
    tmp=f.with_suffix(f.suffix+'.tmp')
    with tmp.open('wb')as s:np.savez_compressed(s,**kw)
    tmp.replace(f)
def env():
    return dict(system=platform.system(),release=platform.release(),arch=platform.machine(),python=platform.python_version(),
                numpy=np.__version__,scipy=scipy.__version__,blas=os.environ['OPENBLAS_NUM_THREADS'])
def fingerprint(paths,**kw):
    return datahash(dict(inputs={str(Path(f).relative_to(ROOT).as_posix()):digest(f)for f in paths},env=env(),args=kw))
def maxabs(x,axis=None):return np.max(np.abs(x),axis=axis)
def rms(x,axis=None):return np.sqrt(np.mean(np.square(x),axis=axis))
