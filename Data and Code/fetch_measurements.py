from pathlib import Path
import argparse
import csv
import hashlib
import shutil
import tempfile
import time
import urllib.request
import zipfile
from collections import defaultdict

ROOT=Path(__file__).resolve().parent
WEB='https://github.com/persistence2022/22-code-and-data/releases/download/measurements/'
HERE='inputs/experiments/Frame/'

def rows(path):
    with path.open(encoding='utf-8-sig',newline='')as fp:
        return list(csv.DictReader(fp))

def digest(path):
    with path.open('rb')as fp:
        return hashlib.file_digest(fp,'sha256').hexdigest()

def verify(path,size,sha):
    if not path.is_file() or path.stat().st_size!=size or digest(path)!=sha:
        raise ValueError('Unexpected file or digest for '+str(path))

def online(name,dest,size,sha):
    req=urllib.request.Request(WEB+name,headers={'User-Agent':'research-measurement-reproduction'})
    for trial in range(4):
        try:
            with urllib.request.urlopen(req,timeout=300)as src,dest.open('wb')as out:
                if not src.url.startswith('https://'):
                    raise ValueError('HTTPS required')
                while True:
                    block=src.read(1024**2)
                    if not block:
                        break
                    if out.tell()+len(block)>size:
                        raise ValueError('Unexpected archive size')
                    out.write(block)
            verify(dest,size,sha)
            return
        except (OSError,ValueError,EOFError)as exc:
            if trial==3:
                raise RuntimeError('Could not retrieve '+name+'. Supply a verified local copy with --bundles.')from exc
            time.sleep(2**(trial+1))

def main():
    ap=argparse.ArgumentParser(description='Restore public measurement records and verify their checksums.')
    ap.add_argument('--study',choices=['WILLOW','ERIES','HBTA','Orion'],nargs='+')
    ap.add_argument('--bundles',type=Path,help='Read downloaded ZIP files from this folder instead of using HTTPS')
    ap.add_argument('--data',type=Path,default=ROOT,help='Measurement root, with the relative structure of Measurement_files.csv')
    ap.add_argument('--check',action='store_true',help='Verify files already in place without downloading')
    arg=ap.parse_args()
    target=arg.data.resolve()
    names=set(arg.study or ['WILLOW','ERIES','HBTA','Orion'])
    index={r['Relative_file']:r['SHA256']for r in rows(ROOT/'Measurement_files.csv')}
    groups=defaultdict(list)
    for r in rows(ROOT/'Measurement_bundles.csv'):
        name=r['Bundle']
        if Path(name).name!=name or not name.endswith('.zip') or name[:-4].split('_')[0]not in {'WILLOW','ERIES','HBTA','Orion'}:
            raise ValueError('Invalid bundle name')
        groups[name].append(r)
    sources={r['Study']:r['Directory'] for r in rows(ROOT/'Measurement_sources.csv')}
    def output(k):
        dest=target/k
        if not dest.resolve().is_relative_to(target) or k not in index:
            raise ValueError('Unexpected destination')
        return dest
    for key in index:
        if key.endswith('.csv')and any(key.startswith(sources[g].rstrip('/')+'/')for g in names):
            dest=output(key)
            if not dest.exists()and not arg.check:
                if digest(ROOT/key)!=index[key]:
                    raise ValueError('Input index mismatch')
                dest.parent.mkdir(parents=True,exist_ok=True)
                with dest.open('xb')as dst,(ROOT/key).open('rb')as src:
                    shutil.copyfileobj(src,dst)
            if not dest.exists()or digest(dest)!=index[key]:
                raise ValueError('Missing or inconsistent table '+key)
    for name,entries in sorted(groups.items()):
        if name[:-4].split('_')[0]not in names:
            continue
        meta={(int(r['Bundle_bytes']),r['Bundle_SHA256']) for r in entries}
        (size,sha),=meta
        paths={r['Relative_file']:int(r['File_bytes'])for r in entries}
        if len(paths)!=len(entries)or any(k.startswith(HERE)for k in paths):
            raise ValueError('Inconsistent archive index')
        needed=[]
        for key,n in paths.items():
            dest=output(key)
            if dest.exists()or arg.check:
                verify(dest,n,index[key])
            else:
                needed.append(key)
        if needed:
            target.mkdir(parents=True,exist_ok=True)
            with tempfile.TemporaryDirectory(prefix='readings_',dir=target)as td:
                archive=Path(td)/name if not arg.bundles else arg.bundles/name
                if arg.bundles:
                    verify(archive,size,sha)
                else:
                    online(name,archive,size,sha)
                with zipfile.ZipFile(archive)as z:
                    if sorted(z.namelist())!=sorted(paths):
                        raise ValueError('Unexpected contents in '+name)
                    for key in needed:
                        if z.getinfo(key).file_size!=paths[key]:
                            raise ValueError('Unexpected member size')
                        temp=Path(td)/'member'
                        with z.open(key)as src,temp.open('xb')as f:
                            shutil.copyfileobj(src,f,1024**2)
                        verify(temp,paths[key],index[key])
                        dest=output(key)
                        dest.parent.mkdir(exist_ok=True,parents=True)
                        if dest.exists():
                            raise FileExistsError(dest)
                        temp.replace(dest)
        print(name,len(entries),'verified',flush=True)
    chosen=[k for k in index if any(k.startswith(sources[g].rstrip('/')+'/')for g in names)]
    if len(chosen)!=sum(int(r['Files'])for r in rows(ROOT/'Measurement_sources.csv')if r['Study']in names):
        raise ValueError('Unexpected study inventory')
    for key in chosen:
        if not output(key).exists()or digest(output(key))!=index[key]:
            raise ValueError('Measurement mismatch at '+key)
    print(len(chosen),'measurement files verified across',len(names),'studies')

if __name__=='__main__':
    main()