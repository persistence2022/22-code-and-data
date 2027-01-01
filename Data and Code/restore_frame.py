from pathlib import Path
import argparse
import csv
import hashlib
import io
import urllib.request
import numpy as np
from scipy.io import loadmat

ROOT=Path(__file__).resolve().parent
URL='https://raw.githubusercontent.com/ebpfly/shmtools/747392d82d17e5ef8d1bbe31bbd696894151b0e5/examples/data/data_files/data3SS.mat'
CHECK='d738160e7d0a2c422a1189e3fe6c47c6e978be068247f55dc5a94ca381773e0f'
FOLDER='inputs/experiments/Frame/'


def main():
    ap=argparse.ArgumentParser(description='Extract the two frame inputs for research or education from the specified SHMTools file.')
    choice=ap.add_mutually_exclusive_group(required=True)
    choice.add_argument('--source',type=Path,help='A local copy of data3SS.mat')
    choice.add_argument('--fetch',action='store_true',help='Retrieve the pinned research data directly from SHMTools')
    ap.add_argument('--data',type=Path,default=ROOT,help='Root of the measurement tree')
    arg=ap.parse_args()
    with (ROOT/'Measurement_files.csv').open(encoding='utf-8-sig',newline='') as fp:
        hashes={row['Relative_file']:row['SHA256']for row in csv.DictReader(fp)if row['Relative_file'].startswith(FOLDER)}
    if arg.fetch:
        with urllib.request.urlopen(URL,timeout=180)as response:
            raw=response.read(64*1024**2)
    else:
        raw=arg.source.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=CHECK:
        raise ValueError('Unexpected data3SS.mat digest. See Sources.md for the pinned file.')
    q=loadmat(io.BytesIO(raw),variable_names=['states','dataset'])
    if not np.array_equal(q['states'].reshape(17,10),np.repeat(np.arange(1,18),10).reshape(17,10)):
        raise ValueError('Unexpected state labels or order')
    g=q['dataset'].T.reshape(17,10,5,8192)
    if g.dtype!=np.float32 or not np.isfinite(g).all():
        raise ValueError('Invalid measurement array')
    files={'observed.npz':dict(calibration=g[:,:5].copy(),old=g[0,5:].copy(),force=g[:,5:,0].copy()),
           'test.npz':dict(target=g[1:,5:,4].copy())}
    target=arg.data.resolve()
    outputs={}
    for name,arrays in files.items():
        dest=target/FOLDER/name
        if not dest.resolve().is_relative_to(target):
            raise ValueError('Destination outside measurement tree')
        buf=io.BytesIO()
        np.savez_compressed(buf,**arrays)
        content=buf.getvalue()
        value=hashlib.sha256(content).hexdigest()
        if value!=hashes[FOLDER+name]:
            raise ValueError('Archive encoding differs. Use the reference Python, NumPy and zlib environment.')
        if dest.exists() and dest.read_bytes()!=content:
            raise FileExistsError(f'Conflicting file. Choose another destination with --data. {dest}')
        outputs[dest]=content
    for dest,content in outputs.items():
        dest.parent.mkdir(exist_ok=True,parents=True)
        if not dest.exists():
            with dest.open('xb') as fp:
                fp.write(content)
        print(dest.name,hashlib.sha256(dest.read_bytes()).hexdigest())


if __name__=='__main__':
    main()
