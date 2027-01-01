from pathlib import Path
import argparse, codecs, csv, datetime, hashlib, json, os, shutil, sys
if not __debug__:raise RuntimeError("Enable assertions")
sys.dont_write_bytecode=True
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'calculations'))
import verify_ladder as order
import paired_bound as limit
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--out',type=Path,required=True)
    arg.add_argument('--groups',choices=['C','J','Y','Z'],nargs='+',default=['C','J','Y','Z'])
    arg.add_argument('--save-subsets',action='store_true')
    opt=arg.parse_args()
    dest=opt.out.resolve()
    if dest.exists() or dest.is_relative_to(base) or len(set(opt.groups))!=len(opt.groups):
        raise ValueError('Use distinct groups and a new directory outside Data and Code')
    dest.mkdir(parents=True)
    def now():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    start=now()
    def sha(path):
        with path.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
    class Sink:
        def __init__(self):
            self.n=len(codecs.BOM_UTF8)
            self.h=hashlib.sha256(codecs.BOM_UTF8)
        def write(self,t):
            data=t.encode('utf-8')
            self.n+=len(data)
            self.h.update(data)
            return len(t)
    oldstore=order.store
    def compact(path,rows):
        if path.name!='subsets.csv':return oldstore(path,rows)
        buf=Sink()
        writer=csv.DictWriter(buf,list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
        if opt.save_subsets:
            oldstore(path,rows)
            assert sha(path)==buf.h.hexdigest()
        log[path.parent.name]=dict(subsets=len(rows),size=buf.n,sha256=buf.h.hexdigest())
    order.store=compact
    log={};outcomes=[];limits={}

    order_test=order.unit()
    limit.unit()
    for g in opt.groups:
        src=base/'results/calculations'/g
        dst=dest/'calculations'/g
        out=order.audit(src,dst,g)
        assert out['subsets']==log[g]['subsets']
        outcomes.append(out)
        if g in ['Y','Z']:
            shutil.copyfile(src/'ladder.csv',dst/'ladder.csv')
            limit.audit(dest,g)

            assert limit.read(src/'risk_limits.csv')==limit.read(dst/'risk_limits.csv')
            limits[g]=dict(saved=sha(src/'risk_limits.csv'),computed=sha(dst/'risk_limits.csv'))
    prog=[Path(__file__),Path(order.__file__),Path(limit.__file__)]
    (dest/'Report.json').write_text(json.dumps(dict(start=start,end=now(),python=sys.version,
        programs={p.name:sha(p) for p in prog},order_unit=order_test,subsets=log,
        checked=outcomes,limits=limits),indent=2)+'\n',encoding='utf-8')
    print('PASS',opt.groups,sum(v['subsets']for v in log.values()),'subsets',flush=True)

