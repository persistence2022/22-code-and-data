import argparse,os,sys,hashlib,csv,json,importlib.util,datetime,re,gc,time
from pathlib import Path
if not __debug__:raise RuntimeError('Keep assertions enabled')
ap=argparse.ArgumentParser()
ap.add_argument('--data',type=Path,default=Path(__file__).resolve().parents[1])
ap.add_argument('--reference',type=Path)
ap.add_argument('--out',type=Path,required=True)
ap.add_argument('--only',nargs='+',default=[])

args=ap.parse_args();root=args.data.resolve();folder=args.out.resolve()
ref=args.reference.resolve()if args.reference else root
assert not folder.exists() and not folder.is_relative_to(root) and not folder.is_relative_to(ref)
folder.mkdir(parents=True)
sys.dont_write_bytecode=True
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS']:os.environ[key]='1'
os.environ.update(MONOPILE_RESULTS=str(root/'results'),PAPER_CALCULATIONS=str(root/'results'),MONOPILE_LAYOUT_TEST='0',MPLBACKEND='Agg',FIGURE_FONT='Times New Roman',MONOPILE_FIGURES=str(folder/'graphics'),MONOPILE_FIGURE_LOG=str(folder/'layout'),MONOPILE_PLOT_DATA=str(folder/'data'),MPLCONFIGDIR=str(folder/'mpl'))
for n in ('graphics','layout','data','mpl'):(folder/n).mkdir()
sys.path[0:0]=[str(root/x)for x in ('visual','figures','src')]
import numpy as np
import matplotlib as mpl
stamp=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def digest(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def write(p,rows):
    with p.open('w',encoding='utf-8-sig',newline='')as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def compact_native(p,case):
    key='inputs/section_moments/'+case+'.npz'
    src=root/key
    with np.load(src,allow_pickle=False)as f:
        assert list(f['lengths_m'])==[10.,16.25,22.5]
        curves=f['section_Nm']
    assert curves.shape==(3,108001) and np.isfinite(curves).all()
    p.sources[key]={'location':key,'sha256':digest(src)}
    left,mid,right=curves
    return [left,mid,right,(left+right)/2,(abs(left)+abs(right))/2]
expected={r['File']:r['SHA256'] for r in read(ref/'Files.csv') if r['File'].startswith('Figures/')}
reference_files=(ref.parent/'Figures').exists()
start=stamp()
panels=read(ref/'Figure_sources.csv');rows=[];tracking=[]
todo=[v for v in panels if v['Source'].endswith('.svg') and (not args.only or Path(v['PDF']).stem.replace('Figure_','')in args.only)]
assert todo and (not args.only or len(todo)==len(set(args.only)))
for j,info in enumerate(todo):
    key=Path(info['PDF']).stem.replace('Figure_','');num=info['Original']
    prog=(root/info['Program']).resolve();assert prog.is_relative_to(root)
    spec=importlib.util.spec_from_file_location('redraw_'+str(j),prog)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    k=num.replace('Figure_','')
    if prog.name=='effects.py':
        label={'16':'comparison','S74':'calibration','S75':'stability'}[key]
    elif prog.name=='interaction_plots.py':
        label={'17':'interaction','S76':'resampling','S77':'coverage'}[key]
    elif key in ('S02','S03','S28','S29','S31','S33'):
        label={'S02':'f4','S03':'f6','S28':'pole','S29':'compare','S31':'witness_figure','S33':'design'}[key]
    elif prog.parent.name=='visual':
        label=re.search("[\"']"+k+r"""["']\s*:\s*(\w+)""",prog.read_text('utf-8-sig')).group(1)
    elif prog.parent.name=='figures':label={'15':'gain','18':'compare','19':'sign_change'}[k]
    else:label='panel'+k[1:]
    if key=='S49':module.native=compact_native
    print('Building',key,info['Program'],label,flush=True)
    getattr(module,label)()
    tracking.append(dict(key=key,source=info['Program'],entry=label,sha256=digest(prog)))
    rendered,=list((folder/'graphics').rglob(num+'.pdf'))
    for f in ['PDF','Source','EMF']:
        original=ref.parent/info[f]
        built=rendered.with_suffix(original.suffix)
        assert built.is_file() and built.stat().st_size>800
        stored=expected[info[f]]
        if reference_files and digest(original)!=stored:
            raise ValueError('Figure reference mismatch in '+info[f])
        current=digest(built)
        rows.append(dict(figure=key,format=f,product=built.relative_to(folder).as_posix(),baseline=info[f],new=current,old=stored,same=current==stored))
    exported=list((folder/'data'/num).glob('*.csv'))
    assert exported and sorted(p.name for p in exported)==sorted(p.name for p in (ref/info['TableFolder']).glob('*.csv'))
    for p in sorted(exported):
        original=ref/info['TableFolder']/p.name
        rows.append(dict(figure=key,format='data',product=p.relative_to(folder).as_posix(),baseline=original.relative_to(ref).as_posix(),new=digest(p),old=digest(original),same=digest(p)==digest(original)))
    write(folder/'Comparison.csv',rows);gc.collect()
write(folder/'Programs.csv',tracking)
mods=sorted(set(Path(m.__file__).resolve()for m in list(sys.modules.values())if getattr(m,'__file__',None)and Path(m.__file__).resolve().is_relative_to(root)))
(folder/'Run.json').write_text(json.dumps(dict(start=start,end=stamp(),checked_reference_files=reference_files,count=len(todo),compared=len(rows),match=sum(int(r['same'])for r in rows),numpy=np.__version__,matplotlib=mpl.__version__,python=sys.version,code=digest(Path(__file__)),modules={p.relative_to(root).as_posix():digest(p)for p in mods if p.is_file()}),indent=2),encoding='utf8')
print('Finished',len(todo),len(rows),'matches',sum(int(r['same'])for r in rows))
