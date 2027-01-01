import argparse, csv, datetime, hashlib, json, math, os, sys
from pathlib import Path
from fractions import Fraction
from itertools import product
for key in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[key]='1'
if not __debug__:raise RuntimeError('Assertions are required')
sys.dont_write_bytecode=True
import numpy as np
import scipy
from scipy import signal, stats
from scipy.spatial.distance import cdist, pdist
from scipy.optimize import brentq
from scipy.linalg import solve
from scipy.special import betaincinv
from numpy.lib.stride_tricks import sliding_window_view
arg=argparse.ArgumentParser()
arg.add_argument('--data',type=Path,default=Path(__file__).resolve().parents[1])
arg.add_argument('--out',type=Path,required=True)
arg.add_argument('--scope',choices=['fit','small','full'],default='full')
args=arg.parse_args()
root=args.data.resolve();out=args.out.resolve()
if out.is_relative_to(root) or out.exists():raise FileExistsError('Use a new directory outside the inputs')
out.mkdir(parents=True)
stamp=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
started=stamp();tracked={};checks=[]
def digest(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def file(rel):
    f=(root/rel).resolve()
    assert f.is_relative_to(root)
    if rel not in tracked:tracked[rel]=digest(f)
    return f
def read(rel):
    with file(rel).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def table(name,records):
    with (out/name).open('w',encoding='utf-8-sig',newline='')as f:
        q=csv.DictWriter(f,list(records[0]));q.writeheader();q.writerows(records)
def check(label,what,result,ok,criterion):
    if not ok:raise AssertionError((label,what,result,criterion))
    checks.append(dict(item=label,test=what,result=str(result),criterion=criterion,status='pass'))
def finish():
    table('Checks.csv',checks)
    table('Sources.csv',[dict(path=k,sha256=tracked[k])for k in sorted(tracked)])
    (out/'Execution.json').write_text(json.dumps(dict(start=started,finish=stamp(),inputs=len(tracked),checks=len(checks),scope=args.scope,
        python=sys.version,numpy=np.__version__,scipy=scipy.__version__,program=digest(Path(__file__))),indent=2)+'\n','utf8')
    print('PASS',args.scope,len(checks),'checks and',len(tracked),'inputs',started,stamp(),flush=True)
def read_np(k):
    with np.load(file(k),allow_pickle=False)as f:return {s:f[s]for s in f.files}
def R(k):return read('results/calculations/'+k+'.csv')
freq_count=801;step=.05;cut=230.;width=11.5;window=slice(2400,7801)
lengths=np.array([7.5,10.,22.5,30.]);modes=['spectrum','finite']
absmax=lambda x:float(np.max(np.abs(x)))
raw=read_np('inputs/development/old15.npz')
fit=read_np('inputs/coupled/fit/fitted.npz')
assert list(fit['ids'])==list(raw['tag'])
B0=200e9*math.pi*(10.**4-(10.-2*.055341)**4)/64
check('3.1','Mudline stiffness times length in N m2',B0,abs(B0/(4.27484153578522e11*10)-1)<1e-12,'Compare the archived spring at 10 m to the circular tube stiffness')
U=raw['data']*1e-6
X=U[:,0,:,2];section=U[:,0,window,0]
delta=(U[:,1,window,:]-U[:,0,window,:])[:,:,[0,2]]
H=1600;hop=800;lag=401;sub=4
a=X[:,window];taper=.5-.5*np.cos(2*np.pi*np.arange(H)/H)
Xbar=a.mean();Dbar=delta.mean((0,1))
def frames(y):return np.fft.rfft(sliding_window_view(y,H,axis=1)[:,::hop,:]*taper,axis=-1)
Fx=frames(a-Xbar)
power=np.sum(Fx.real**2+Fx.imag**2,axis=(0,1))
Q=np.stack([(Fx.conj()*frames(delta[:,:,i]-Dbar[i])).sum((0,1))/(power+.001*power.mean())for i in range(2)],1)
g=Dbar-Xbar*Q[0].real
errQ=absmax(Q-fit['Q'][:,[0,2]])
check('13','Pooled moment spectra, five complete frames per pair',errQ,Fx.shape==(64,5,801)and errQ<2e-11 and absmax(g-fit['g'][[0,2]])<2e-9,'Spectra within 2e-11 and offset within 2e-9 MN m')

def lags(x):return sliding_window_view(x[800:7801:sub],lag)[:,::-1]
lm=np.mean([lags(row).mean(axis=0)for row in X],axis=0)
y=delta[:,::sub];ym=y.mean((0,1))
gram=np.zeros((lag,lag));rhs=np.zeros((lag,2))
for row,yy in zip(X,y):
    xx=np.ascontiguousarray(lags(row)-lm)
    gram+=xx.T@xx;rhs+=xx.T@(yy-ym)
penalty=.001*np.trace(gram)/lag
G=solve(gram+np.eye(lag)*penalty,rhs,assume_a='pos')
b=ym-lm@G
errG=absmax(G-fit['G'][:,[0,2]]);errb=absmax(b-fit['b'][[0,2]])
check('15','Time domain coefficients and intercepts',[y.shape[0]*y.shape[1],errG,errb],y.shape==(64,1351,2)and errG<2e-9 and errb<2e-7,'Coefficient error below 2e-9 and intercept error below 2e-7 MN m')

Q,g,G,b=fit['Q'][:,[0,2]],fit['g'][[0,2]],fit['G'][:,[0,2]],fit['b'][[0,2]]
def forecast(x,ratio):
    coef=Q[:,1];D=1+(1-ratio)*coef
    kernel=np.fft.fftshift(np.fft.irfft(ratio*Q[:,0]/D,n=1600))
    bias=g[0]-(1-ratio)*g[1]*Q[0,0].real/D[0].real
    y=signal.oaconvolve(x,kernel[None],axes=1)[:,800:8801]+bias

    den=np.zeros(1601);den[::4]=(1-ratio)*G[:,1];den[0]+=1.
    numer=np.zeros(1601);numer[::4]=G[:,0]
    v=signal.lfilter([1.],den,ratio*x-(1-ratio)*b[1],axis=1)
    z=signal.oaconvolve(v,numer[None],axes=1)[:,:8001]+b[0]
    return np.stack([y[:,window],z[:,window]],axis=1)

def direct(x,ratio):
    den=(1-ratio)*G[:,1];den[0]+=1.
    pred=np.zeros_like(x)
    for off in range(4):
        v=signal.lfilter([1.],den,ratio*x[:,off::4]-(1-ratio)*b[1],axis=1)
        residual=v+(1-ratio)*(signal.lfilter(G[:,1],[1.],v,axis=1)+b[1])-ratio*x[:,off::4]
        assert absmax(residual)<1e-8
        pred[:,off::4]=signal.lfilter(G[:,0],[1.],v,axis=1)+b[0]
    return pred[:,window]
tests=X[:3]
z0=forecast(tests,0.)
z1=forecast(tests,1.)
fid=[absmax(z0[:,j])for j in (0,1)]
ref0=[float(r['raw_max_MNm']) for r in R('bench/identity')if float(r['ell'])==0.]
check('16','Raw affine increments at the clamp in MN m',fid,absmax(np.subtract(ref0,fid))<2e-8,'Three original reaction series with the uncorrected fits')
res=0.
for ell in [0.,*lengths,15.]:
    c=ell/15.
    z=forecast(tests,c)
    delta0=forecast(np.zeros_like(tests),c)
    res=max(res,absmax(z[:,1]-direct(tests,c)))
    anchored=z+(c-1)*delta0
    if not c:assert absmax(anchored)<1e-9
    if c==1:assert np.array_equal(anchored,z1)
    assert absmax(anchored-z-(c-1)*delta0)<1e-10
check('15 16','Sparse filter and direct four-clock recurrence',res,res<1e-8,'Peak waveform discrepancy under 1e-8 MN m across six lengths')
poles={}
for row in R('stability/pole_points'):
    ell=float(row['ell_m']);den=(1-ell/15.)*G[:,1];den[0]+=1.
    radii=np.abs(np.roots(den))
    assert abs(radii.max()-float(row['spectral_radius']))<1e-8 and int((radii>1.).sum())==int(row['outside'])
    poles[ell]=float(radii.max())
check('S28b c','Pole radii at specified requests',[poles[v] for v in lengths],all(poles[v]<1 for v in lengths)and poles[0.]>1 and poles[15.]==0,'Compare all ten roots tests to archived results within 1e-8')
q=Q[:,1]
s=np.divide(-q.real,abs(q)**2,out=np.zeros_like(q.real),where=abs(q)>0).clip(-1,1)
bands=abs(1+s*q);k=int(np.argmin(bands));f0=k/(H*step)
check('14 S28d','Minimum denominator over length for each bin',[k,f0,float(bands[k]),float((1-s[k])*15)],k==217 and f0==2.7125 and abs(bands[k]-.07266481640761115)<1e-12,'801 frequencies, 0 to 30 m, clipped quadratic minimiser')
law=lambda f:np.dot(G[:,1],np.exp(-2j*np.pi*f*.2*np.arange(401)))
ff=brentq(lambda hz:law(hz).imag,2.4813,2.4816,xtol=1e-14)
cross=15*(1+1/law(ff).real);cr=R('stability/pole_crossings')[-1]
check('S28a b','Final unit circle crossing in metres and hertz',[cross,ff],abs(cross-float(cr['ell_direct_m']))<1e-9,'Local root confirmation. Full interval cover preserved separately')

errors=[]
for ell in lengths:
    for sigma in (.13+.05j,.01-.12j):
        t=.016+.06j
        qm=15*t/(1+15*sigma);qr=-15*sigma/(1+15*sigma)
        errors.append(abs((ell/15)*qm/(1+(1-ell/15)*qr)-ell*t/(1+ell*sigma)))
check('14','Reference compliance substitution',max(errors),max(errors)<2e-15,'Two nonsingular synthetic coefficients and four lengths')
print('fit checks',fid,res,cross,flush=True)
if args.scope=='fit':finish();sys.exit(0)


def features(m,r):
    mm=m[:,window];rr=r[:,window]
    out=[]
    j=np.argmax(abs(mm),axis=1);ix=np.arange(len(mm))
    peaks=np.c_[abs(mm[ix,j]),abs(rr).max(1),abs(rr[ix,j])]
    for h in (mm,rr):
        ave=h.mean(1)
        out.extend([ave,h.std(1),abs(h).max(1),*np.quantile(h,[.1,.9],axis=1),np.diff(h,axis=1).std(1)])
        y=h-ave[:,None];p=np.fft.rfft(y,norm='forward',axis=1)
        e=2*abs(p)**2;e[:,0]*=.5
        freq=np.fft.rfftfreq(h.shape[-1],step)
        boundaries=np.searchsorted(freq,[0.,.1,.2,.4,.8,2.,10.001])
        assert absmax(e.sum(1)-h.var(1))<1e-8
        for lo,hi in zip(boundaries[:-1],boundaries[1:]):out.append(np.sqrt(e[:,lo:hi].sum(1)))
    out.append(np.mean((mm-mm.mean(1)[:,None])*(rr-rr.mean(1)[:,None]),1)/mm.std(1)/rr.std(1))
    return dict(M=peaks[:,:1],MR=peaks[:,:2],MR_sync=peaks,all=np.asarray(out).T)
def fit_summary(aa,q,vv,kind,penal):
    m=aa.mean(0);sigma=aa.std(0);sigma[sigma<1.e-12]=1.
    x=(aa-m)/sigma;y=(vv-m)/sigma
    if kind=='linear':fn=lambda x,y:(x@y.T)/x.shape[1]
    else:
        dist=pdist(x);w=np.median(dist[dist>0])
        fn=lambda u,v:np.exp(-cdist(u,v,'sqeuclidean')/(2*w*w))
    coef=np.linalg.solve(fn(x,x)+penal*len(aa)*np.eye(len(q)),q-q.mean())
    return q.mean()+fn(y,x)@coef
training=features(U[:,0,:,0],X)
target=abs(U[:,1,window,0]).max(1)/training['M'].ravel()-1.
fold=np.array([int(name.split('_')[1])%8 for name in raw['tag']])
assert [int(k['fold'])for k in R('bench/folds')]==list(fold)
for j in range(8):
    assert sorted([s[:3] for s in raw['tag'][fold==j]])==['U20']*4+['U22']*4
grid=R('bench/regularization');trials=[];models={};err=0.
for name,xx in training.items():
    for kind in ['linear','gaussian']:
        met=kind+('' if name=='all'else '_'+name)
        cv=[]
        for pwr in range(-5,4):
            sp=10.**pwr;oof=np.empty_like(target)
            for f in range(8):
                tr=fold!=f
                oof[~tr]=fit_summary(xx[tr],target[tr],xx[~tr],kind,sp)
            mae=np.mean(abs(oof-target))
            reference=next(row for row in grid if row['model']==met and abs(float(row['reg'])/sp-1)<1e-12)
            err=max(err,abs(mae-float(reference['MAE'])))
            trials.append(dict(method=met,penalty=sp,mae=mae,archived=reference['MAE']))
            cv.append((mae,-sp))
        winner=-min(cv)[1];models[met]=(name,kind,winner)
        assert abs(winner/float(next(v['reg']for v in grid if v['model']==met and v['selected']=='1'))-1)<1e-12
table('Regressions.csv',trials)
check('S29b','Foldwise tuning with two wind speeds and eight folds',[len(trials),err],len(trials)==len(grid)==72 and err<1e-8,'Across all 576 refits. Eight optimal penalties match the stored selections')

Ftwo=np.stack([frames(section-section.mean()),Fx],axis=-1)
Ytwo=np.stack([frames(delta[:,:,i]-Dbar[i]) for i in range(2)],axis=-1)
cov=np.einsum('ijkp,ijkq->kpq',Ftwo,Ftwo.conj())
yx=np.einsum('ijkp,ijkq->kpq',Ytwo,Ftwo.conj())
ridge=.001*np.trace(cov,axis1=1,axis2=2).real.mean()/2
B=yx@np.linalg.inv(cov+ridge*np.eye(2))
bc=Dbar-B[0].real@np.array([section.mean(),Xbar])
def matrix(m,r,c):
    sol=np.linalg.inv(np.eye(2)+(1-c)*B)
    ff=(sol@B)[:,0,:]*c
    dc=c*(sol[0].real@bc)[0]
    vv=0
    for h,x in enumerate([m,r]):
        coeff=np.fft.fftshift(np.fft.irfft(ff[:,h]))
        vv+=signal.fftconvolve(x,coeff[None],axes=1)[:,800:8801][:,window]
    return vv+dc
def all_predict(m,r):
    a=features(m,r);base=a['M'].ravel()
    yhat={met:fit_summary(training[name],target,a[name],kind,pen)for met,(name,kind,pen) in models.items()}
    one=forecast(r,1.);mat=matrix(m,r,1.)
    out=[]
    for ell in lengths:
        c=ell/15.;f=forecast(r,c);origin=forecast(r[:1]*0,c)
        old=m[:,window]
        peak=lambda h:abs(old+h).max(1)
        mm=dict(keep=base,ratio=base*(1+c*np.median(target)),matrix=peak(matrix(m,r,c)),matrix_scaled=peak(c*mat))
        for k,mode in enumerate(modes):
            mm[mode]=peak(f[:,k])
            mm[mode+'_scaled']=peak(c*one[:,k])
            mm[['centered','finite_centered'][k]]=peak(f[:,k]+(c-1)*origin[:,k])
        for method,u in yhat.items():mm[method]=base*(1+c*u)
        out.append(mm)
    return {met:np.stack([li[met]for li in out],axis=1)for met in out[0]}
groups={'Fit':(0,32,32,0),'C':(10,9,10,10),'J':(30,24,24,22),'Y':(24,14,19,23),'Z':(32,30,39,27),'W':(19,26,16,19)}
env=read('inputs/paired_records/Environment.csv');seed=[int(li[k])for li in env for k in ('wind_1','wind_2','wave')]
assert len(set(seed))==len(seed)==1473 and len({v['wind_sha256']for v in env})==491
for group,v in groups.items():
    counts=[sum((q['role'],float(q['U_mps']),float(q['Hs_m']))==(group,w,h) for q in env)for w,h in product([20,22],[4,5])]
    assert tuple(counts)==v
assert all(float(q['Tp_s'])==float(q['Hs_m'])+5 for q in env)
check('T02 S1','Wind identities, random inputs and cell allocations',[len(env),len(seed)],sum(map(sum,groups.values()))==len(env)==491,'All 24 allocation cells and two wind and one wave seeds per realisation')

records=R('bench/store');guards={r['name']:r for r in R('bench/calibration')}
scores={(r['cohort'],r['method'],r['policy']):r for r in R('bench/scores')}
def bounds(pred,scale,L,H):
    z=(pred-cut)/scale
    lo=np.maximum(np.where(L<=cut,z,0.),np.where(H>=cut,-z,0.)).clip(0.,None).max(1)
    hi=np.minimum(np.where(L<=cut-width,-z,np.inf),np.where(H>=cut+width,z,np.inf)).min(1)
    return lo,hi
def integer(x):return x.astype(np.int64)
def dec(z,q):return integer(z>q)-integer(z< -q)
def fraction(a,b):
    return Fraction(sum(math.comb(a+b,j)for j in range(a,a+b+1)),2**(a+b))
def lb(a,b,n):
    return (betaincinv(a,n-a+1,.0125)if a else 0.)-(betaincinv(b+1,n-b,.9875)if b<n else 1.)
assert fraction(0,0)==1 and lb(0,3,3)==-1.
assert list(dec(np.array([-.5,-.4,0,.4,.5]),.4))==[-1,0,0,0,1]
small=args.scope=='small'
peaktab=[];comp=[];cal=[];tails=[];ties=[]
for group,n_eff in [(q,sum(groups[q])) for q in 'CJYZW']:
    payload=read_np(f'inputs/paired_records/{group}.npz')
    n=min(3,n_eff) if small else n_eff
    m=payload['section_Nm'][:n]/1e6;r=payload['reaction_Nm'][:n]/1e6
    ref=payload['reference_MNm'][:n]
    tags=list(payload['tag'][:n]);kk=np.arange(n)
    assert m.shape==r.shape==(n,8001) and np.array_equal(payload['length_m'],lengths)
    assert [li['tag']for li in env if li['role']==group][:n]==tags
    assert np.isfinite(m).all()and np.isfinite(r).all()and np.isfinite(ref).all()
    A=abs(m[:,window]);D=abs(r[:,window]);first=A.argmax(1)
    old=A.max(1);peak=D.max(1);sync=D[kk,first]
    scaled=old[:,None]*lengths/15.
    L,H=ref.min(-1),ref.max(-1)
    low=integer(H>=cut+width)-integer(H<cut);up=integer(L>cut)-integer(L<=cut-width)
    if group=='W':
        direct_pred=np.stack([np.max(abs(m[:,None,window]+forecast(r,ell/15.)),axis=2)for ell in lengths],1)
        e=absmax(direct_pred-payload['forecast_MNm'][:n])
        check('W','Recompute the two peaks for retrieval on standard-grid paths',[n,e],e<2e-8 and ref.shape[-1]==1,'No joint-reference decision assigned to W. Peak tolerance 2e-8 MN m')
        truth=read_np('inputs/paired_records/W_standard.npz')
        assert list(truth['tag'][:n])==tags and np.array_equal(truth['length_m'],lengths)
        traces=truth['changed_Nm'][:n]
        assert absmax(abs(traces).max(-1)/1e6-ref[:,:,0])<1e-9
        lists={(u['tag'],float(u['ell']),u['method']):u for u in R('timing/inspections')if u['style']=='top' and u['budget']=='5'}
        miss=np.zeros((n,3),bool);orders=['old',*modes]
        for j,ell in enumerate(lengths):
            wave=m[:,None,window]+forecast(r,ell/15.)
            ranks=np.argsort(-abs(np.concatenate([m[:,None,window],wave],1)),axis=2,kind='stable')[:,:,:5]
            for i,tag in enumerate(tags):
                for h,met in enumerate(orders):
                    li=lists[tag,ell,met];ids=ranks[i,h]
                    assert np.array_equal(ids,np.fromstring(li['indices'],sep=' ',dtype=int)),(tag,ell,met)
                    obs=traces[i,j,ids]
                    assert np.array_equal(obs,np.fromstring(li['values_Nm'],sep=' ')),(tag,ell,met)
                    missed=any(abs(traces[i,j]).max()>=v*1e6 and abs(obs).max()<v*1e6 for v in [230,241.5])
                    assert int(missed)==int(li['miss'])
                    miss[i,h]|=missed
        if not small:
            cohort=R('timing/primary')[0]
            eligible=ref[:,:,0].max(1)>=cut
            old_fail=miss[:,0];either=miss[:,1:].any(1)
            assert not np.any((old_fail|either)&~eligible)
            counts=[eligible.sum(),old_fail.sum(),either.sum(),(old_fail&~either).sum(),(~old_fail&either).sum()]
            assert list(map(int,counts))==[int(cohort[j])for j in ['eligible','original','either','a','b']]
            check('W times','Independent rankings and actual changed response values',[n*4*3*5,*map(int,counts)],len(lists)==n*4*4,'Exact agreement on every selected time, signed reading and miss for each of three rankings')
        break
    pred=all_predict(m,r)
    assert len(pred)==18
    rows={(q['method'],q['tag'],float(q['ell'])):q for q in records if q['cohort']==group}
    assert len(rows)==n_eff*18*4
    locked={};bad_f={};actions={}
    for met,y in pred.items():
        saved=np.array([[float(rows[met,i,e]['forecast'])for e in lengths]for i in tags]);locked[met]=saved
        discrepancy=absmax(y-saved)
        if discrepancy>=2e-8:raise AssertionError((group,met,discrepancy))
        if met in modes:assert absmax(saved-payload['forecast_MNm'][:n,:,modes.index(met)])<1e-10
        err=np.maximum(abs(L-saved),abs(H-saved));sumrow=scores[group,met,'none']
        peaktab.append(dict(group=group,method=met,n=n,peaks=y.size,error=discrepancy,mae=err.mean(),p95=np.quantile(err,.95)))
        if small:continue
        assert abs(err.mean()-float(sumrow['MAE_worst']))<1.e-9 and abs(np.quantile(err,.95)-float(sumrow['q95_worst']))<1.e-9
        if group=='C':
            ll,uu=bounds(saved,scaled,L,H);lo=ll.max();hi=uu.min();v=guards[met]
            assert lo==float(v['left']) and hi==float(v['right']) and sorted(ll)[37]==float(v['decision'])
            assert (lo<hi)==bool(v['joint'])
            if lo<hi:assert lo==float(v['joint'])
            cal.append(dict(method=met,left=lo,right=hi,rank38=sorted(ll)[37],active=tags[ll.argmax()],limiting=tags[uu.argmin()],feasible=int(lo<hi)))
        z=(saved-cut)/scaled
        for pol in ['none','decision','joint']:
            spec=guards[met][pol];sc=scores[group,met,pol]
            if not spec:assert sc['available']=='0';continue
            q=float(spec);act=dec(z,q);bad=(act<low)|(act>up);failed=bad.any(1)
            assert int(bad.sum())==int(sc['bad']) and failed.sum()==int(sc['bad_paths']) and np.count_nonzero(act)==int(sc['answer']),(group,met,pol)
            if met in modes and pol=='joint':
                actions[met]=act;bad_f[met]=failed
                for i,j in zip(*np.where(abs(z)==q)):
                    assert group=='C' and act[i,j]==0
                    ties.append(dict(cohort=group,method=met,tag=tags[i],ell=lengths[j],z=z[i,j],q=q,action=int(act[i,j])))
    print('replayed',group,n,max(v['error']for v in peaktab if v['group']==group),flush=True)
    if small:continue

    stored=R(group+'/signals')
    def vals(rows,col,dtype=float):return np.array([dtype(z[col])for z in rows])
    assert list(vals(stored,'tag',str))==tags
    for col,refval in [('M',old),('R',peak),('R_at_M',sync),('Mtime',120+first*step)]:
        assert absmax(vals(stored,col)-refval)<1.e-9
    stored=R(group+'/obligations')
    for col,refval in [('lo',L),('hi',H),('lower',low),('upper',up),('standard',ref[...,0]),('refined',ref[...,1]),('native',ref[...,2])]:
        assert absmax(vals(stored,col).reshape(n,4)-refval)<1.e-9
    decisions=R(group+'/decisions')
    for method in modes:
        t={(r['tag'],float(r['ell'])):r for r in decisions if r['method']==method}
        assert np.array_equal(actions[method],np.array([[int(t[x,e]['action'])for e in lengths]for x in tags]))
    cells=np.array([(float(q['U_mps']),float(q['Hs_m'])) for q in env if q['role']==group])
    same=(cells[:,None,:]==cells[None,:,:]).all(2)
    lower_M=old[:,None]<=old
    lower_R=peak[:,None]<=peak
    lower_S=sync[:,None]<=sync
    classes={'M':lower_M,'MR':lower_M&lower_R,'MR_UH':lower_M&lower_R&same,'MR_UH_sync':lower_M&lower_R&same&lower_S}
    ledger=R(group+'/ladder');front=R(group+'/frontier');witness=R(group+'/witnesses')
    active={mode:True for mode in modes}
    for co,po in classes.items():
        viol=po&(low[:,None,:]>up[None,:,:]).any(2)
        edges=np.triu(viol|viol.T)
        ii,jj=np.where(po)
        for met in modes:
            mode=lambda q:q['scheme']==co and q['method']==met
            winner=next(filter(mode,ledger))
            assert int(winner['edges'])==int(edges.sum()) and int(winner['self_edges'])==int(np.trace(edges))
            assert int(winner['fail'])==int(bad_f[met].sum())
            post=[k for k in front if mode(k)]
            a_b=[(int(k['a']),int(k['b'])) for k in post]
            assert len(set(a_b))==len(post)
            for ai,bi in a_b:assert not any(aj<=ai and bj>=bi and (ai,bi)!=(aj,bj)for aj,bj in a_b)
            for k in post:
                a1=int(k['a']);b1=int(k['b'])
                wt=[r for r in witness if mode(r) and int(r['a'])==a1 and int(r['b'])==b1]
                ix={r['tag']:r for r in wt}
                assert len(ix)==len(wt)==n
                act=np.array([[int(i) for i in ix[tag]['ordered'].split()] for tag in tags])
                assert act.shape==(n,4)and absmax(act)<=1 and np.all(act[ii]<=act[jj])
                bad_g=((act<low)|(act>up)).any(1)
                assert bad_g.sum()==int(k['g_fail'])
                assert int(np.count_nonzero(bad_g&~bad_f[met]))==a1 and int(np.count_nonzero(bad_f[met]&~bad_g))==b1

                order=po&~bad_g[:,None]
                ext=np.max(np.where(order[:,:,None],low[:,None,:],-1),axis=0)
                assert np.all(ext[ii]<=ext[jj]) and np.all(ext[~bad_g]>=low[~bad_g]) and np.all(ext[~bad_g]<=up[~bad_g])
                assert np.all(bad_g|~((ext>up)|(ext<low)).any(1))
                p=fraction(a1,b1)
                assert p==Fraction(int(k['p_num']),int(k['p_den']))
                lower=lb(a1,b1,n);assert abs(lower-float(k['lower']))<1e-10
                tails.append(dict(group=group,method=met,scheme=co,a=a1,b=b1,p_exact=str(p),lower=lower,paths=n))
            m0=min(aa-bb for aa,bb in a_b)+int(bad_f[met].sum())
            px=max(fraction(*point) for point in a_b);bx=min(lb(*point,n)for point in a_b)
            assert m0==int(winner['g_min']) and px==Fraction(int(winner['p_num']),int(winner['p_den'])) and abs(bx-float(winner['lower']))<1e-10
            if group=='Z':
                assert int(winner['gate_open'])==int(active[met])
                active[met]=active[met] and px<=Fraction(1,40)
                assert int(winner['pass_step'])==int(active[met])
            comp.append(dict(group=group,method=met,scheme=co,edges=edges.sum(),levels=len(post),ordered_min=m0,predictor_fail=bad_f[met].sum(),max_tail=str(px),lower=bx))
    print('order',group,len(ledger),len(front),len(witness),flush=True)
table('Predictors.csv',peaktab)
if small:
    check('sample','Three paths from each cohort',len(peaktab),len(peaktab)==72,'Every method and length with joint readings plus the two W forecasts')
else:
    assert len(cal)==18 and len(ties)==2 and {r['tag']for r in ties}=={'jc016','jc032'}
    table('Equality.csv',ties);table('Calibration.csv',cal);table('Order.csv',comp);table('Counts.csv',tails)
    check('S29','Peak forecasts for 18 matched methods',[sum(k['peaks']for k in peaktab),max(k['error']for k in peaktab)],sum(k['peaks']for k in peaktab)==24984,'All peak errors smaller than 2e-8 MN m. All averages and empirical 95th percentiles within 1e-9 MN m using the original stored peaks')
    check('17','Three calibration policies and exact ties',[len(cal),sum(k['feasible']for k in cal),len(ties)],sum(k['feasible']for k in cal)==5,'Exact agreement on feasible widths, classifications, deferrals and failure counts')
    check('18 19','Weak order, constructive assignments, paired counts and gatekeeping',[len(comp),len(tails),sum(k['paths']for k in tails)],len(comp)==32,'All stored witnesses. Fractions exact, lower endpoints within 1e-10. Enumeration completeness tested separately')
    ex=next(x for x in comp if x['group']=='Y' and x['method']=='spectrum'and x['scheme']=='M')
    assert ex['ordered_min']==18 and ex['max_tail']==str(fraction(18,3)) and fraction(18,3)>fraction(15,1)
    check('S30d','Paired tail probabilities on Y',[str(fraction(15,1)),str(fraction(18,3))],ex['predictor_fail']==4,'One-peak class, spectral predictor. Least failures and largest tail attained by distinct rules')

if not small:

    catalog={'S28':'Figure_S109','S29':'Figure_S114','S30':'Figure_27','S31':'Figure_S64','S32':'Figure_S67','S33':'Figure_S110'}
    def panel(key,suffix):return read('plot_data/'+catalog[key]+'/'+suffix+'.csv')
    ny=panel('S28','a')
    grid_fr=np.array([float(v['f_Hz'])for v in ny])


    response=np.polynomial.polynomial.polyval(np.exp(2j*np.pi*grid_fr*.2),G[:,1])
    for k0 in range(0,len(response),97):assert abs(response[k0].conjugate()-law(grid_fr[k0]))<1.e-10
    traced=np.array([complex(float(q['re']),float(q['im']))for q in ny])
    report=[absmax(response-traced)]
    assert report[0]<1e-10
    for j in ['b','c']:
        data=panel('S28',j)
        assert all(abs(float(q['spectral_radius'])-poles[float(q['ell_m'])])<1e-8 for q in data)
        assert len(data)==(10 if j=='b' else 9)
    data=panel('S28','d')
    assert len(data)==801
    report.append(absmax(bands-np.array([float(q['min_modulus'])for q in data])))
    check('S28a–d','Complex response and stability ordinate errors',report,report[1]<1e-11,'Direct polynomial values within 1e-10 and denominator within 1e-11')
    for s0,kind in [('a','linear'),('b','gaussian')]:
        d=panel('S29',s0)
        assert len(d)==36 and all(q['model'].startswith(kind)and q in grid for q in d)
    for s0 in ['c','e','f']:
        for line in panel('S29',s0):
            row=scores['Z',line['method'],line['policy']]
            assert all(row[k]==v for k,v in line.items()if k in row)
    assert all(guards[v['name']]==v for v in panel('S29','d'))
    check('S29a–f','Regressor, width and decision rows on the display',sum(len(panel('S29',j))for j in 'abcdef'),True,'Source fields for all plotted penalties, predictions, widths and policy counts')
    group='Y';four=panel('S30','a');all_y=R('Y/signals')
    assert len(four)==4 and all(x in all_y for x in four)
    y_req=R('Y/obligations')
    assert all(li in y_req for li in panel('S30','b'))
    by={(u['tag'],float(u['ell'])):u for u in y_req}
    actual=set()
    for s1,s2 in product(four,repeat=2):
        if float(s1['M'])>float(s2['M']):continue
        for e in lengths:
            if int(by[s1['tag'],e]['lower'])<=int(by[s2['tag'],e]['upper']):continue
            actual.add(('M',s1['tag'],s2['tag'],e))
            if float(s1['R'])>float(s2['R']):continue
            actual.add(('MR',s1['tag'],s2['tag'],e))
            if (s1['U'],s1['H'])==(s2['U'],s2['H']):actual.add(('MR_UH',s1['tag'],s2['tag'],e))
    assert actual=={(li['scheme'],li['first'],li['last'],float(li['ell']))for li in panel('S30','c')}
    assert all(v in R('Y/frontier')for v in panel('S30','d'))
    check('S30','Four paths, three orders, four requests, two distinct extrema',len(actual),True,'The displayed pair set and restraint labels are exact')

    j_data=sorted(R('J/signals'),key=lambda t:float(t['M']))
    assert len({q['M']for q in j_data})==len(j_data)==100
    rank={q['tag']:j+1 for j,q in enumerate(j_data)}
    req={(q['tag'],float(q['ell'])):q for q in R('J/obligations')}
    def one_peak(ells):


        states={(-1,)*len(ells):(0,0,0)}
        for j,x in enumerate(j_data):
            target=[req[x['tag'],e]for e in ells];bit=1<<j
            lo=[int(q['lower']) for q in target];hi=[int(q['upper'])for q in target]
            nxt=states.copy()
            for key,(num,union,shared)in states.items():
                z=tuple(max(v,u)for v,u in zip(key,lo))
                if any(v>u for v,u in zip(z,hi)):continue
                old=nxt.get(z,(-1,0,0))
                if num+1>old[0]:nxt[z]=(num+1,union|bit,shared|bit)
                elif num+1==old[0]:nxt[z]=(num+1,union|bit|old[1],(shared|bit)&old[2])
            states=nxt
        mx=max(s[0] for s in states.values());ev=[s for s in states.values()if s[0]==mx]
        return 100-mx,functools.reduce(int.__or__,[u[1]for u in ev]),functools.reduce(int.__and__,[u[2]for u in ev])
    import functools
    detail=panel('S31','c_patterns');fronts=[]
    for row in panel('S31','c'):
        e=list(map(float,row['supports'].split()))
        mn,can,must=one_peak(e);forced=100-can.bit_count()
        assert mn==int(row['minimum']) and forced==int(row['always'])
        captions=[k for k in detail if k['supports']==row['supports']]
        assert len(captions)==100
        for k in captions:
            bit=1<<(rank[k['tag']]-1)
            assert (k['failed']=='none')==bool(must&bit)and (k['failed']=='all')==(not bool(can&bit)),k
        fronts.append(dict(supports=row['supports'],minimum=mn,forced=forced,never=must.bit_count()))
    table('Subsets.csv',fronts)
    disjoint=panel('S31','a');assert panel('S31','b')==disjoint
    pairs={(r['first'],r['last'])for r in disjoint}
    assert len(pairs)==23 and len(set(k for edge in pairs for k in edge))==46
    conflicts=set()
    for s1,s2 in product(rank,repeat=2):
        if rank[s1]>=rank[s2]:continue
        if any(int(req[s1,e]['lower'])>int(req[s2,e]['upper'])for e in lengths):conflicts.add((s1,s2))
    assert len(conflicts)==255 and pairs<=conflicts
    assert conflicts=={(r['first'],r['last'])for r in panel('S31','d')}
    for row in panel('S31','d')+disjoint:
        t1=row['first'];t2=row['last'];ell=float(row['ell'])
        assert int(req[t1,ell]['lower'])>int(req[t2,ell]['upper'])
        if 'rank_1'in row:assert int(row['rank_1'])==rank[t1] and int(row['rank_2'])==rank[t2]
        for id0,tag in enumerate([t1,t2],1):
            y=req[tag,ell]
            for f1,f2 in [('old','old'),('L','lo'),('H','hi')]:assert abs(float(row[f1+str(id0)])-float(y[f2]))<1e-9
    check('S31','Independent single-peak prefix recurrence on J',[len(fronts),len(detail),len(pairs),len(conflicts)],len(fronts)==15,'All 15 subsets, forced failure and possible success of each path, 23 disjoint pairs and 255 distinct conflicts')
    for line in panel('S32','a')+panel('S32','b'):
        q=req[line['tag'],30.]
        for f1,f2 in [('old','old'),('L','lo'),('H','hi'),('least','lower'),('greatest','upper')]:
            assert float(line[f1])==float(q[f2])
    assert {(int(u['small']),int(u['big']))for u in panel('S32','c')}=={(i,j)for i,j in product([-1,0,1],repeat=2)if i<=j}
    assert all((u['peak_error']!=u['forecast_error'])==bool(int(u['discordant']))for u in panel('S32','d'))
    check('S32','J015 and J009, permitted transitions and paired truth table',[2,6,4],True,'The input pair has reversed action requirements at 30 m')


    @functools.lru_cache(None)
    def rejection(n):
        tr=np.arange(n+1)
        cutoff=stats.binom.isf(.025,tr,.5)+1
        for j,r in enumerate(cutoff):
            r=int(r)
            assert fraction(r-1,j-r+1)>Fraction(1,40)
            if r<=j:assert fraction(r,j-r)<=Fraction(1,40)
        return cutoff
    def fixed_power(n,p,e):
        m=np.arange(n+1)
        return float(stats.binom.pmf(m,n,p+e)@stats.binom.sf(rejection(n)-1,m,p/(p+e)))
    @functools.lru_cache(None)
    def conditional_min(t,strata):


        if not t:return np.ones(1)
        hist=np.zeros(1+t//2)
        u=np.arange(t+1)
        if strata==1:np.add.at(hist,np.minimum(u,t-u),stats.binom.pmf(u,t,.5))
        else:
            for j,w in enumerate(stats.binom.pmf(u,t,1/strata)):
                tmp=np.convolve(conditional_min(j,1),conditional_min(t-j,strata-1))
                hist[:len(tmp)]+=w*tmp
        assert abs(hist.sum()-1)<1.e-12
        return hist
    def class_power(n,strata,p,e):
        total=0.
        for t,wt in enumerate(stats.binom.pmf(np.arange(n+1),n,2*p)):
            hist=conditional_min(t,strata);a=np.arange(len(hist))[:,None];b=np.arange(n-t+1)[None,:]
            mask=a>=rejection(n)[a+b]
            total+=wt*(hist@mask@stats.binom.pmf(b.ravel(),n-t,e/(1-2*p)))
        return total
    log=[];errpower=0
    for j in 'abcd':
        for row in panel('S33',j):
            n=int(row['n']);dcts={'panel':j,'n':n}
            if j in 'ab':
                p,e=float(row['competitor_only']),float(row['wave_only'])
                dd=abs(fixed_power(n,p,e)-float(row['probability']))
                assert abs(p/(p+e)-float(row['win_given_discordance']))<1.e-13
            else:
                u=int(row['strata']);p=float(row['minimum_risk']);e=float(row['wave_risk'])
                z=class_power(n,u,p,e)
                assert z<fixed_power(n,p,e)+1.e-13
                dd=max(abs(z-float(row['whole_class'])),abs(fixed_power(n,p,e)-float(row['fixed'])))
                dcts.update(strata=u,computed_class=z)
            errpower=max(errpower,dd)
            log.append(dict(panel=j,n=n,comparator=p,predictor=e,strata=dcts.get('strata',''),class_power=dcts.get('computed_class',''),absolute_error=dd))
    table('Rejection.csv',log)
    check('S33','Fixed rule and infimum over a class, conditional-probability recurrence',[len(log),errpower],errpower<1e-11,'All plotted configurations compared with exact rational values within 1e-11')
finish()

