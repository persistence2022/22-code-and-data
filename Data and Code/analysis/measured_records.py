from pathlib import Path
import argparse,csv,hashlib,io,json,os,re,sys,time,zipfile
from itertools import product,permutations,groupby
from collections import defaultdict,Counter
import numpy as np
from scipy import signal
from scipy.io import loadmat
from scipy.fft import rfft,irfft,rfftfreq

HERE=Path(__file__).resolve().parents[1]
proof=[];source={}
def digest(path):
    with path.open('rb') as file:return hashlib.file_digest(file,'sha256').hexdigest()
def csvdata(path):
    with path.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def table(group):
    return csvdata(HERE/'results'/(group+'.csv'))
def original(key):
    item=BASE/key
    if key not in source:
        source[key]=digest(item)
        if inventory and inventory[key]!=source[key]:raise ValueError('Source mismatch '+key)
    return item
def compare(test,x,y,eps=1e-8):
    a,b=np.asarray(x,dtype=float),np.asarray(y,dtype=float)
    assert a.shape==b.shape and np.isfinite(a).all()and np.isfinite(b).all()
    err=float(np.max(np.abs(a-b)))
    if err>eps:raise AssertionError((test,err,a.ravel()[:6],b.ravel()[:6]))
    proof.append(dict(test=test,comparisons=a.size,max_abs_difference=err,absolute_tolerance=eps))
    print(test,len(a.ravel()),err,flush=True)
def mkcases(label,rows):
    path=FOLDER/(label+'.csv')
    with path.open('w',encoding='utf-8',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
def field():
    import duckdb
    ref={(r['case'],r['scheme'],int(r['budget'])):r for r in table('calculations/field/budgets')}
    addr=[(i,j)for i in (17,19)for j in (165,255)]
    columns=['MP_FBG_LATmin0%d_DEG%d_0 [microstrain]'%v for v in addr]
    con=duckdb.connect(':memory:',config={'threads':1,'autoinstall_known_extensions':False,'autoload_known_extensions':False})
    observed=[];stored=[];detail=[]
    for state in ['P','R']:
        path=original('field/raw/Norther/NRT_WTG_'+state+'.parquet.gz')
        q=con.read_parquet(str(path)).project('epoch_ns(__index_level_0__) AS ns,'+','.join('"'+l+'"'for l in columns)).order('ns').fetchnumpy()
        values=np.array([np.ma.asarray(q[l]).filled(np.nan)for l in columns])
        defined=np.isfinite(values);assert np.array_equal(defined,np.broadcast_to(defined[0],defined.shape))
        mask=defined[0];assert len(mask)==1008000 and mask.sum()==840000
        assert np.all(np.diff(q['ns'][mask])==10000000)
        strain=np.abs(values[:,mask].reshape(4,14,60000))
        for ix,iy in product(range(4),repeat=2):
            if addr[ix][0]==addr[iy][0]:continue
            for part in range(14):
                key=state+f'{part+1:02d}_F%d_%d_F%d_%d'%(*addr[ix],*addr[iy])
                x,y=strain[ix,part],strain[iy,part]
                order=np.argsort(-x,kind='stable')
                p=int(order[0]);n=len(x);peak=max(y)
                rule={'neighbours':np.argsort(abs(np.arange(n)-p),kind='stable')[:64],'rank':order[:64]}
                for title,gap in [('sep05',50),('sep2',200),('sep4',400)]:
                    L=[];use=np.ones(n,dtype=bool)
                    for j in order:
                        if use[j]:
                            L.append(j);use[max(0,j-gap+1):j+gap]=False
                            if len(L)==64:break
                    rule[title]=np.asarray(L)
                rolls=np.arange(n)
                for m in ('origin','anchor','neighbours','rank','sep05','sep2','sep4'):

                    for budget in (1,2,4,8,16,32,64):
                        if m in ('origin','anchor'):v=(np.arange(budget)*n//budget+(0 if m=='origin' else p))%n
                        else:v=rule[m][:budget]
                        hit=y[v].max();rec=ref[key,m,budget]
                        current=[hit/peak,int(hit==peak)]
                        cols=['ratio','exact']
                        if budget==8:
                            shifted=np.zeros(n)
                            for j in v:np.maximum(shifted,np.roll(y,-j),out=shifted)
                            lags=[h for h in range(-10,11)if min(v)+h>=0 and max(v)+h<n]
                            minret=min(y[v+h].max()for h in lags)/peak
                            current.extend((shifted.mean()/peak,minret))
                            cols+=['circle_mean','d10_min']
                            detail.append(dict(case=key,scheme=m,retained=current[0],hit=current[1],mean_shift=current[2],minimum=current[3]))
                        observed.extend(current);stored.extend(float(rec[c])for c in cols)
    con.close()
    assert len(detail)==224*7
    compare('WILLOW access, timing shifts and clock displacement',observed,stored,1e-12)
    mkcases('Strain',detail)
def pile():
    prefix="inputs/experiments/ERIES/"
    labels=csvdata(original(prefix+'members.csv'));assert len(labels)==70
    sets=defaultdict(dict)
    with zipfile.ZipFile(original(prefix+'ERIES_xy.zip'))as f:
        for r in labels:
            assert f.getinfo(r['key']).CRC==int(r['crc'])
            raw=np.loadtxt(io.BytesIO(f.read(r['key'])))
            assert raw.shape[1]==2 and np.isfinite(raw).all()
            assert np.max(np.abs(raw[:,0]-np.arange(len(raw))/1000))<=1e-6
            sets[r['state'],r['axis']][r['site'],r['typ']]=raw[:,1].copy()
    assert len(sets)==7
    n=8000;hann=signal.windows.hann(n,sym=False);hann/=hann.sum()
    seconds=np.arange(n)/1000;bad=0;archive={};details=[]
    for (state,axis),group in sets.items():
        size=min(map(len,group.values()))
        for loc in set(l for l,k in group):
            a,b=(group[loc,m]for m in ['raw','acc_conv'])
            count=min(len(a),len(b))
            fit=np.column_stack([a[:30000],np.ones(30000)])
            k,h=np.linalg.lstsq(fit,b[:30000],rcond=None)[0]
            residual=abs(b[:count]-k*a[:count]-h)
            assert max(residual[:size])<1e-6
            faults=np.flatnonzero(residual>max(1e-4,50*max(residual[:30000])))
            if len(faults):
                assert faults[0]==size
                bad+=1
        sites=['1.4' if axis=='e'else'1.3','P5_2.4','P5_4.4']
        data=np.stack([group[l,'acc_conv'][:size]for l in sites],axis=1)
        windows=[];signals=[]
        for j in range(0,size-n+1,2000):
            y=data[j:j+n];u=y[:,0];x=u-u@hann
            power=abs(rfft(x*hann,100000))**2
            q=60+np.argmax(power[60:1551])
            l,m,r=np.log(power[q-1:q+2]+1e-100)
            f=.01*(q+np.clip((l-r)/2/(l+r-2*m),-.5,.5))
            theta=2*np.pi*f*seconds
            z=np.column_stack([np.ones(n),np.cos(theta),np.sin(theta)])
            wt=hann[:,None]*z
            co=np.linalg.solve(wt.T@z,wt.T@y)
            residual=u-z@co[:,0]
            raw=1-sum(hann*residual**2)/sum(hann*x**2)
            def energy(u):return np.sum(abs(rfft(u*hann)[5:125])**2)
            band=1-energy(residual)/energy(x)
            windows.append((f,raw,band));signals.append(co[1]-1j*co[2])
        u=np.array(windows);z=np.array(signals)
        stop=dict(FVAB=13,FVABC=10,FVABCD=6,FVAB_2=13)[state]
        for model in [1,2]:
            for f in range(1,stop+1):
                active=(np.abs(u[:,0]-f)<=.30)&(u[:,model]>=.70)
                hits=[list(g)for is_ok,g in groupby(range(len(u)),key=lambda j:active[j])if is_ok]
                ix=max(hits,key=len,default=[])
                if len(ix)<3:continue
                wave=z[ix];w=abs(wave[:,0])**2
                archive[model,state,axis,f]=(np.average(u[ix,0],weights=w),wave)
    assert bad==12
    used=Counter()
    for (model,state,axis,f),(w,z) in archive.items():
        test=(model,'FVAB',axis,f)
        if state=='FVAB' or test not in archive:continue
        w0,b=archive[test]
        if abs(w-w0)>.10:continue
        place='shaker'if state=='FVAB_2'else'cap'
        used[model,place]+=1
        for colid in [1,2]:
            old,now=b[:,0],z[:,0];depth=z[:,colid]
            p=now*np.vdot(old,b[:,colid])/np.vdot(old,old)
            v=p*np.vdot(p,depth)/np.vdot(p,p)
            rel=lambda a:np.linalg.norm(a)/np.linalg.norm(depth)
            details.append(dict(state=state,axis=axis,nominal=f,site=sites[colid],E=rel(depth-p),W=rel(depth-v),B=rel(v-p)))
    compare("ERIES matched pairs",[used[v]for v in product([1,2],['cap','shaker'])],[0,0,19,10],0)
    code=lambda r:(r['state'],r['axis'],int(r['nominal']),r['site'])
    ref={code(z):z for z in table('pile/error_split')if z['location']=='depth'}
    assert set(ref)=={code(q)for q in details}
    vals=lambda data:[v[c]for v in data for c in ['E','W','B']]
    compare('ERIES depth and orthogonal components',vals(details),vals([ref[code(v)]for v in details]),2e-8)
    mkcases('Pile',details)

def transfer(spectra,inband):
    U=spectra[:,0]
    floor=np.median((np.abs(U)**2).mean(axis=0)[inband])*1.e-4
    return (spectra[:,1:]*U.conj()[:,None,:]).sum(axis=0)/((np.abs(U)**2).sum(axis=0)+len(U)*floor)
def fourier(x,nfft,kind):
    x=signal.detrend(np.asarray(x,dtype=float),axis=-1)
    n=x.shape[-1]
    w=signal.windows.tukey(n,alpha=.02)if kind=='sweep'else signal.windows.hann(n,sym=False)
    return rfft(x*w,nfft)
def predict(u,v,obs,target,h0,h1,nin,hz,low,high,slope):

    f=rfftfreq(2*(len(u)-1),1/hz)
    window=(f>=low)&(f<=high)
    band=np.cos(.5*np.pi*np.clip(np.maximum(low-f,f-high)/slope,0,1))**2
    energy=np.maximum(abs(u)**2,abs(u)*abs(v))
    energy=np.maximum(energy,1e-12*max(np.max(abs(u)),np.max(abs(v)))**2)
    a=band*v*u.conj()/energy;b=band*abs(u)**2/energy
    assert np.max(abs(a*u-b*v))<1.e-11*max(abs(u).max(),abs(v).max())
    y=a*obs;truth=irfft(b*target)
    q=np.sum(abs(h0[:nin])**2,axis=0)
    reg=1e-3*np.median(q[window])
    predicted=(np.sum(y[:nin]*h0[:nin].conj(),axis=0)/(q+reg))
    est=irfft(predicted*h1[nin:])
    old=irfft(y[nin:])
    correction=irfft((h1[nin:]-h0[nin:])*predicted)
    return truth,dict(keep=old,all_rebuild=est,all_update=old+correction,meter_rebuild=irfft(h1[nin:]*(v*b)))
def errors(yh,y):
    peak=lambda a:np.max(abs(a),axis=-1)
    norm=lambda a,b:np.linalg.norm(a-b)/np.linalg.norm(b)
    return norm(yh,y),norm(peak(yh),peak(y))
def compare_states(what,computed):
    reference={(z['state'],z['block'],z['method']):z for z in table(what+'/states')}
    order=lambda z:(z['state'],z['block'],z['method'])
    wanted=[float(reference[order(z)][k])for z in computed for k in ['wave_l2','peak_l2']]
    compare(what+' reconstructed waveform and peak errors',[z[k]for z in computed for k in ['wave_l2','peak_l2']],wanted,1e-9)
    mkcases(what.title(),computed)
def bridge():
    n=65536;fr=rfftfreq(n,1/100)
    def data(k):return np.load(original('inputs/experiments/HBTA/'+k+'.npz'),allow_pickle=False)['data']
    def parameters(tag):
        x=data(tag+'_NM')
        sr=np.stack([x[:,j:j+4096]for j in range(0,x.shape[1]-4095,1024)])
        grid=rfftfreq(4096,.01)
        assert x.shape[0]==74
        h=transfer(rfft((sr-sr.mean(axis=2,keepdims=True))*signal.windows.hann(4096,sym=False)),(grid>=2)&(grid<=38))
        return np.vstack([np.interp(fr,grid,a) for a in h])
    u0=fourier(data('UDS_01_SM'),n,'sweep')
    g0=parameters('UDS_01')
    out=[]
    for s in ['UDS_02']+['DS'+str(i)for i in range(1,9)]:
        v=fourier(data(s+'_SM')[0],n,'sweep')
        g1=parameters(s)
        y=fourier(data(s+'_SM_target'),n,'sweep')
        truth,models=predict(u0[0],v,u0[1:],y,g0,g1,18,100,2,38,1)
        for block,idx in [('local',slice(0,40)),('stress',slice(40,55))]:
            for name,r in models.items():
                ew,ep=errors(r[idx],truth[idx])
                out.append(dict(state=s,block=block,method=name,wave_l2=ew,peak_l2=ep))
    compare_states('bridge',out)
def frame():
    n=8192
    f=rfftfreq(n,1/320)
    with np.load(original('inputs/experiments/Frame/observed.npz'),allow_pickle=False)as original_set:
        fit=fourier(original_set['calibration'],n,'force')
        z=fourier(original_set['old'],n,'force')
        u=fourier(original_set['force'],n,'force')
    with np.load(original('inputs/experiments/Frame/test.npz'),allow_pickle=False)as held:
        unseen=fourier(held['target'],n,'force')
    g=[transfer(v,(f>=20)&(f<=140))for v in fit]
    assert len(g)==17 and unseen.shape[:2]==(16,5)
    out=[];gap=0
    for i in range(17):
        series=defaultdict(list)
        for j in range(5):
            k=j if i else (j+1)%5
            target=unseen[i-1,k] if i else z[k,4]
            actual,pred=predict(z[j,0],u[i,k],z[j,1:],target[None,:],g[0],g[i],3,320,20,140,2)
            if 9<=i<14:gap+=int(abs(pred['meter_rebuild']).max()<abs(actual).max())
            for key,v in pred.items():series[key].append(v[0])
            series['truth'].append(actual[0])
        truth=np.asarray(series.pop('truth'))
        for key,rows in series.items():
            a,b=errors(np.asarray(rows),truth)
            out.append(dict(state='S%02d'%(i+1),block='top',method=key,wave_l2=a,peak_l2=b))
    compare_states('frame',out)
    compare('Gap trials with a low peak after input substitution',[gap],[24],0)

def beams():
    prefix="inputs/experiments/Orion/"
    index=csvdata(original(prefix+"index.csv"))
    tags={};n=262144;fs=25600.
    for r in index:
        q=re.fullmatch(r'b(\d)r(\d)/TimeRandData_(\d+)ms2_AccZ_Fs_(\d+)cNm_P1_Rep(\d)\.mat',r["file"])
        b,f,a,t,i=map(int,q.groups())
        tags[a,t,b,f,i]=r
    assert len(tags)==len({r['sha256']for r in index})==540
    lengths=(8192,32768)
    f=rfftfreq(n,1/fs);keep=(f>=10)&(f<=2000)
    level=np.log1p(.05);width=level/2
    def metric(peak,true):

        diff=np.log(peak/true)
        pts=sorted(set([-level,0.,level,diff-width,diff+width]))
        total=0.
        for lo,hi in zip(pts,pts[1:]):
            h=(lo+hi)/2
            y=1 if h<diff-width else -1 if h>diff+width else 0
            if (y and h*y>=0)or(h<=-level and y!=1)or(h>=level and y!=-1):
                total+=hi-lo
        return total
    def read_cell(a,t):
        data={};base={}
        for key in product((1,2,3),repeat=3):
            obj=tags[(a,t,*key)]
            file=original(prefix+obj['file'])
            assert source[prefix+obj['file']]==obj['sha256']
            y=loadmat(file,simplify_cells=True)['TimeData']
            assert y['N']==n and y['data'].shape==(n,4)
            assert abs(y['time']-np.arange(n)/fs).max()<1e-10
            x=np.asarray(y['data'][:,2:4].T,dtype=float)
            x=x-x.mean(axis=1,keepdims=True)
            spectral=rfft(x);spectral[:,~keep]=0
            raw,vel=irfft(spectral)
            rms=np.linalg.norm(raw)/np.sqrt(n)
            items={0:np.log([np.linalg.norm(vel)/np.sqrt(n)/rms,np.max(np.abs(vel))/rms])}
            for N in lengths:
                section=x.reshape(2,-1,N)
                window=.5-.5*np.cos(2*np.pi*np.arange(N)/(N-1))
                u,v=rfft(section*window)
                items[N]=np.sum(u.conj()*v,axis=0)/np.sum(abs(u)**2,axis=0)
            data[key]=items
            if t!=80:base[key]=(spectral[0,keep].copy(),vel,rms)
        return data,base
    values=defaultdict(list)
    for a in (1,4,8,12):
        old,_=read_cell(a,80)
        for torque in (10,20,30,60):
            fit,base=read_cell(a,torque)
            for key,(u,y,scale) in base.items():
                b,folder,rep=key
                others=[p for p in fit if p[0]!=b]
                blocks=[[p for p in old if p[0]==j and p[1]!=folder and p[2]!=rep]for j in (1,2,3)]
                assert len(others)==18 and all(len(B)==4 for B in blocks)
                assert key not in others
                peak=np.max(abs(y)); norm=np.linalg.norm(y)
                for N in (0,*lengths):
                    mu=np.mean([fit[p][N] for p in others],axis=0)
                    dif=[]
                    for block in blocks:
                        k=block[0][0]
                        other=[p for g in blocks for p in g if p[0]!=k]
                        dif.append(np.mean([old[p][N]for p in block],axis=0)-np.mean([old[p][N]for p in other],axis=0))
                    corrections=[0,*dif,-dif[b-1]]
                    if N==0:
                        req_rms=scale*np.exp(mu[0])
                        for j,v in enumerate(corrections):
                            px=scale*np.exp((mu+v)[1])
                            values[(0,"amplitude",b,j)].append([metric(px,peak),0.])
                        continue
                    grid=rfftfreq(N,1/fs)
                    all_fr=np.vstack([np.interp(f[keep],grid,mu+d) for d in corrections])
                    spectra=np.zeros((5,len(f)),dtype=complex)
                    spectra[:,keep]=u*all_fr
                    est=irfft(spectra)
                    for j,z in enumerate(est):
                        for typ,c in [('raw',z),('equal_rms',z*(req_rms*np.sqrt(n)/np.linalg.norm(z)))]:
                            values[N,typ,b,j].append([metric(np.max(abs(c)),peak),np.linalg.norm(c-y)/norm])
            del base
        print('Beam level',a,flush=True)
    mean={k:np.mean(v,axis=0)for k,v in values.items()}
    assert all(len(z)==144 for z in values.values())
    def average(n,m,perm):
        return np.mean([mean[n,m,k,j]for k,j in enumerate(perm,1)],axis=0)
    checks=[];expect=[];details=[]
    for q in table('orion/controls/permutations'):
        n=int(q['window']);kind=q['mode'];v=average(n,kind,map(int,q['assignment']))
        assert sorted(q['assignment'])==['1','2','3']
        checks.append(v)
        expect.append([float(q['obligation']),float(q['wave_error'] or 0.)])
        details.append(dict(window=n,mode=kind,assignment=q['assignment'],loss=v[0],wave=v[1]if n else ''))
    compare('Orion all assignments at common information',checks,expect,1e-9)
    checks=[];expect=[]
    for q in table('orion/controls/overall'):
        k={'none':[0]*3,'reverse':[4]*3,'identity':[1,2,3],'rotate1':[2,3,1],'rotate2':[3,1,2]}[q['method']]
        v=average(int(q['window']),q['mode'],k)
        checks.append(v);expect.append([float(q['obligation']),float(q['wave_error'] or 0.)])
    compare('Orion baseline, signs, cycles and scaling',checks,expect,1e-9)
    mkcases("Orion",details)

def run():
    global BASE,FOLDER,inventory
    if not __debug__:raise ValueError('Numerical assertions are required.')
    parser=argparse.ArgumentParser()
    parser.add_argument('--data',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--cases',nargs='+',choices=['field','pile','bridge','frame','beams'],default=['field','pile','frame','bridge','beams'])
    arg=parser.parse_args()
    BASE=arg.data.resolve();FOLDER=arg.out.resolve()
    if any(FOLDER.is_relative_to(p)for p in (BASE,HERE)):raise ValueError('Choose a separate output directory.')
    FOLDER.mkdir(parents=True,exist_ok=False)
    inventory={}
    idx=HERE/'Measurement_files.csv'
    if idx.exists():inventory={r["Relative_file"]:r["SHA256"]for r in csvdata(idx)}
    for name in arg.cases:
        print('Computing',name,flush=True)
        start=time.perf_counter()
        globals()[name]()
        print('Finished',name,round(time.perf_counter()-start,2),flush=True)
        mkcases('Residuals',proof)
        mkcases('Measurement_files',[dict(Relative_file=k,SHA256=v)for k,v in sorted(source.items())])
    print('done',len(proof),sum(x['comparisons']for x in proof))
if __name__=='__main__':run()

