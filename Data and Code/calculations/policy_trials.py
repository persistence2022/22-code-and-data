import sys,argparse,math,itertools,time
from pathlib import Path
from functools import lru_cache
from sampling_policy import Rule
from check_schedule import SCHEMES
from phase_beam import transfer,boundary,maps,L,port
from common import OUT,table,save_json,read_json,utc,np
from schedule_cover import basis
from numpy.linalg import norm
from scipy.optimize import minimize_scalar
FREQ=(3/26,3/13)
SIGNS=['low','defer','high']
LOC=[.88,.9,.95,.99999,1.,1.00001,1.05,1.1,1.12]
SIZES=['0.00418','0.00465','0.005','0.00505','0.00522','0.00535']
SEED=92741322
def vec(x):return np.stack((x.real,x.imag),axis=-1).ravel()
def pair(x):return np.array([x[0]+1j*x[1],x[2]+1j*x[3]])
def peaktime(c):

    a,b=c
    if abs(a)+abs(b)<1.e-18:return 0.,0.,0.
    ro=np.roots([2*b,a,0,-a.conjugate(),-2*b.conjugate()])
    good=ro[abs(abs(ro)-1)<1.e-5];assert len(good)>=2
    theta=np.angle(good)%(2*np.pi)
    fun=lambda s:np.real(a*np.exp(1j*s)+b*np.exp(2j*s))
    v=fun(theta);ix=np.argmax(abs(v))
    h=2*np.pi/1024
    t=np.arange(1024)*h
    q=fun(t)
    maxloc=np.where((abs(q)>=abs(np.roll(q,1)))&(abs(q)>=abs(np.roll(q,-1))))[0]
    chk=max(-minimize_scalar(lambda q:-abs(fun(q)),bounds=(t[k]-h,t[k]+h),method='bounded',
                options={'xatol':1.e-13}).fun for k in maxloc)
    delta=float(abs(chk-abs(v[ix])))
    assert delta<5.e-10
    return float(abs(v[ix])),float(theta[ix]),delta
def maps0(f):return maps(f)[0][:2,4:6]
def inputs(section,reaction):
    return np.array([np.linalg.solve(maps0(f),[a,b])for f,a,b in zip(FREQ,section,reaction)])
def changed(section,reaction,ell):
    return section+reaction*np.array([transfer(f,ell) for f in FREQ])
def make_case(rng,idx,level):

    fixed=[22.5,30.][idx%2]
    if idx in (0,1):
        m=np.array([0j,complex(level) if idx==0 else 1j*level])
        r=np.zeros(2,dtype=complex)
        if norm(inputs(m,r))<=1:return m,r,fixed
    for _ in range(500):
        r=rng.normal(size=4);r=pair(r)*rng.uniform(.01,.3)/norm(r)
        m=pair(rng.normal(size=4))*np.array([.22,.48])
        c=changed(m,r,fixed)
        p=peaktime(c)[0]
        if p<.08:continue
        z=level/p
        m,r=m*z,r*z
        if norm(inputs(m,r))<.99:return m,r,fixed
    raise ArithmeticError('Failed to construct a feasible load')
def checks(action,peak):
    if action=='low':return peak<1
    if action=='high':return peak>1
    return .9<peak<1.1
def unit():
    for p,want in [(.9,[1,0,0]),(.95,[1,1,0]),(1,[0,1,0]),(1.05,[0,1,1]),(1.1,[0,0,1])]:
        assert [checks(v,p)for v in SIGNS]==want
    for a,b,expect in [(0,1.,1.),(1j,0,1.),(1.,1.,2.),(0,0,0),(1,1j,None)]:
        q=peaktime([a,b])
        if expect is not None:assert abs(q[0]-expect)<1.e-11
    return dict(endpoints=5,analytic_peaks=4)
def experiment(dest,trial=False):
    out=dest/'calculations/sampling'
    summary=dict(start=utc(),trial=trial,seed=SEED,unit=unit())
    tic=time.perf_counter()
    rng=np.random.default_rng(SEED)
    cases=[];results=[];series=[];wcase=None
    G=basis(np.arange(520))
    for i in range(3 if trial else 10):
        for j,level in enumerate(LOC):
            if trial and j not in (1,4,7):continue
            m,r,fix=make_case(rng,i,level)
            load=inputs(m,r);idn=f't{i+1:02d}_{j+1:02d}'
            assert norm(load)<=1
            peaks={}
            for ell in L:
                p=changed(m,r,ell)
                ref=np.array([boundary(f,ell)[0][4:6]@u for f,u in zip(FREQ,load)])
                assert max(abs(p-ref))<1.e-10
                cont,theta,diff=peaktime(p)
                discrete=np.max(abs(G@vec(p)))
                assert discrete<=cont+1.e-10
                if ell==fix:assert abs(cont-level)<1.e-10
                peaks[ell]=[cont,discrete]
                cases.append(dict(case=idn,anchor_m=fix,set_MNm=level,ell_m=ell,m1_re=m[0].real,m1_im=m[0].imag,
                      m2_re=m[1].real,m2_im=m[1].imag,r1_re=r[0].real,r1_im=r[0].imag,r2_re=r[1].real,r2_im=r[1].imag,
                      load_norm=norm(load),p1_re=p[0].real,p1_im=p[0].imag,p2_re=p[1].real,p2_im=p[1].imag,
                      peak_cont_MNm=cont,peak_clock_MNm=discrete,peak_rad=theta,diff_MNm=diff,
                      direct_error=float(max(abs(p-ref)))))
            for name,eta in zip(SCHEMES,SIZES):
                if trial and name not in ['four','six']:continue
                rule=Rule(dest,name)
                ticks=rule.ticks
                truth=basis(np.array(ticks)*3)@vec(r)


                sgn=np.where((np.arange(len(ticks))+j)%2,1.,-1.)
                if i==0:sgn*=0.
                elif i==1:sgn[:]=1.
                elif i>=3 and i%2:sgn=rng.uniform(-1.,1.,size=len(ticks))
                elif i>=3:sgn=rng.choice([-1.,1.],size=len(ticks))
                obs=truth+float(eta)*sgn*(1-1.e-8)
                z=[format(y,'.16g') for y in obs]
                M=[format(y,'.17g') for y in vec(m)]
                err=max(abs(np.array(z,float)-truth))
                assert err<=float(eta)
                krec=dict(case=idn,schedule=name,eta_MNm=eta,max_error_MNm=err,
                        ticks_50ms=' '.join(map(str,ticks)),section_MNm=' '.join(M),reaction_MNm=' '.join(z))
                series.append(krec)
                for c,target in enumerate(('continuous','clock')):
                    info=rule.score(M,z,eta,target)
                    for row in info:
                        ell=float(row['ell_m'])
                        peak=peaks[ell][c]

                        if ell==fix and c==0:peak=level
                        if i<2 and abs(peak-level)<1.e-12:peak=level
                        assert float(row['lower_MNm'])-1.e-11<=peak<=float(row['upper_MNm'])+1.e-11
                        assert checks(row['action'],peak)
                        results.append(dict(case=idn,schedule=name,eta_MNm=eta,target=target,reference_MNm=peak,**row))
                    if name=='six'and i==2 and j==4 and c==0:
                        wcase=dict(schedule=name,ticks_50ms=list(ticks),eta_MNm=eta,section_MNm=M,reaction_MNm=z,target=target)
                        save_json(out/'decision_input.json',wcase)
                        save_json(out/'decision_output.json',info)
        print('Case block',i+1,len(results),flush=True)
    assert wcase is not None
    table(out/'physical_cases.csv',cases);table(out/'action_inputs.csv',series)
    table(out/'action_check.csv',results)
    summary.update(finish=utc(),support_cases=len(cases),measurements=len(series),actions=len(results),
            counts={k:sum(t['action']==k for t in results)for k in SIGNS},max_time_check=max(v['diff_MNm']for v in cases),
            max_direct=max(v['direct_error']for v in cases),seconds=time.perf_counter()-tic)
    save_json(out/'policy_checks.json',summary);print(summary)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--trial',action='store_true');p.add_argument('--results',type=Path,default=OUT)
    args=p.parse_args()
    experiment(args.results,args.trial)

