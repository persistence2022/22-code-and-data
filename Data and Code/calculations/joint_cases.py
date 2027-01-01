import argparse
from pathlib import Path
from joint_policy import Joint,uniform,section,possible,output,dot_peak,K,Q
from joint_archive import CHOICES
from policy_trials import FREQ,inputs,peaktime,changed,checks,make_case,vec
from phase_beam import boundary,transfer
from common import table,OUT,utc,digest,save_json,read_json,np
HOME=Path(__file__).resolve().parent
SEED=2260127
def unit():
    assert output(Q('.9'),Q('.999999'))=='low'
    assert output(Q('1.000001'),Q('1.1'))=='high'
    assert output(Q('.900001'),Q('1.099999'))=='defer'
    for v in [('.9','1'),('1','1.1')]:
        try:output(*map(Q,v))
        except ArithmeticError:pass
        else:raise AssertionError('incompatible truth')
    for t in [1,10**9,10**20]:
        x,a=dot_peak([[10,0,1,3],[1,-20,10,-1]],[(2*t,-t,t,t),(t,0,0,-t)],[0,2],5*t)
        assert x==31*t+2 and a==('integer'if t==10**20 else'int64')
    y,s=section([0]*520,1,2080)
    assert y==[0]*2080 and s>0
    return dict(arithmetic=9,**uniform())
def eval_at(v,indices,den):
    p=(2*np.pi/den)*np.asarray(indices)
    return np.real(v[0]*np.exp(1j*p)+v[1]*np.exp(2j*p))
def close_pairs(n,ticks):
    import itertools
    a=np.array(ticks)*6*np.pi/n
    X=np.c_[np.cos(a),-np.sin(a),np.cos(2*a),-np.sin(2*a)]
    A=X[list(itertools.combinations(range(len(X)),4))]
    y=np.array(list(itertools.product((-1.,1.),repeat=4)))
    rows=(np.linalg.inv(A)@y.T).transpose(0,2,1).reshape(-1,4)
    x=rows[np.max(abs(X@rows.T),axis=0)<1+1.e-8]
    r=(x[:,::2]+1j*x[:,1::2])*(1-2.e-8)
    Y=np.array([eval_at(changed(np.zeros(2),q,22.5),np.arange(520),520)for q in r])
    i,k=np.unravel_index(abs(Y).argmax(),Y.shape)
    sigma=np.sign(Y[i,k]);reaction=r[i]*sigma*.004999999
    add=changed(np.zeros(2),reaction,22.5)
    wave=np.array([0j,np.exp(-4j*np.pi*k/520)])
    p=.004999999
    for j,level in enumerate([.900000000,.999999000,1.000500000]):
        base=level*wave;report=base+add+p*wave
        for mul in [-1,1]:
            yield j,mul,report+mul*p*wave,mul*reaction,report,k
def examples(label,trial):
    n,ticks=CHOICES[label]
    rng=np.random.default_rng(SEED)
    for k,mul,m,r,obs,t in close_pairs(n,ticks):
        yield 'pair'+str(k),mul,m,r,eval_at(obs,3*np.arange(520),520),np.zeros(len(ticks)),t
    for i,level in enumerate([.9,1.,1.1]):
        m=np.array([0j,level]);r=np.zeros(2,dtype=complex)
        z=eval_at(m,3*np.arange(520),520)
        er=np.where(np.arange(520)%5<2,-1.,1.)*.004999999
        yield 'tie'+str(i),0,m,r,z+er,rng.uniform(-.004999999,.004999999,len(ticks)),0
    for i in range(2 if trial else 24):
        level=[.61,.899,.935,.99999,1.00001,1.07,1.09999,1.12][i%8]
        m,r,e=make_case(rng,i+2,level)
        u=eval_at(m,3*np.arange(520),520);v=eval_at(r,3*np.array(ticks),n)
        z=rng.uniform(-1.,1.,len(u)+len(v))
        if i%3==0:z=np.sign(z)
        if i%3==1:z=0*z
        z*=.004999999
        yield 'trace'+str(i).zfill(2),0,m,r,u+z[:len(u)],v+z[len(u):],-1
def payload(label,model,y,u,target):
    seq=lambda z:[format(v,'.13f')for v in z]
    return dict(schedule=label,section_step_ms=50,reaction_step_ms=model.step,
       reaction_ticks=list(model.ticks),section_MNm=seq(y),reaction_MNm=seq(u),xi_MNm='.005',eta_MNm='.005',target=target)
def malformed(model,sample):
    trials=[('section_step_ms',25),('reaction_step_ms',1),('reaction_ticks',list(reversed(sample['reaction_ticks']))),
            ('section_MNm',sample['section_MNm'][:-1]),('reaction_MNm',[]),('xi_MNm','-.0001'),('eta_MNm','.00501'),
            ('target','peak'),('schedule','changed'),('section_MNm',['NaN']*520),('xi_MNm',True),
            ('reaction_MNm',['1'if i%2 else'-1'for i in range(len(model.ticks))])]
    for f,v in trials:
        try:model.read(dict(sample,**{f:v}))
        except ValueError:pass
        else:raise ValueError('accepted '+f)
    return len(trials)
def main(root,trial):
    rec=dict(start=utc(),trial=trial,seed=SEED,bounds=unit())
    folder=root/'calculations/angles'
    allrows=[];archive=[];truth=[];negative=0
    for label,(n,ticks)in CHOICES.items():
        model=Joint(label,root)
        hist={}
        for case,mul,m,r,y,u,k in examples(label,trial):
            load=inputs(m,r);cost=float(np.linalg.norm(load));assert cost<=1
            actual={}
            for ell in model.supports:
                d=np.array([boundary(f,float(ell))[0][4:6]@x for f,x in zip(FREQ,load)])
                released=changed(m,r,float(ell))
                assert np.max(abs(d-released))<1.e-10
                trace=eval_at(released,np.arange(520),520)
                v,ts,eps=peaktime(released)
                actual[ell]=dict(clock=max(abs(trace)),continuous=v)
                truth.append(dict(design=label,case=case,world=mul,ell=ell,load_norm=cost,M1r=m[0].real,M1i=m[0].imag,
                    M2r=m[1].real,M2i=m[1].imag,R1r=r[0].real,R1i=r[0].imag,R2r=r[1].real,R2i=r[1].imag,
                    release_error=max(abs(d-released)),critical_phase=ts,search_error=eps,**actual[ell]))
            if case not in hist:
                hist[case]={}
                for target in ['clock','continuous']:
                    sample=payload(label,model,y,u,target)
                    hist[case][target]=model.read(sample)
                record=sample
                hist[case]['same']=record
                for j,item in enumerate(record['section_MNm']):
                    archive.append(dict(design=label,case=case,field='section',time_s=j/20,report_MNm=item))
                for j,item in zip(ticks,record['reaction_MNm']):
                    archive.append(dict(design=label,case=case,field='reaction',time_s=26*j/n,report_MNm=item))
                if case=='pair1':
                    negative+=malformed(model,record)
                    if label=='eleven':
                        save_json(folder/'example.json',record)
                        save_json(folder/'example_solution.json',hist[case]['continuous'])
            record=hist[case]['same'];assert record==payload(label,model,y,u,'continuous')
            dm=max(abs(eval_at(m,3*np.arange(520),520)-np.array(list(map(float,record['section_MNm'])))))
            dr=max(abs(eval_at(r,3*np.asarray(ticks),n)-np.array(list(map(float,record['reaction_MNm'])))))
            assert max(dm,dr)<.005
            for target in ['clock','continuous']:
                for z in hist[case][target]:
                    ell=z['ell_m'];v=actual[ell][target]
                    lo=float(z['lower_MNm']);hi=float(z['upper_MNm'])
                    if case.startswith('tie'):
                        expected=[.9,1.,1.1][int(case[-1])]
                        assert abs(v-expected)<1.e-11;v=expected
                    if case=='pair0'and mul==-1 and ell=='22.5'and abs(v-.9)<1.e-11:v=.9
                    assert lo-1.e-10<=v<=hi+1.e-10 and checks(z['action'],v) and z['covered_uniformly'],(case,z,v)
                    if ell=='22.5' and case.startswith('pair'):
                        assert z['action']==['low','defer','high'][int(case[-1])]
                    allrows.append(dict(design=label,case=case,world=mul,actual_MNm=v,section_error=dm,
                                  reaction_error=dr,t_index=k,**z))
        print(label,len(hist),len(allrows),flush=True)
    table(folder/'decisions.csv',allrows);table(folder/'pairs.csv',truth);table(folder/'readings.csv',archive)
    rec.update(cases=len(truth)//4,observations=len(archive),distinct_records=len(set((r['design'],r['case'])for r in truth)),
        actions=len(allrows),rejected=negative,highest_cost=max(v['load_norm']for v in truth),
        max_residual=max(v['release_error']for v in truth),peak_difference=max(v['search_error']for v in truth),
        counts={name:sum(v['action']==name for v in allrows)for name in ['low','defer','high']},finish=utc())
    save_json(folder/'operation.json',rec);print(rec)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use unoptimised Python')
    p=argparse.ArgumentParser()
    p.add_argument('--results',type=Path,default=OUT);p.add_argument('--unit',action='store_true')
    p.add_argument('--trial',action='store_true')
    opt=p.parse_args()
    if opt.unit:print(unit())
    else:main(opt.results,opt.trial)
