import sys,math,argparse,itertools,functools
from fractions import Fraction as F
from pathlib import Path
from dyadic import PI,Q,U,D,C,raw
from check_schedule import cs,determinant,inverse,inner,limits,SCHEMES,REQUIRED
from support_envelope import physical,midpoint,bound,upper,lower,TAGS,LENGTHS
from common import np,save_json,read_json,readrows,utc,digest,table,OUT
from phase_beam import maps,boundary,transfer
ELEVEN=(1040,(0,34,68,231,250,397,546,562,711,858,877))
TWELVE=(520,(0,15,60,98,158,241,256,324,339,354,422,437))
CHOICES={'eleven':ELEVEN,'twelve':TWELVE}
FLOOR=D('9.0002')
E=D('.005')
SLACK=D('.000001')
GAMMA=1-2*(PI/520)**2

@functools.lru_cache(None)
def basis(phase,n=520):
    a,b=cs(phase,n);c,d=cs(2*phase,n)
    return a,-b,c,-d
def upper_bound(be,name,folder):
    n,t=CHOICES[name];x=[basis((3*j)%n,n)for j in t];rows=[]
    gains={w:tuple(abs(physical(be,f,w))for f in TAGS)for w in LENGTHS}
    worst={w:0 for w in LENGTHS};least=100*U
    for I in itertools.combinations(range(len(t)),4):
        inv,det=inverse([x[j]for j in I])
        assert not det.contains(0);least=min(least,abs(det).a)
        for s in itertools.product((-1,1),repeat=3):
            q=[inner(r,(1,)+s)for r in inv]
            fail=next((j for j,a in enumerate(x)if abs(inner(a,q)).above(1)),None)
            u=abs(C(*q[:2]));v=abs(C(*q[2:]))
            row=dict(times=' '.join(str(t[i])for i in I),signs=' '.join(map(str,(1,)+s)),kept=int(fail is None),
                violation_tick=''if fail is None else t[fail],first_upper=u.decimal()[1],second_upper=v.decimal()[1])
            if fail is None:
                for j in set(range(len(x)))-set(I):assert abs(inner(x[j],q)).below(1)
                for ell,(p,r)in gains.items():
                    value=p*u+r*v
                    worst[ell]=max(worst[ell],value.b)
                    row['gain_'+ell]=value.decimal()[1]
            else:
                row.update({'gain_'+ell:''for ell in gains})
            rows.append(row)
    k=raw(max(worst.values()),max(worst.values()))
    assert k.below(9)and len(rows)==math.comb(len(t),4)*8
    assert worst['22.5']==k.b
    table(folder/('full_'+name+'.csv'),rows)
    return dict(name=name,n=len(t),period_ticks=n,step_ms=26000//n,ticks=' '.join(map(str,t)),
                times_s=' '.join(str(26*j/n)for j in t),vertices_tried=len(rows),retained=sum(q['kept']for q in rows),
                minimum_abs_det=raw(least,least).decimal()[0],gain_upper=k.decimal()[1],
                common_eta_sufficient_MNm=(D('.05')/(1+k)).decimal()[0],
                diameter_upper_MNm=(2*E*(1+k)).decimal()[1],**{
                'upper_'+e:raw(q,q).decimal()[1]for e,q in worst.items()})
def easy(be):
    h,g=[abs(physical(be,f,'22.5'))for f in TAGS]

    vals=[]
    for rho in [D(0),D('.42')]:
        c=D('.9652')+D('.00553')*rho
        v=(GAMMA*g+h*rho/D(2).sqrt())/c
        assert v.above(FLOOR)
        vals.append(v.decimal()[0])
    assert (D('.42')/D('.9652')).below('.44')and(1/D('.9652')).below('1.04')
    assert ((1-SLACK)+2*E*(1+FLOOR)).above('1.1')
    norm=lift_limit(be,h,g,D('.8'),D('1.12'),E,E)
    return dict(quarter_lower=vals,certified_floor='9.0002',norm_upper=norm.decimal()[1],
        low_peak='0.999999',high_peak_lower=((1-SLACK)+2*E*(1+FLOOR)).decimal()[0])
def lift_limit(be,h,g,u,v,xi,eta):
    a,b,c,d=map(D,('1.288','1.089','.898','.794'))
    for i,k in enumerate((a,b,c,d)):
        assert be['f='+TAGS[i//2],'inverse_'+('M'if i%2==0 else'R')].below(k)
    first=eta*u*(a*h+b)
    second=c*(1+2*xi+eta*g*v)+d*eta*v
    cost=(first**2+second**2).sqrt()
    assert cost.below(1)
    return cost
def templates(be):
    r=bound(be);points=[]
    for scope in ('four','all'):
        H=r['second_'+scope]
        cap=D('.05')/(H+1)

        norm=D('.898')*D('1.1')+D('.794')*D('.05')/H
        assert norm.below(1)
        for eta in ['0','.003','.004','.0043','.0045','.0049','.005']:
            margin=D('.05')-D(eta)*H
            points.append(dict(scope=scope,eta_MNm=eta,xi_limit_low=margin.decimal()[0],
                xi_limit_high=margin.decimal()[1],feasible_at_zero=int(margin.above(0)),
                shared_limit_low=cap.decimal()[0],shared_limit_high=cap.decimal()[1],norm_upper=norm.decimal()[1]))
    return points
def scaled(root,be):
    r=bound(be)

    rows=readrows(root/'range/gains.csv')
    report=read_json(root/'sampling/certificates.json')
    lowerlist=report['lower']
    for v in lowerlist:
        n=int(v['n'])
        assert F(v['max_continuous'])<1 and v['source']==digest(root/'sampling'/('lower_'+str(n)+'.csv.gz'))
        assert F(v['margin_coefficient'])==F(REQUIRED[n],1000)
    res=[]
    for scope in ['four','all']:
        H=r['second_'+scope]
        factor=H/D('8.687')
        for n in range(4,9):
            upper_design=min((z for z in rows if int(z['n'])==n and z['scope']==scope),key=lambda k:F(k['gain_upper']))
            G=D(upper_design['gain_upper'])
            for xi in ['0','.0005','.001','.002','.0032','.004','.005']:
                room=D('.05')-D(xi)
                hi=room/G

                if n==4:
                    lo=D(0);cost=D('.989');A=''
                else:
                    a=factor*D(F(REQUIRED[n-1],1000))*GAMMA
                    lo=room/a
                    cost=lift_limit(be,r['first_peak'],H,D('2.1'),D('1.5'),D(xi),lo)
                    A=a.decimal()[0]
                assert upper(lo).below(lower(hi))

                res.append(dict(scope=scope,n=n,xi_MNm=xi,scheme=upper_design['scheme'],gain_upper=G.decimal()[1],
                  failure_gain_lower=A,eta_inclusive_MNm=lo.decimal(15)[1],
                  eta_exclusive_MNm=hi.decimal(15)[0],cost_upper=cost.decimal()[1]))
    return res

@functools.lru_cache(None)
def unit_grid():
    t=2*np.pi*np.arange(520)/520
    return np.stack([np.cos(t),-np.sin(t),np.cos(2*t),-np.sin(2*t)],axis=1)
@functools.lru_cache(None)
def sets(m):
    return np.array(list(itertools.combinations(range(m),4))),np.array([(1.,)+s for s in itertools.product((-1.,1.),repeat=3)])
def float_proposal(P):
    z=unit_grid();A=z[P]
    ix,s=sets(len(P));B=A[ix]
    det=np.linalg.det(B);B=B[abs(det)>1.e-8]
    V=(np.linalg.inv(B)@s.T).transpose(0,2,1).reshape(-1,4)
    r=V[(abs(A@V.T).max(axis=0)<=1.00000001)&(np.linalg.norm(V[:,:2],axis=1)<.8)&(np.linalg.norm(V[:,2:],axis=1)<1.12)]
    h,k=[transfer(float(F(f)),22.5)for f in TAGS]
    x=h*(r[:,0]+1j*r[:,1]);y=k*(r[:,2]+1j*r[:,3])
    v=z@np.stack([x.real,x.imag,y.real,y.imag])
    p,j=map(int,np.unravel_index(np.argmax(abs(v)),v.shape))
    scale=(1 if v[p,j]>0 else -1)*.99999998
    return p,[int(round(t*scale*10**10))for t in r[j]]
def challenge(be,row,orient):
    angles=[int(t)*orient%520 for t in row['phases'].split()]
    idx,x=float_proposal(angles)
    q=[D(j)/10**10 for j in x]
    u=C(*q[:2]);v=C(*q[2:])
    assert abs(u).below('.8')and abs(v).below('1.12')
    test=max(abs(inner(basis(j),q)).b for j in angles)
    assert test<U
    a=physical(be,TAGS[0],'22.5')*u;b=physical(be,TAGS[1],'22.5')*v
    gain=inner(basis(idx),[a.x,a.y,b.x,b.y])
    assert gain.above(FLOOR),(row,orient,idx,gain)
    data=dict(index=row['id'],orientation=orient,phases=' '.join(map(str,angles)),t_star=idx,
              q1r=x[0],q1i=x[1],q2r=x[2],q2i=x[3],factor=10**10,max_record=raw(test,test).decimal()[1],
              gain_lower=gain.decimal()[0],low_MNm='0.999999',high_MNm_lower=(1-SLACK+2*E*(1+gain)).decimal()[0])
    return data

def lifted(row):
    p=row['t_star'];r=np.array([complex(row['q1r'],row['q1i']),complex(row['q2r'],row['q2i'])])/row['factor']
    w=np.array([transfer(float(F(f)),22.5) for f in TAGS])
    target=.005*w*r;phase=np.exp(-4j*np.pi*p/520)
    q=unit_grid()
    states=[];allloads=[]
    phi=np.array([0.,phase])
    mid=target+(1-.000001+.005)*phi
    def evaluate(z):return q@np.ravel(np.c_[z.real,z.imag])
    for side in (-1,+1):
        v=mid+side*.005*phi;reaction=side*.005*r
        y=[];cost=[];err=0;details={}
        for j,t in enumerate(TAGS):
            freq=float(F(t));A=maps(freq)[0][:2,4:6]
            x=np.linalg.solve(A,[v[j],reaction[j]])
            details.update({key+str(j+1)+part:float(b)for key,c in zip(('wave','thrust'),x)for part,b in [('_real',c.real),('_imag',c.imag)]})
            err=max(err,float(np.max(abs(A@x-[v[j],reaction[j]]))))
            val=boundary(freq,22.5)[0][4:6]@x
            y.append(val);cost.extend(x)
        h=evaluate(np.array(y));delta=float(np.max(abs(h-evaluate(v+side*target))))
        assert delta<2.e-10 and err<1.e-11
        nrm=np.linalg.norm(cost)
        assert nrm<1 and max(abs(evaluate(v-mid)))<=.005+2.e-13
        assert max(abs(evaluate(reaction)[list(map(int,row['phases'].split()))]))<.005
        peak=np.max(abs(h))
        if side==1:assert h[p]>1.1
        else:assert abs(peak-.999999)<1.e-10
        states.append(peak)
        allloads.append(dict(index=row['index'],orientation=row['orientation'],side=side,
            load_norm=nrm,old_residual=err,release_residual=delta,R_peak_MNm=np.max(abs(evaluate(reaction))),
            true_peak_clock_MNm=peak,old_M_peak_MNm=np.max(abs(evaluate(v))),common_report_M_peak_MNm=np.max(abs(evaluate(mid))),**details))
    assert allloads[0]['R_peak_MNm']==allloads[1]['R_peak_MNm']
    return allloads
def unit():
    assert len(ELEVEN[1])==11 and len(TWELVE[1])==12
    for n,x in CHOICES.values():
        assert x==tuple(sorted(set(x))) and x[0]==0 and x[-1]<n
        assert n%4==0 and math.gcd(3,n)==1
    for f,q in enumerate(unit_grid()[:40]):
        assert max(abs(midpoint(z)-x)for z,x in zip(basis(f),q))<2.e-15
    return dict(schedules=len(CHOICES),ordinates=160)
def run(result,trial):
    g=Path(result)/'calculations';dest=g/'angles'
    rec=dict(start=utc(),trial=trial,tests=unit())
    z=read_json(dest/'geometry.json');assert trial or not z['trial']
    assert z['retained_sha']==digest(dest/'remaining.csv')and z['10']['direct']==0
    be=limits(g/'enclosure/bounds.csv')
    rec.update(beam=digest(g/'enclosure/bounds.csv'),angular=easy(be),angles=digest(dest/'coverage.csv'),cut_table=digest(dest/'arcs.csv'),remaining=digest(dest/'remaining.csv'))
    us=[upper_bound(be,ident,dest) for ident in CHOICES]
    table(dest/'designs.csv',us)
    table(dest/'complete.csv',templates(be))
    lower=[];loads=[];seen=set()
    remaining=readrows(dest/'remaining.csv')
    assert len(remaining)==z['11']['direct']
    for item in remaining:
        for i in [1,-1]:
            key=(item['id'],i)
            assert key not in seen;seen.add(key)
            y=challenge(be,item,i);lower.append(y)
            loads.extend(lifted(y))
    table(dest/'obstructions.csv',lower)
    table(dest/'load_check.csv',loads)
    if not trial:
        sets0=scaled(g,be)
        table(dest/'combined_bands.csv',sets0)
        for xi,count in [('0',6),('.002',7),('.0032',8)]:
            a=next(t for t in sets0 if t['scope']=='four'and t['xi_MNm']==xi and t['n']==count)
            assert F(a['eta_inclusive_MNm'])<=F('.005')<F(a['eta_exclusive_MNm'])
    rec.update(finish=utc(),individual=len(lower),worlds=len(loads),gain_min=min(float(q['gain_lower'])for q in lower),
        largest_norm=max(z['load_norm']for z in loads),maximum_old_error=max(z['old_residual']for z in loads),
        maximum_new_error=max(z['release_residual']for z in loads),
        min_high=min(z['true_peak_clock_MNm'] for z in loads if z['side']==1))
    save_json(dest/'joint.json',rec);print(rec)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser()
    p.add_argument('--unit',action='store_true');p.add_argument('--trial',action='store_true')
    p.add_argument('--results',type=Path,default=OUT)
    a=p.parse_args()
    if a.unit:print(unit())
    else:run(a.results,a.trial)
