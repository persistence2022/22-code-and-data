from pathlib import Path
import argparse,math,sys,time
from fractions import Fraction as Q
from dyadic import C,D,PI,raw,U
from check_schedule import limits,REQUIRED,SCHEMES
from common import np,read_json,readrows,table,save_json,digest,utc,OUT
from phase_beam import maps,transfer,port,boundary,L
from phase_law import cosrad
TAGS=('3/26','3/13')
LENGTHS=('7.5','10','22.5','30')

def upper(val):
    return raw(val.b,val.b)
def lower(val):
    return raw(val.a,val.a)
def midpoint(val):
    return (val.b+val.a)/(2*U)
def physical(bounds,f,ell):
    return C(*(bounds['f='+f,'transfer_'+ell+'_'+v]for v in ['Re','Im']))
def constants(b,f):


    a,c=map(D,LENGTHS[2:])
    p,q=[physical(b,f,e)for e in LENGTHS[2:]]
    k=(20/a-20/c)/(1/p-1/q)
    z=20/c-k/q
    assert abs(z.y).above('.003')
    for e in LENGTHS:
        h=k/(20/D(e)-z)
        r=h-physical(b,f,e)
        assert r.x.contains(0)and r.y.contains(0)
    return k,z
def bound(b):
    (k1,a1),(k2,a2)=[constants(b,t)for t in TAGS]
    assert a1.x.below(D(20)/30)
    assert a2.x.above(D(20)/30)and a2.x.below(D(20)/D('7.5'))
    loc=20/a2.x
    mx=abs(k2)/abs(a2.y)
    h1=abs(physical(b,TAGS[0],'30'))
    h2=abs(physical(b,TAGS[1],'22.5'))
    for ell in ('7.5','10'):
        for f in TAGS:assert abs(physical(b,f,ell)).below(abs(physical(b,f,'22.5')))
    assert abs(physical(b,TAGS[1],'30')).below(h2)
    assert h1.below('.098')and h2.above('8.688')and h2.below('8.689')
    assert loc.above('23.7089')and loc.below('23.7091')
    assert mx.above('10.1536')and mx.below('10.1537')
    first=abs(k1/(a2.x-a1))
    assert first.below('.076')

    c=(abs(k2)**2/D(100)-a2.y**2).sqrt()
    left,right=20/(a2.x+c),20/(a2.x-c)
    assert left.above('22.5')and right.below(30)
    for t in (left,right):assert abs(k2/(20/t-a2)).contains(10)

    assert (D(2).sqrt()*h1).below(h2)



    d={'first_peak':h1,'second_four':h2,'second_all':mx,'worst_length_m':loc,
       'first_at_worst':first,'critical_four_MNm':D('.05')/h2,'critical_all_MNm':D('.05')/mx,
       'impossible_left_m':left,'impossible_right_m':right}
    for i,(k,a)in enumerate([(k1,a1),(k2,a2)],1):
        d.update({f'K{i}_Re':k.x,f'K{i}_Im':k.y,f'A{i}_Re':a.x,f'A{i}_Im':a.y})
    return d

def objective(profile,scope,b):
    if scope=='four':
        return [(abs(physical(b,TAGS[0],e)),abs(physical(b,TAGS[1],e)))for e in LENGTHS[2:]]
    if scope=='all':return [(profile['first_peak'],profile['second_all'])]
    raise ValueError(scope)

def gain(profile,b,scope,rows):
    permitted=objective(profile,scope,b)
    factors=[]
    for a in rows:
        if a['outcome']=='retained':
            u,v=D(a['first_upper']),D(a['second_upper'])
            factors.extend(p*u+q*v for p,q in permitted)
    return upper(max(factors,key=lambda v:v.b))

def sharper(root,b,profile):
    src=root/'sampling';verified=read_json(src/'certificates.json')
    assert not verified['trial'] and len(verified['lower'])==4
    assert verified['beam']==digest(root/'enclosure/bounds.csv')
    for r in verified['lower']:
        assert r['source']==digest(src/('lower_'+str(r['n'])+'.csv.gz'))
        assert Q(r['max_continuous'])<1
        assert r['margin_coefficient']==str(REQUIRED[r['n']]/1000)
    scales=[];lower_records=[];marks=[]
    for scope in ['four','all']:
        g=profile['second_'+scope]
        f=abs(physical(b,TAGS[0],'22.5'))if scope=='four'else profile['first_at_worst']
        factor=lower(g)/D('8.687')
        assert f.below(factor*D('.072'))
        for scheme,times in SCHEMES.items():
            r=readrows(src/('vertices_'+scheme+'.csv'))
            assert len(r)==math.comb(len(times),4)*8

            k=gain(profile,b,scope,r)
            tol=D('.05')/k
            scales.append(dict(scope=scope,n=len(times),scheme=scheme,ticks=' '.join(map(str,times)),
                 gain_upper=k.decimal()[1],stop_exclusive_MNm=tol.decimal(14)[0],
                 source_sha256=digest(src/('vertices_'+scheme+'.csv'))))


        starts={4:'0'}
        c=1-(2*PI/520)**2/2
        for n in range(4,8):
            q=D(Q(REQUIRED[n],1000))*factor
            m=D('1.05')
            eta=(D('.05')+(1-c)*D('1.15'))/q
            e=eta.decimal(10)[1]
            err=D(e)
            assert (m+g*err*D('1.5')).below('1.15')
            hi=m+q*err-(1-c)*(m+g*err*D('1.5'))
            other=m-q*err
            norm=((D('.898')*m+D('.794')*D('1.5')*err)**2+(D('1.089')*D('2.1')*err)**2).sqrt()
            assert hi.above('1.1')and other.below(1)and norm.below('.951')
            starts[n+1]=e
            lower_records.append(dict(scope=scope,n=n,obstruction_eta_MNm=e,
                  factor_lower=factor.decimal()[0],certified_min_transfer=q.decimal()[0],
                  high_lower_MNm=hi.decimal()[0],other_upper_MNm=other.decimal()[1],norm_upper=norm.decimal()[1]))
        for n in range(4,9):
            group=[r for r in scales if r['scope']==scope and r['n']==n]
            v=max(group,key=lambda k:Q(k['stop_exclusive_MNm']))
            assert Q(v['stop_exclusive_MNm'])>Q(starts[n])
            if n>4:assert Q(starts[n])>Q(marks[-1]['stop_exclusive_MNm'])
            marks.append(dict(scope=scope,minimum=n,start_inclusive_MNm=starts[n],
                  stop_exclusive_MNm=v['stop_exclusive_MNm'],scheme=v['scheme'],ticks=v['ticks']))
    return scales,lower_records,marks

def checks(b,profile,trial):
    rec=[];grid=[]
    K,A=constants(b,'3/13');X,Z=constants(b,'3/26')
    for ell in sorted(set(list(L)+[23.,24.,25.]+[midpoint(profile[q])for q in
                     ['worst_length_m','impossible_left_m','impossible_right_m']])):
        r=Q.from_float(ell)
        for j,(f,k,a) in enumerate([(3/26,X,Z),(3/13,K,A)]):
            s,t=port(f)
            assert max(abs(-20*s-complex(midpoint(a.x),midpoint(a.y))),abs(20*t-complex(midpoint(k.x),midpoint(k.y))))<3.e-10
            h=k/(20/D(r)-a)
            estimate=transfer(f,ell);check=complex(midpoint(h.x),midpoint(h.y))
            assert abs(estimate-check)<3.e-9
            _,_,direct,res=boundary(f,ell,tol=1.e-13)
            assert direct<1.e-9
            rec.append(dict(ell_m=ell,f_Hz=f,transfer_real=estimate.real,transfer_imag=estimate.imag,
                  analytic_error=abs(estimate-check),boundary_relative=direct,residual=res))
    for e in np.linspace(7.5,30.,31 if trial else 2251):
        h=transfer(3/13,e);g=transfer(3/26,e)
        assert np.sqrt(2.)*abs(g)<abs(h)
        grid.append(dict(ell_m=e,H1=abs(g),H2=abs(h),phase_2_rad=np.angle(h),
              full_break_MNm=.05/abs(h),inside=int(abs(h)>=10)))
    return rec,grid

def interior_witness(profile,trial):
    w=midpoint(profile['worst_length_m'])
    f=3/13


    direct=transfer(f,w)
    bnd=profile['second_all']
    eta=D('.005')
    assert (D('1.05')+bnd*eta).above('1.1007')
    assert (D('1.05')-bnd*eta).below('.9993')
    amp=(D('1.05')*D('.898')+D('.005')*D('.794'))
    assert amp.below('.95')
    old=maps(f)[0][:2,4:6];M=1.05+0j
    X=direct.conjugate()*.005/abs(direct);times=np.arange(520)*.05
    rows=[];waves=[];cols=[]
    for sign in [-1,1]:
        r=X*sign
        a=np.linalg.solve(old,[M,r])
        assert np.linalg.norm(a)<.95
        for ell in [7.5,10.,22.5,w,30.]:
            c=boundary(f,ell)[0][4:6]@a
            assert abs(c-M-transfer(f,ell)*r)<1.e-10
            rows.append(dict(sign=sign,ell_m=ell,M_MNm=M.real,r_re=r.real,r_im=r.imag,
                 wave_re=a[0].real,wave_im=a[0].imag,top_re=a[1].real,top_im=a[1].imag,norm=np.linalg.norm(a),
                 peak_MNm=abs(c),clock_peak_MNm=max(abs((c*np.exp(2j*np.pi*f*times)).real))))
            if ell==w:cols.append(c)
    assert abs(cols[0])<1 and abs(cols[1])>1.1
    for t in times:
        q=np.exp(2j*np.pi*f*t)
        waves.append(dict(t_s=t,old_MNm=(M*q).real,reaction_plus_MNm=(X*q).real,reaction_minus_MNm=-(X*q).real,
             shared_observation_MNm=0.,peak_minus_MNm=(cols[0]*q).real,peak_plus_MNm=(cols[1]*q).real))
    return rows,waves

def main(dest,trial=False):
    start=utc();prefix=dest/'calculations'
    src=prefix/'enclosure/bounds.csv'
    b=limits(src)
    d=bound(b)
    out=prefix/'range'
    table(out/'extrema.csv',[dict(quantity=k,lower=v.decimal()[0],upper=v.decimal()[1])for k,v in d.items()])
    if (prefix/'enclosure/step_check/bounds.csv').is_file():
        alt=bound(limits(prefix/'enclosure/step_check/bounds.csv'))
        assert all(alt[k].a<=v.b and v.a<=alt[k].b for k,v in d.items())
    x,grid=checks(b,d,trial)
    a,t=interior_witness(d,trial)
    counts={}
    for f,v in [('boundary',x),('grid',grid),('interior',a),('signals',t)]:
        table(out/(f+'.csv'),v)
        counts[f]=len(v)
    if not trial:
        for f,v in zip(['gains','obstructions','minimum'],sharper(prefix,b,d)):
            table(out/(f+'.csv'),v);counts[f]=len(v)
    info=dict(begin=start,finish=utc(),pilot=trial,beam=digest(src),rows=counts,
        max_transfer=max(r['analytic_error']for r in x),
        max_direct=max(r['boundary_relative']for r in x),support=memo(d))
    print(info)
    save_json(out/'validation.json',info)
def memo(d):
    return {k:v.decimal(10)for k,v in d.items()if k.startswith(('critical','impossible','worst'))}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--results',type=Path,default=OUT)
    p.add_argument('--trial',action='store_true')
    v=p.parse_args()
    main(v.results,v.trial)
