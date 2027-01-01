import itertools,math,argparse
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
from dyadic import D,PI,U,raw
from check_schedule import limits,cs
from support_envelope import physical,TAGS,LENGTHS,midpoint
from linear_archive import N,GAMMA,kernel
from common import OUT,np,table,readrows,utc,digest,save_json,read_json

def ticks(p):


    if p%2:return [round(F(N*j,2*p))for j in range(p)]
    return [round(F(N*j,4*p))+130*(j%2)for j in range(p)]
def inv2(m):
    (a,b),(c,d)=m;t=a*d-b*c
    assert not t.contains(0)
    return [(d/t,-b/t),(-c/t,a/t)]
def product(a,b):return sum(u*v for u,v in zip(a,b))
def norm(x):return sum(t**2 for t in x).sqrt()
def wave(j):a,b=cs(j,N);return a,-b
def instance(p):
    t=ticks(p)
    assert len(set(j%130 for j in t))==p and len(t)==p
    first=[wave(j)for j in t];second=[wave(2*j)for j in t]
    X=list(zip(*first))
    T=inv2([[product(a,b)for a in X]for b in X])
    G=[[product(v,z)for z in first]for v in T]
    for i,v in enumerate(G):
        for j,a in enumerate(X):
            assert product(v,a).contains(int(i==j))
    return t,first,second,G
def design(be,p):
    t,A,B,G=instance(p)
    H={e:[abs(physical(be,f,e))for f in TAGS]for e in LENGTHS}
    rows=[];hi=0;where=None
    passed=0;total=0;corner=0
    for i,j in itertools.combinations(range(p),2):
        X=inv2([B[i],B[j]])
        for x,y in itertools.product([-1,0,1],repeat=2):
            total+=1



            v=[product(k,(x,y))for k in X]
            b=[abs(product(z,v))for z in B]
            if any(z.above(1)for z in b):continue
            passed+=1
            amp=norm(v)



            cap=[raw(0,0)if q.a>=U else raw(U-q.a,U-q.a)for q in b]
            worst=-1
            for signs in itertools.product((-1,1),repeat=p-1):
                s=(1,*signs)
                u=[product(z,[t*k for t,k in zip(cap,s)])for z in G]
                h=norm(u).b
                if h>worst:worst=h;orient=' '.join(map(str,s))
                corner+=1
            worst=raw(worst,worst)
            r=dict(pairs=p,rank=p+2,pair_i=i,pair_j=j,first_value=x,second_value=y,
                amplitude_1=worst.decimal()[1],amplitude_2=amp.decimal()[1],signs=orient)
            for ell,(f,g)in H.items():
                cost=f*worst+g*amp
                if cost.b>hi:hi=cost.b;where=ell
                r['bound_'+ell]=cost.decimal()[1]
            rows.append(r)
    assert where=='22.5'and total==9*math.comb(p,2)
    h=raw(hi,hi)
    sched=[(j*pow(3,-1,N))%N for j in t]
    assert all(k*3%N==j for j,k in zip(t,sched))
    full=sorted(sched+[(k+260)%N for k in sched])
    assert len(set(full))==2*p
    return dict(pairs=p,rank=p+2,raw=2*p,phases=' '.join(map(str,t)),first_ticks=' '.join(map(str,sched)),
        ordered_ticks=' '.join(map(str,full)),time_step_ms=50,attempted=total,intersections=passed,sign_cases=corner,
        peak_length=where,upper=h.decimal()[1],eta_exclusive=(D('.05')/h).decimal()[0],
        xi_at_5_exclusive=(D('.05')-D('.005')*h).decimal()[0]),rows
def lower(be):


    out=[]
    b=abs(physical(be,TAGS[1],'22.5'))
    for rank in range(4,12):
        p=rank-2;m=p+(p%2==0)
        a=cs(1,4*m)[0]
        assert a.above(0)
        gain=b/a
        for label,k in [('continuous',gain),('clock',gain*GAMMA)]:
            out.append(dict(rank=rank,dimension=p,directions=m,target=label,lower=k.decimal()[0],
                  eta_inclusive=(D('.05')/k).decimal()[1],xi_at_5_inclusive=(D('.05')-D('.005')*k).decimal()[1]))
    return out
def bound_table(root,be,sets,obstructions):
    old=readrows(root/'angles/combined_bands.csv')
    special=readrows(root/'angles/designs.csv')
    ext=readrows(root/'reduction/levels.csv')
    g=D(next(r['mixed_clock_lower']for r in ext if r['target']=='circle'and r['length_m']=='22.5'))


    four=max(F(b['circle_ceiling'])for b in readrows(root/'reduction/uniform.csv')if b['n']=='520')
    low={r['rank']:F(r['lower'])for r in obstructions if r['target']=='clock'}
    low[4]=F(g.decimal()[0])
    up={r['rank']:F(r['upper'])for r in sets}
    up[4]=four
    out=[]
    for xi,eta in [('0','.0040'),('0','.00440'),('0','.00465'),('0','.00490'),('0','.005'),
                   ('0','.00522'),('0','.00535'),('.002','.005'),('.0032','.005'),('.004','.005'),('.0045','.005'),('.005','.005')]:
        x,y=map(F,(xi,eta));room=F('.05')-x
        f=max([3]+[k for k,v in low.items()if y*v>=room])
        s=min(k for k,v in up.items()if y*v<room)


        exact=next((r for r in old if r['scope']=='four'and F(r['xi_MNm'])==x and
                         F(r['eta_inclusive_MNm'])<=y<F(r['eta_exclusive_MNm'])),None)
        n=int(exact['n'])if exact else None
        if n and n<=s:
            s=n;acq=n;name=exact['scheme'];value=F(exact['gain_upper'])
        else:
            acq=520 if s==4 else 2*(s-2);name='uniform_fourier'if s==4 else'paired';value=up[s]
        real=clock=n
        if x==F('.005'):
            assert len(special)==2
            real=11;clock=12
        if x in (F('.004'),F('.0045')) and y==F('.005'):
            checks=readrows(root/'taps/partition.csv')
            head=read_json(root/'taps/orbit_source.json')
            assert not head['trial'] and head['beam']==digest(root/'enclosure/bounds.csv')
            data=root/'taps/envelope.csv'
            assert digest(data)==head['files']['envelope']
            z,=[q for q in readrows(data)if F(q['section_kNm'])==1000*x]
            assert F(z['lower'])>room/y>F(z['gain_upper'])
            real=clock=int(z['minimum'])
            row,=[q for q in checks if int(q['excluded'])+1==real]
            assert row['full_orbits']==row['checked']==z['classes'] and real>s
        if not real:
            obs=[r for r in old if r['scope']=='four'and F(r['xi_MNm'])==x and
                               F(r['eta_inclusive_MNm'])<=y]

            floor_n=max([int(z['n'])for z in obs]or [4])


            floor_n=max(floor_n,f+1)
            upper_n=min([int(z['n'])for z in old if z['scope']=='four'and F(z['xi_MNm'])==x
                                                and y<F(z['eta_exclusive_MNm'])]or [12])
        else:floor_n=upper_n=None
        assert f<s<=acq
        if n:assert f<n
        assert x+y*value<F('.05')
        out.append(dict(xi_MNm=xi,eta_MNm=eta,rank_lower=f+1,rank_upper=s,exact=int(s==f+1),
            lower_gain=''if f<4 else D(low[f]).decimal()[0],design=name,attainable_readings=acq,
            upper_gain=D(value).decimal()[1],slack_MNm=D(room-y*value).decimal()[0],
            raw_any_min=real if real else'',raw_50ms_min=clock if clock else'',
            raw_lower_if_open=floor_n if floor_n else'',raw_upper_if_open=upper_n if upper_n else''))
    return out

def controls(p,be):


    from scipy.optimize import linprog
    from scipy.linalg import null_space
    z=ticks(p);x=np.array(z)*2*np.pi/N
    A=np.stack([np.cos(x),-np.sin(x)],axis=1);B=np.stack([np.cos(2*x),-np.sin(2*x)],axis=1)
    G=np.linalg.pinv(A);H=np.linalg.pinv(B)
    I=np.eye(p)
    C=.5*np.block([[I,I],[G,-G]])
    L=np.block([[A,B],[-A,B]])
    assert np.linalg.matrix_rank(C)==p+2 and np.linalg.matrix_rank(C@L)==4
    W=np.linalg.pinv(C@L)@C
    assert np.max(abs(W@L-np.eye(4)))<1.e-12
    R=null_space((C@L).T).T@C
    M=[physical(be,f,'22.5')for f in TAGS]
    h=np.array([midpoint(abs(k))for k in M])
    best=0;res=0
    for v in np.arange(12)*np.pi/12:
        for t in np.arange(12)*np.pi/12:
            row=np.r_[np.cos(v)*h[0],np.sin(v)*h[0],np.cos(t)*h[1],np.sin(t)*h[1]]
            opt=linprog(-(row@W),A_eq=R,b_eq=np.zeros(len(R)),bounds=(-1.,1.),method='highs-ds')
            assert opt.success
            q=W@opt.x
            err=max(abs(C@(L@q-opt.x)))
            res=max(err,res)
            val=h[0]*np.linalg.norm(q[:2])+h[1]*np.linalg.norm(q[2:])
            best=max(val,best)
    assert res<1.e-9
    return best,res
def unit():
    n=0
    for p in range(3,8):
        z,t,b,G=instance(p)
        assert len(z)==p
        for j,u in zip(z,t):
            v=wave(j+N//2)
            assert all((a+c).contains(0)for a,c in zip(v,u))
            n+=1


    for p in range(3,12,2):
        S=np.roll(np.eye(p),-1,axis=1);S[:,-1]*=-1
        assert np.linalg.det(S)==-1
        v=np.arange(p)*np.pi/p
        pts=np.stack([np.cos(v),np.sin(v)],1)
        pair=np.abs(pts@pts.T-np.eye(p)).max()
        assert abs(pair-np.cos(np.pi/p))<1e-14
    return dict(antipodes=n,odd_determinants=5)
def main(result,trial):
    root=result/'calculations';dest=root/'reduction'
    dest.mkdir(exist_ok=True,parents=True)
    source=root/'enclosure/bounds.csv'
    be=limits(source)
    rec=dict(start=utc(),unit=unit(),trial=trial,beam=digest(source))
    obs=lower(be)
    meta=[];tests=[]
    for p in (3,4)if trial else range(3,8):
        info,a=design(be,p)
        x,e=controls(p,be)

        assert x<=float(info['upper'])+1.e-10 and float(info['upper'])-x<.1
        info.update(dual_tests=144,control=x,control_residual=e)
        tests.extend(a);meta.append(info)
        print(p,info['upper'],x,flush=True)
    table(dest/'lower.csv',obs)
    table(dest/'paired.csv',meta)
    table(dest/'active.csv',tests)
    if not trial:
        stamps=bound_table(root,be,meta,obs)
        table(dest/'comparison.csv',stamps)
        rec['achieved']=[(s['xi_MNm'],s['eta_MNm'],s['rank_lower'],s['rank_upper'])for s in stamps]
        assert [tuple(v[-2:])for v in rec['achieved']]==[(4,4),(4,4),(5,5),(5,5),(6,6),(6,6),
                                      (6,7),(6,6),(6,7),(6,7),(8,8),(8,9)]
    rec.update(checked=sum(q['dual_tests']for q in meta),active=len(tests),
      corners=sum(q['sign_cases']for q in meta),max_residual=max(q['control_residual']for q in meta),finish=utc())
    save_json(dest/'rank.json',rec);print(rec)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser()
    p.add_argument('--unit',action='store_true');p.add_argument('--trial',action='store_true')
    p.add_argument('--results',type=Path,default=OUT)
    a=p.parse_args()
    if a.unit:print(unit())
    else:main(a.results,a.trial)

