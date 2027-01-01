from pathlib import Path
import itertools,math,argparse,functools,json,collections,sys
from fractions import Fraction as F
from dyadic import D,U,PI,raw,C
from joint_archive import GAMMA,LENGTHS,TAGS,physical,limits,basis,inverse,inner
from check_schedule import cs
from common import OUT,utc,table,digest,readrows,read_json,save_json
import folded as fo
TEN=(0,47,55,64,73,146,310,429,502,511)
NINE=(0,9,19,29,121,214,284,436,447)
E=D('.005')
XI={8:D('.004'),9:D('.0045')}
TARGET={8:D('9.2'),9:D('9.1')}
POINTS={8:NINE,9:TEN}

def upper_bound(be,m,folder):
    n,t=520,POINTS[m];name=str(m+1);x=[basis((3*j)%n,n)for j in t];rows=[]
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
    assert k.below(TARGET[m])and len(rows)==math.comb(len(t),4)*8
    assert worst['22.5']==k.b
    table(folder/('full_'+name+'.csv'),rows)
    return dict(name=name,n=len(t),period_ticks=n,step_ms=26000//n,ticks=' '.join(map(str,t)),
                times_s=' '.join(str(26*j/n)for j in t),vertices_tried=len(rows),retained=sum(q['kept']for q in rows),
                minimum_abs_det=raw(least,least).decimal()[0],gain_upper=k.decimal()[1],
                max_section_MNm=(D('.05')-E*k).decimal()[0],
                diameter_upper_MNm=(2*(XI[m]+E*k)).decimal()[1],sampled_diameter_upper_MNm=(2*(XI[m]/GAMMA+E*k)).decimal()[1],**{
                'upper_'+e:raw(q,q).decimal()[1]for e,q in worst.items()})

P=1000
C0={8:94420000,9:95460000}
FAST={8:(278,395,420),9:(251,356,380)}
TEMPLATES=[(0,0),(0,900),(0,1200),(0,1700),(0,2000),(0,3000),(0,3900),(520,1200),(490,700),(490,1400),(530,1600),(600,1900),(720,2000),(800,2400),(850,2700),(850,3000),(950,3650),(200,200),(150,400),(100,900),(0,450),(0,400),(500,580),(500,760),(70,1000),(70,2100),(570,1700),(650,2500)]
def tests(m):
    def scale(x):

        return round(x*(1.6 if m==8 else 1.3))
    pool=([(570,570),(0,560)] if m==8 else [(465,465),(0,460)])+TEMPLATES
    pool.extend((scale(x),scale(y))for x,y in fo.BASE if x*x+y*y<(2600 if m==8 else 3200)**2)
    return list(dict.fromkeys(pool))
def radius(a,b,m):
    return C0[m]+math.isqrt(54**2*(a*a+b*b))
@functools.lru_cache(None)
def trig(x):
    return cs(x,520*P)
def function(x,a,b,c):
    co,si=trig(x)
    return (2*co**2-1+a*co+b*si-c,-4*si*co-a*si+b*co)
@functools.lru_cache(None)
def interval(a,b,m):
    c=radius(a,b,m);u=a/10000;v=b/10000
    assert a*a+b*b<=4200**2
    lo,hi=-math.pi/6,math.pi/6
    def test(x):return math.cos(2*x)+u*math.cos(x)+v*math.sin(x)-c/1.e8
    for _ in range(52):
        q=(lo+hi)/2
        if -2*math.sin(2*q)-u*math.sin(q)+v*math.cos(q)>0:lo=q
        else:hi=q
    peak=(lo+hi)/2;scale=260*P/math.pi
    x,y,t=D(a)/10000,D(b)/10000,D(c)/100000000
    if test(peak)<0:
        k=round(peak*scale)
        val,slope=function(k,x,y,t)

        assert abs(k)*6<260*P and (val+slope**2/2).below(0)
        return None
    def zero(side):
        l=peak;r=math.copysign(math.pi/6,side)
        assert test(l)>0>test(r)
        for _ in range(55):
            m=(l+r)/2
            if test(m)>0:l=m
            else:r=m
        j=side*math.ceil(side*r*scale)
        for _ in range(3):
            val,grad=function(j,x,y,t)
            if val.b<=0 and (side*grad).below(0):break
            j+=side
        else:raise ValueError('unresolved crossing')
        assert abs(j)*6<260*P
        return j
    return zero(-1),zero(1)

def certify(m,be):
    vals=[]
    h,g=[abs(physical(be,f,'22.5'))for f in TAGS]
    r0=D(C0[m])/100000000
    for r in [D(0),D('.42')]:
        v=(GAMMA*g+r*h/D(2).sqrt())/(r0+D('.0054')*r)
        assert v.above(TARGET[m]);vals.append(v.decimal()[0])

    f,b,e=FAST[m]
    assert trig(f*100)[0].b<=r0.a

    assert (trig(b*100)[0]+1-r0).b<=r0.a

    j=tests(m)[0][0]
    assert interval(-j,j,m)is None and interval(-j,-j,m)is None
    for sign in [-1,1]:
        a0,b0=interval(j,j*sign,m)
        assert -50*e<=a0 and b0<=50*e

    assert GAMMA.above('.99992')
    return min(vals)
def arcs(m):
    records=[];families=[]
    for k,(x,y) in enumerate(tests(m)):
        for a,b in fo.variants(x,y):
            w=[interval(*z,m)for z in [(a,b),(-b,a),(-a,-b),(b,-a)]]
            assert all(s is None or (-65000<s[0]<=s[1]<65000) for s in w)
            for j,p in enumerate(w):
                records.append(dict(exclude=m,trial=k,a=a,b=b,unit=10000,c=radius(a,b,m),scale=10**8,
                         quadrant=j,left=''if p is None else p[0],right=''if p is None else p[1]))
            for j in range(4):families.append((k,tuple(w[j:]+w[:j])))
    return records,families
def intervals(tags):
    n=len(tags);period=P*130
    d=[[period if j>i else 0 for j in range(n)]for i in range(n)]
    for i in range(n):
        mask=0
        for j in range(i+1,i+n):
            cap=FAST[n][min(2,j-i-1)]*100
            pos=j%n
            d[i][pos]=min(d[i][pos],cap-period*(j//n))
            mask|=1<<((tags[pos]-j//n)%4)
            if mask&(mask>>2):break
    return d if fo.propagated(d,n)else None
def impossible(m,masks,small=False):
    log=[]
    for k,(w,count,tags)in enumerate(fo.classes(m)):
        lim=intervals(tags);stage=0;remaining=[]
        if lim is not None:
            ranges=[(0,16),(16,29),(29,len(tests(m)))]
            for stage,(a,b)in enumerate(ranges,1):
                remaining=fo.propagate(tags,lim,itertools.chain(remaining,fo.clauses(tags,masks,a,b,False)))
                if remaining is None:break
            else:raise ValueError(('uncertified',m,w,lim))
        log.append(dict(exclude=m,word=w,orbit=count,block=stage))
        if small and len(log)>=36 and sum(r['block']>0 for r in log):break
    assert small or sum(v['orbit']for v in log)==4**(m-1)
    return log

def unit():
    for m in [8,9]:
        assert interval(0,0,m)==fo_interval_check(m)
        for x,y in tests(m):
            assert x*x+y*y<=4200**2
            t=radius(x,y,m)-C0[m]
            assert t*t<=54*54*(x*x+y*y)<(t+1)**2
        for n in range(2,7):
            assert sum(k for u,k,tags in fo.classes(n))==4**(n-1)
    return {'probes':[len(tests(j))for j in [8,9]],'orbits':5}
def fo_interval_check(m):
    v=math.ceil(math.acos(C0[m]/1e8)*130000/math.pi)
    return -v,v
def run(work,trial):
    g=Path(work)/'calculations';path=g/'taps';path.mkdir(exist_ok=True,parents=True)
    source=g/'enclosure/bounds.csv';be=limits(source)
    summary=dict(start=utc(),trial=trial,beam=digest(source),tests=unit())
    proof=[];cases=[];checks=[];zones=[]
    for m in [8,9]:
        lo=certify(m,be)
        a,labels=arcs(m);proof+=a
        r=impossible(m,labels,trial);cases+=r
        z=upper_bound(be,m,path)
        assert F(z['sampled_diameter_upper_MNm'])<F('.1')
        short=collections.Counter(t['block']for t in r)
        report=dict(minimum=m+1,section_kNm='4' if m==8 else '4.5',reaction_kNm=5,
                    demand='9.2' if m==8 else '9.1',excluded=m,lower=lo,words=sum(t['orbit']for t in r),
                    classes=len(r),arcs=len(a),**{'exit_'+str(i):short[i]for i in range(4)})
        out=dict(**report,**z)
        checks.append(out)
        print(utc(),report,z['gain_upper'],flush=True)
    table(path/'tests.csv',proof);table(path/'orbits.csv',cases);table(path/'envelope.csv',checks)
    summary.update(finish=utc(),files={k:digest(path/(k+'.csv'))for k in ['tests','orbits','envelope','full_9','full_10']})
    save_json(path/'orbit_source.json',summary)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--unit',action='store_true');a.add_argument('--results',type=Path,default=OUT)
    a.add_argument('--trial',action='store_true')
    t=a.parse_args()
    if t.unit:print(unit())
    else:run(t.results,t.trial)
