import argparse,math,sys,itertools,hashlib,json,functools
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from dyadic import D,U,PI,raw
from check_schedule import cs
from common import OUT,np,save_json,utc,table,digest
P=1000
L=130



ANG="""350 350
0 350
0 800
0 1200
0 1500
0 2000
0 2600
0 3100
0 3700
500 1900
600 1200
150 2500
80 2000
170 20
170 200
170 250
170 720
80 2110
0 160
0 250
100 50
40 150
50 2000
120 2800
200 1800
150 1500
200 2400
85 598
222 1315
238 1160
167 1196
55 2744
50 366
256 960
81 321
70 956
148 371
186 366
155 343
227 1265
197 1227
179 1088
210 1347
276 304
180 391
179 399
282 282
212 370
210 381
207 391
252 312
219 340
78 3572
37 273
227 927
18 2746
285 1529
55 3220
39 3572
58 3455
0 2864
276 1183
269 1520
165 1388
285 1298
53 2508
18 2508
150 1051
283 1080
277 1408
0 2390
277 1645
75 3337
193 1429
201 1101
163 1165
19 3455
189 989
160 954
139 2150
96 3454
336 336
335 337
335 335
330 338
330 337
153 1739
126 1455
331 331
321 341
126 1978
283 848
100 1440
255 359
58 1505
86 1550
72 1396
3 1414
85 1795
100 1679
241 1480
293 348
38 3338
113 1566
70 2390
308 344
113 1333
140 1857
35 2390
322 333
324 324"""
BASE=[tuple(map(int,x.split()))for x in ANG.splitlines()]
assert len(BASE)==len(set(BASE))==111
def variants(u,v):
    return [(u,v)]if not u or not v or u==v else [(u,v),(u,-v)]
def radius(a,b):

    return 96520000+math.isqrt(553**2*(a*a+b*b))//10
@functools.lru_cache(None)
def trig(x):
    return cs(x,520*P)
def function(x,a,b,c):
    co,si=trig(x)
    return (2*co**2-1+a*co+b*si-c,-4*si*co-a*si+b*co)
@functools.lru_cache(None)
def interval(a,b):




    c=radius(a,b);u=a/10000;v=b/10000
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
def all_arcs():
    rows=[];states=[]
    for i,(x,y)in enumerate(BASE):
        for a,b in variants(x,y):
            c=radius(a,b)
            seq=[interval(a,b),interval(-b,a),interval(-a,-b),interval(b,-a)]
            assert all(z is None or (-65*P<z[0]<=z[1]<65*P)for z in seq)
            for j,z in enumerate(seq):
                rows.append(dict(pair=i,a=a,b=b,scale=10000,c=c,c_scale=10**8,sector=j,
                   empty=int(z is None),l_milli=''if z is None else z[0],r_milli=''if z is None else z[1]))
            for k in range(4):states.append((i,tuple(seq[k:]+seq[:k])))
    r=interval(350,350)
    assert r[0]>=-16250 and r[1]<=16250
    assert interval(-350,-350)is None and interval(-350,350)is None
    assert interval(350,-350)[0]>=-16250 and interval(350,-350)[1]<=16250
    assert interval(0,0)[1]<=10950
    assert (trig(15550*2)[0]+D('.0348')).below('.9652')
    return rows,states

def classes(n):



    for head in itertools.product(range(4),repeat=n-1):
        if head[0] and 0 in head:continue
        w=(*head,(3-sum(head))%4)
        if min(w)<w[0]:continue
        if any(w[i:]+w[:i]<w for i in range(1,n)):continue
        r=w[::-1]
        if any(r[i:]+r[:i]<w for i in range(n)):continue
        orbit={t[i:]+t[:i]for t in (r,w)for i in range(n)}
        tags=[0]
        for v in w[:-1]:tags.append((tags[-1]+v)%4)
        yield ''.join(map(str,w)),len(orbit),tags

def propagated(d,n):
    for k in range(n):
        row=d[k]
        for i in range(n):
            u=d[i];b=u[k]
            for j in range(n):
                v=b+row[j]
                if v<u[j]:u[j]=v
            if u[i]<0:return False
    return True
def edge(d,i,j,c):

    if c>=d[i][j]:return True
    if c+d[j][i]<0:return False
    n=len(d);out=d[j]
    for row in d:
        h=row[i]+c
        for v in range(n):
            w=h+out[v]
            if w<row[v]:row[v]=w
    return True
def prefilter(tags,lattice):
    n=len(tags);step=1 if lattice else P;period=L*step
    d=[[period if j>i else 0 for j in range(n)]for i in range(n)]
    for i in range(n):
        mask=0
        for j in range(i+1,i+n):



            limit=(219 if j==i+1 else 311 if j==i+2 else 325)*step//10
            d[i][j%n]=min(d[i][j%n],limit-period*(j//n))
            mask|=1<<((tags[j%n]-j//n)%4)
            if mask&(mask>>2):break
    return d if propagated(d,n)else None
def clauses(tags,states,lo,hi,lattice):
    n=len(tags);period=L if lattice else L*P
    sectors=[(tags[i%n]-i//n)%4 for i in range(-n,2*n)]



    pairs=[]
    for cut in range(n):
        left={};right={}
        for i in range(n):
            x=cut-i;y=cut+1+i
            left.setdefault(sectors[x+n],x);right.setdefault(sectors[y+n],y)
        pairs.append([(cc,dd,x%n,y%n,y//n-x//n)for cc,x in left.items()for dd,y in right.items()if y-x<n])
    done=set()
    for idx,s in states:
        if idx<lo or idx>=hi:continue
        b=[[(v[1]-u[0])//(P if lattice else 1)if u and v else None for v in s]for u in s]
        for entries in pairs:
            options=tuple((i,j,b[p][q]-hop*period)for p,q,i,j,hop in entries if b[p][q]is not None)
            if options not in done:
                done.add(options);yield options
def valid(d,arms):

    keep=[]
    for i,j,b in arms:
        if d[i][j]<=b:return None
        if -d[j][i]<=b:keep.append((i,j,b))
    return keep
def propagate(tags,d,checks,max_rounds=18):
    n=len(tags);count=0
    for _ in range(max_rounds):
        changed=False;later=[]
        for choices in checks:
            keep=valid(d,choices)
            if keep is None:continue
            if not keep:return None
            if len(keep)==1:
                if not edge(d,*keep[0]):return None
                count+=1;changed=True;continue


            new=[]
            for s in range(n):
                for t in range(n):
                    u=d[s][t]
                    high=-10**9
                    for i,j,b in keep:
                        w=d[s][i]+b+d[j][t]
                        if w>high:high=w
                        if high>=u:break
                    if high<u:new.append((s,t,high))
            for pos in new:
                if not edge(d,*pos):return None
            count+=len(new);changed|=bool(new)
            later.append(keep)
        if not changed:return later
        checks=later
    return checks

def enumerate_integer(d,tests,stats,level=0):
    stats['nodes']+=1;stats['max_depth']=max(level,stats['max_depth'])
    n=len(d)
    while True:
        follow=[];changed=False;best=None;score=1.e8
        for t in tests:
            active=valid(d,t)
            if active is None:continue
            if not active:return
            if len(active)==1:
                if not edge(d,*active[0]):return
                changed=True
            else:
                follow.append(active)

                z=sum((v+d[j][i]+1)*100000//(1+d[i][j]+d[j][i])for i,j,v in active)
                if z<score:score=z;best=active
        tests=follow
        if not changed:break
    if best is None:
        w,i,j=max((d[i][j]+d[j][i],i,j)for i in range(n)for j in range(i+1,n))
        if w==0:
            assert all(d[0][k]==-d[k][0]for k in range(n))
            yield tuple(d[0])
            return
        b=(d[i][j]-d[j][i])//2
        best=[(i,j,b),(j,i,-b-1)]
    for i,j,v in sorted(best,key=lambda f:f[2]-d[f[0]][f[1]]):
        q=[a.copy()for a in d]
        if edge(q,i,j,v):yield from enumerate_integer(q,tests,stats,level+1)
        if not edge(d,j,i,-v-1):return

def one_chart(code,tags,d,states,lattice):


    cuts=[];acc=Counter()
    for z,(i,j)in enumerate([(0,27),(27,52),(52,len(BASE))],1):
        if not lattice and z>1:break
        cuts=propagate(tags,d,itertools.chain(cuts,clauses(tags,states,i,j,lattice)))
        if cuts is None:return z,[],acc
    if not lattice:raise ArithmeticError('A possible real clock remains for '+code)
    samples=list(enumerate_integer(d,cuts,acc))
    assert len(samples)==len(set(samples))
    return (5 if samples else 4),samples,acc
def unit():

    import random
    r=random.Random(446749);cases=0;closures=0
    for n in range(3,7):
        for _ in range(18):
            d=[[0 if j<=i else 5 for j in range(n)]for i in range(n)]
            tests=[[(r.randrange(n),r.randrange(n),r.randint(-3,3))for v in range(r.randint(1,4))]for k in range(8)]
            expect=set()
            for t in itertools.combinations_with_replacement(range(6),n-1):
                p=(0,)+t
                if all(any(p[j]-p[i]<=b for i,j,b in arm)for arm in tests):expect.add(p)
            for i,j,b in itertools.chain.from_iterable(tests):
                m=[a.copy()for a in d];v=[a.copy()for a in d];v[i][j]=min(v[i][j],b)
                ok=edge(m,i,j,b)
                assert propagated(v,n)==ok
                if ok:assert v==m
                closures+=1
            left=propagate(range(n),d,tests)
            got=set()if left is None else set(enumerate_integer(d,left,Counter()))
            assert got==expect
            cases+=1
    return dict(small_instances=cases,closures=closures)
def run(root,trial):
    out=Path(root)/'calculations/angles';out.mkdir(parents=True,exist_ok=True)
    rec=dict(start=utc(),trial=trial,unit=unit())
    rows,states=all_arcs()
    table(out/'arcs.csv',rows)
    rec.update(templates=len(BASE),arc_sha=digest(out/'arcs.csv'))
    data=[];remaining=[]
    for n,lattice in [(10,False),(11,True)]:
        summary=[];counts=Counter();checksum=hashlib.sha256()
        for code,multiplicity,tags in classes(n):
            if trial and n==11 and code not in ('02020212222','11122222222','02222122222'):continue
            mat=prefilter(tags,lattice)
            if mat is None:stage=0;sols=[];steps=Counter()
            else:
                stage,sols,steps=one_chart(code,tags,mat,states,lattice)
                summary.append(dict(n=n,pattern=code,orientations=''.join(map(str,tags)),
                     orbit=multiplicity,round=stage,integer_nodes=steps['nodes'],depth=steps['max_depth'],direct=len(sols)))
                for choice in sorted(sols):
                    assert choice[0]==0 and all(0<=a<=b<=L for a,b in zip(choice,choice[1:]))
                    seq=[(j+L*m)%520 for j,m in zip(choice,tags)]
                    remaining.append(dict(id=len(remaining)+1,pattern=code,positions=' '.join(map(str,choice)),phases=' '.join(map(str,seq))))
            checksum.update((code+' '+str(multiplicity)+' '+str(stage)+'\n').encode())
            counts['patterns']+=1;counts['multiplicity']+=multiplicity
            counts['round_'+str(stage)]+=1;counts['direct']+=len(sols)
            if counts['patterns']%10000==0:print(utc(),n,counts['patterns'],counts['direct'],flush=True)
        if not trial or n==10:assert counts['multiplicity']==4**(n-1)
        if n==10:assert not counts['direct']
        table(out/('stages_'+str(n)+'.csv'),summary)
        item=dict(counts,word_hash=checksum.hexdigest(),n=n,grid=lattice)
        rec[str(n)]=item
        data.append(dict(n=n,grid=int(lattice),patterns=counts['patterns'],words=counts['multiplicity'],**{
                         'excluded_'+str(k):counts['round_'+str(k)]for k in range(5)},
                         residual_patterns=counts['round_5'],direct=counts['direct']))
        print(utc(),item,flush=True)
    table(out/'coverage.csv',data)
    assert remaining
    table(out/'remaining.csv',remaining)
    rec.update(finish=utc(),retained_sha=digest(out/'remaining.csv'))
    save_json(out/'geometry.json',rec)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    ap=argparse.ArgumentParser()
    ap.add_argument('--unit',action='store_true');ap.add_argument('--trial',action='store_true')
    ap.add_argument('--results',type=Path,default=OUT)
    args=ap.parse_args()
    if args.unit:print(unit(),len(all_arcs()[0]))
    else:run(args.results,args.trial)

