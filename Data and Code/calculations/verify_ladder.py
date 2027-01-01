from pathlib import Path
from decimal import Decimal as D
from fractions import Fraction as Q
from itertools import product,combinations
from math import comb,isfinite
from functools import lru_cache
from collections import Counter,defaultdict
import argparse,csv,json,hashlib,datetime,random
LENGTHS=('7.5','10','22.5','30')
ARMS=('spectrum','finite')
LEVELS=('M','MR','MR_UH','MR_UH_sync')
CENTER=D(230)
LOW=D('218.5')
HIGH=D('241.5')
WIDTH={'spectrum':.0019184362533005964,'finite':.009123122048806954}
STATES=frozenset([-1,0,1])

def sha(p):
    with p.open('rb')as h:return hashlib.file_digest(h,'sha256').hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def store(p,values):
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',encoding='utf-8-sig',newline='')as f:
        w=csv.DictWriter(f,list(values[0]))
        w.writeheader();w.writerows(values)
def accept(y):
    if y<=LOW:return frozenset([-1])
    if y<CENTER:return frozenset([-1,0])
    if y==CENTER:return frozenset([0])
    if y<HIGH:return frozenset([0,1])
    return frozenset([1])
def ordered(a,b,level):
    return (D(a['M'])<=D(b['M'])and
           (level=='M'or D(a['R'])<=D(b['R'])) and
           ('UH'not in level or (a['U'],a['H'])==(b['U'],b['H']))and
           ('sync'not in level or D(a['R_at_M'])<=D(b['R_at_M'])))
@lru_cache(None)
def exact(a,b):
    return Q(sum(comb(a+b,j)for j in range(b+1)),2**(a+b))
@lru_cache(None)
def cp(n,k,nom=80):

    if k==0:return 0,0
    den=2**54
    def too_low(t):

        r=den-t
        if k*2<=n:
            v=sum(comb(n,i)*t**i*r**(n-i)for i in range(k))
            return nom*v>(nom-1)*den**n
        v=sum(comb(n,i)*t**i*r**(n-i)for i in range(k,n+1))
        return nom*v<den**n
    a,b=0,den
    while a+1<b:
        m=(a+b)//2
        if too_low(m):a=m
        else:b=m
    return Q(a,den),Q(b,den)
def gap(n,a,b):
    return tuple(u+v-1 for u,v in zip(cp(n,a),cp(n,n-b)))
def undominated(pairs):
    return {v for v in pairs if not any(a<=v[0]and b>=v[1]and(a,b)!=v for a,b in pairs)}

def make_graph(sig,allowed,level):
    pp={t:{s for s in sig if ordered(sig[s],sig[t],level)} for t in sig}
    ban={s for s in sig if not all(allowed[s])}
    adj={s:set()for s in sig}
    for t,pre in pp.items():
        if t in ban:continue
        for s in pre-ban:
            if any(min(l)>max(r)for l,r in zip(allowed[s],allowed[t])):
                adj[t].add(s);adj[s].add(t)
    return pp,ban,adj
def cover_engine(adj):



    @lru_cache(None)
    def solve(a):
        pairs={k:(adj[k]&a)for k in sorted(a)}
        live=frozenset(k for k,b in pairs.items()if b)
        if not live:return frozenset()
        leaves=[k for k in sorted(live)if len(pairs[k])==1]
        if leaves:


            kill=pairs[leaves[0]]
            return frozenset(kill)|solve(live-kill)
        comp={min(live)}
        while True:
            old=len(comp)
            comp.update(set().union(*(pairs[j] for j in list(comp))))
            if len(comp)==old:break
        if len(comp)!=len(live):return solve(frozenset(comp))|solve(live-comp)
        v=max(live,key=lambda k:(len(pairs[k]),k))
        on=frozenset([v])|solve(live-{v})
        if len(on)<=len(pairs[v]):return on
        off=frozenset(pairs[v])|solve(live-pairs[v])
        return on if len(on)<=len(off)else off
    return solve

def rescored(alltags,pp,allowed,keep):
    policy={}
    for t in alltags:
        sel=keep&pp[t]
        policy[t]=tuple(max((min(allowed[s][j])for s in sel),default=-1)for j in range(len(allowed[t])))
    assert all(all(x<=y for x,y in zip(policy[s],policy[t]))for t in alltags for s in pp[t])
    ok={t for t in alltags if all(x in r for x,r in zip(policy[t],allowed[t]))}
    assert keep<=ok
    return ok,policy
def enumerate_sets(sig,allowed,level,F):
    tags=set(sig)
    good=tags-F
    pp,ban,adj=make_graph(sig,allowed,level)
    records=[];keep={};a_min={}
    mine=cover_engine(adj)
    for k in range(1+len(F)):
        for u in combinations(sorted(F),k):
            selected=set(u)
            feasible=not (selected&ban or any(adj[x]&selected for x in selected))
            row=dict(kept=' '.join(u),b=k,compatible=int(feasible),min_a=None,excluded='')
            if feasible:
                forbidden=good&(ban|set().union(*(adj[t]for t in u)))
                excluded=forbidden|mine(frozenset(good-forbidden))
                choose=selected|(good-excluded)
                assert not any(adj[x]&choose for x in choose)
                a=len(excluded)
                row.update(min_a=a,excluded=' '.join(sorted(excluded)))
                key=(a,k)
                if key not in keep:keep[key]=choose
                a_min[k]=min(a_min.get(k,len(tags)),a)
            records.append(row)
    assert len(records)==2**len(F)
    front=undominated(keep)
    policies={}
    for key in sorted(front):
        ok,p=rescored(tags,pp,allowed,keep[key])
        assert len(good-ok)==key[0] and len(F&ok)==key[1]
        policies[key]=p
    count=mine.cache_info().misses
    mine.cache_clear()
    return policies,records,count

def load(folder,group):
    raw=read(folder/'signals.csv')
    sig={t['tag']:t for t in raw};assert len(sig)==len(raw)
    n=len(sig)
    assert n>0 and all(t['cohort']==group for t in raw)
    assert all(D(t['R_at_M'])<=D(t['R']) and D(t['M_at_R'])<=D(t['M'])for t in raw)
    obs=read(folder/'obligations.csv')
    sets={}
    for row in obs:
        t=row['tag'];e=str(D(row['ell']).normalize())
        if 'E'in e:e=str(int(D(e)))
        assert e in LENGTHS and row['cohort']==group and (t,e)not in sets
        assert D(row['old'])==D(sig[t]['M']) and (row['U'],row['H'])==(sig[t]['U'],sig[t]['H'])
        sets[t,e]=STATES.intersection(*(accept(D(row[r]))for r in ('standard','refined','native')))
    assert len(sets)==4*n
    allowed={s:[sets[s,e]for e in LENGTHS]for s in sig}
    F={a:set()for a in ARMS}
    issued={}
    for row in read(folder/'decisions.csv'):
        name,t=row['method'],row['tag']
        e=str(float(row['ell'])).removesuffix('.0')
        assert row['cohort']==group and (name,t,e)not in issued and name in ARMS
        scale=float(sig[t]['M'])*float(e)/15.
        q=WIDTH[name]
        assert scale>0 and q==float(row['guard'])
        d=(float(row['forecast'])-230.)/scale
        assert isfinite(d)
        action=int(d>q)-int(d< -q)
        issued[name,t,e]=action
        assert int(row['action'])==action
        if action not in sets[t,e]:F[name].add(t)
    assert len(issued)==8*n
    return sig,allowed,F
def audit(src,out,group):
    sig,sets,fail=load(src,group)
    n=len(sig)
    info=[];witness=[];paths=[];groups=[]
    for arm in ARMS:
        F=fail[arm]
        gate=True
        for level in LEVELS:
            schedules,records,work=enumerate_sets(sig,sets,level,F)
            trial=dict(cohort=group,scheme=level,method=arm)
            rate=max(exact(*key)for key in schedules)
            count=min(a-b for a,b in schedules)+len(F)
            low=min(gap(n,*key)[0]for key in schedules)
            high=min(gap(n,*key)[1]for key in schedules)
            gate &= rate<=Q(1,40)
            info.append(dict(**trial,n=n,wave_fail=len(F),min_fail=count,subsets=len(records),
                compatible=sum(r['compatible']for r in records),branches=work,p_exact=str(rate),
                p=float(rate),lower_low=str(low),lower_high=str(high),lower=float(low),
                reject=int(gate)if group=='Z'and n==128 else ''))
            paths.extend(dict(**trial,**r)for r in records)
            for (a,b),p in schedules.items():
                groups.append((level,arm,a,b))
                for tag,q in p.items():witness.append(dict(**trial,a=a,b=b,tag=tag,action=' '.join(map(str,q))))


    reported=read(src/'frontier.csv')
    assert sorted(groups)==sorted((q['scheme'],q['method'],int(q['a']),int(q['b']))for q in reported)
    ref=read(src/'ladder.csv')
    assert len(ref)==len(info)==8
    for row in info:
        r,=[q for q in ref if (q['method'],q['scheme'])==(row['method'],row['scheme'])]
        assert (row['wave_fail'],row['min_fail'])==(int(r['fail']),int(r['g_min']))
        assert Q(row['p_exact'])==Q(int(r['p_num']),int(r['p_den']))
        assert abs(row['lower']-float(r['lower']))<5.e-14
        assert str(row['reject'])==r['pass_step']
    store(out/'checks.csv',info);store(out/'subsets.csv',paths);store(out/'rules.csv',witness)
    print(group,'checked',len(info),'tests,',len(paths),'subsets and',len(witness),'witness rows',flush=True)
    files=['signals','obligations','decisions','frontier','ladder']
    return dict(group=group,n=n,subsets=len(paths),witnesses=len(witness),inputs={f:sha(src/(f+'.csv')) for f in files})
def unit():
    cases=0;count=0
    rng=random.Random(753117)
    for j in range(54):
        n=j%5+1
        k=(j%2)+1
        x={str(i):dict(M=rng.randint(1,2),R=rng.randint(0,3),U=20,H=rng.randint(4,5),R_at_M=1)for i in range(n)}
        opts=[accept(D(str(t)))for t in [170,218.5,220,230,237,241.5,259]]+[frozenset()]
        s={i:[rng.choice(opts)for _ in range(k)]for i in x}
        f={i for i in x if rng.random()<.4}
        level=LEVELS[j%4]
        p,_,_=enumerate_sets(x,s,level,f)
        pairs=set()
        for raw in product((-1,0,1),repeat=k*n):
            count+=1
            z={t:raw[k*int(t):k*(int(t)+1)]for t in x}
            if any(ordered(x[i],x[l],level)and any(a>b for a,b in zip(z[i],z[l]))for i in x for l in x):continue
            good={t for t in x if all(a in ok for a,ok in zip(z[t],s[t]))}
            pairs.add((len(set(x)-f-good),len(f&good)))
        assert set(p)==undominated(pairs)
        cases+=1
    assert exact(0,0)==1 and exact(4,1)==Q(6,32)
    for n in [1,39,80,128]:
        assert cp(n,0)==(0,0)
        a,b=cp(n,n)
        assert a**n<=Q(1,80)<=b**n
    return dict(cases=cases,policies=count)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--results',type=Path,default=Path(__file__).resolve().parents[1]/'results')
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--groups',nargs='+',choices=('C','J','Y','Z'),default=['C','J','Y','Z'])
    p.add_argument('--unit',action='store_true')
    args=p.parse_args()
    if not __debug__:raise RuntimeError('Run with assertions enabled.')
    if args.unit:print(unit())
    else:
        first=datetime.datetime.now(datetime.timezone.utc).isoformat()
        rec=[audit(args.results/'calculations'/g,args.out/g,g)for g in args.groups]
        args.out.mkdir(exist_ok=True,parents=True)
        (args.out/'audit.json').write_text(json.dumps(dict(start=first,verified=rec,program=sha(Path(__file__))),indent=2),'utf8')
