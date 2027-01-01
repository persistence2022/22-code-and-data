from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from common import OUT,table,readrows,utc,digest,read_json,save_json
import argparse,itertools,math,json,numpy as np,functools,collections
from mpmath import iv as I
from fractions import Fraction as F
P=130000
bounds={8:(27800,39500,42000),9:(25100,35600,38000)}
base={8:94420000,9:95460000}
def critical(x,y):
    a,b=x/1.e4,y/1.e4
    u,v=-math.pi/6,math.pi/6
    for j in range(60):
        r=(u+v)/2
        if 2*math.sin(2*r)+a*math.sin(r)-b*math.cos(r)>0:v=r
        else:u=r
    return I.mpf(str((u+v)/2))
def testarc(a,b,c,left,right):
    assert a*a+b*b<=4200**2
    u,v,d=[I.mpf(t)/k for t,k in [(a,10000),(b,10000),(c,10**8)]]

    def value(x):
        f=I.cos(2*x)+u*I.cos(x)+v*I.sin(x)-d
        g=-2*I.sin(2*x)-u*I.sin(x)+v*I.cos(x)
        return f,g
    if left==right=='':
        r=critical(a,b)
        f,g=value(r)
        assert f+g*g/2<0
        return None
    a0,a1=int(left),int(right)
    assert -P//3<a0<a1<P//3
    for sign,x in [(-1,a0),(1,a1)]:
        f,g=value(I.pi*x/(2*P))
        assert f<=0 and sign*g<0
    return a0,a1
def probes(m,rows):
    I.dps=45
    gap1,gap2,span=bounds[m]
    c=I.mpf(base[m])/10**8
    assert I.cos(I.pi*gap1/(2*P))<c
    assert I.cos(I.pi*gap2/(2*P))+1-c<c
    out=[];old=-1;adjacent=False
    for start in range(0,len(rows),4):
        chunk=rows[start:start+4];r=chunk[0]
        assert [s['quadrant']for s in chunk]==list('0123')
        pair=(int(r['a']),int(r['b']));a,b=pair
        assert all((int(s['a']),int(s['b']))==pair for s in chunk)
        d=int(r['c'])
        assert all(int(s['c'])==d for s in chunk)
        assert 0<=d-base[m]<=54*math.sqrt(a*a+b*b)+1e-8
        assert (d-base[m])**2<=54**2*(a*a+b*b)
        pts=[]
        for p in chunk:
            pts.append(testarc(a,b,d,p['left'],p['right']))
            a,b=-b,a
        if pts[1] is None and pts[2] is None and all(p==None or max(map(abs,p))*2<=span for p in pts):
            adjacent=True
        for k in range(4):out.append((int(r['trial']),pts[k:]+pts[:k]))
    assert adjacent
    return out
def rotations(n):
    count=collections.Counter()
    for v in itertools.product(range(4),repeat=n-1):
        s=''.join(map(str,v))+str((-1-sum(v))%4)
        double=s+s;mirror=double[::-1]
        count[min(q[j:j+n]for q in (double,mirror)for j in range(n))]+=1
    return count
def closure(d):

    for k in range(len(d)):
        d=np.minimum(d,d[:,k,None]+d[None,k,:])
        if np.min(np.diag(d))<0:return None
    return d
def start(word):
    n=len(word);t=[0]
    for c in word:t.append((t[-1]+int(c))%4)
    assert t[-1]==3

    t=t[:-1];t+= [(k-1)%4 for k in t]
    d=np.full((n,n),P,dtype='int64')
    for j in range(n):
        d[j,j]=0
        if j:d[j,j-1]=0
        for k in range(1,n):
            interior=t[j+1:j+k]
            if any((v+2)%4 in interior for v in interior):continue
            cap=bounds[n][min(k-1,2)]-P*int(j+k>=n)
            d[j,(j+k)%n]=min(cap,d[j,(j+k)%n])
    return t[:n],closure(d)
def clauses(d,t,arc,maxk):

    n=len(t)
    idx=range(-n,n*2)
    t3={z:(t[z%n]-z//n)%4 for z in idx}
    pairs=[]
    for j in range(n):

        seen_l={};seen_r={}
        for i in range(n):
            seen_l.setdefault(t3[j-i],j-i)
            seen_r.setdefault(t3[j+1+i],j+1+i)
        pairs.append([(a,b,i%n,k%n,(k//n-i//n)*P)for a,i in seen_l.items()for b,k in seen_r.items()if k-i<n])
    seen=set()
    for k,iv in arc:
        if k>=maxk:break
        for ps in pairs:
            trial=[]
            for a,b,i,j,z in ps:
                if iv[a] is None or iv[b]is None:continue
                v=iv[b][1]-iv[a][0]-z
                if d[i,j]<=v:break
                if v>=-d[j,i]:trial.append((i,j,v))
            else:
                if not trial:yield ();return
                code=tuple(sorted(trial))
                if code not in seen:
                    yield code;seen.add(code)
def split_all(d,tests,depth,stats):
    stats[0]+=1;stats[1]=max(stats[1],depth)
    while d is not None:
        rest=[];change=False
        for clause in tests:
            if any(d[i,j]<=k for i,j,k in clause):continue
            live=[(i,j,k)for i,j,k in clause if k>=-d[j,i]]
            if not live:return
            if len(live)==1:
                i,j,k=live[0];d[i,j]=k;change=True
            else:rest.append(live)
        if not change:break
        d=closure(d);tests=rest
    if d is None:return
    if not rest:raise ValueError('Unexcluded combination')

    def rank(row):
        return (len(row),-min(d[i,j]-k for i,j,k in row))
    best=min(rest,key=rank)
    for i,j,k in best:
        d2=d.copy()
        d2[i,j]=k;new=closure(d2)
        if new is not None:split_all(new,rest,depth+1,stats)

def vertices(path,row):
    taps=[int(x)for x in row['ticks'].split()]
    f=readrows(path/('full_'+row['n']+'.csv'))
    assert len(f)==math.comb(len(taps),4)*8
    named={};limit=0.
    for r in f:
        key=tuple(map(int,r['times'].split()))+tuple(map(int,r['signs'].split()))
        assert key not in named
        named[key]=r
    y=np.asarray(taps)*6*np.pi/520
    M=np.c_[np.cos(y),-np.sin(y),np.cos(2*y),-np.sin(2*y)]
    maxerr=0.;kept=0;fractional=[]
    for ii in itertools.combinations(range(len(taps)),4):
        for s in itertools.product((-1,1),repeat=4):
            x=np.linalg.solve(M[list(ii)],s)
            a,b=np.linalg.norm(x[:2]),np.linalg.norm(x[2:])
            z=np.abs(M@x);z[list(ii)]=0
            assert abs(max(z)-1)>1e-11
            sig=tuple(taps[j]for j in ii)+tuple(s[0]*q for q in s)
            r=named[sig]
            assert int(r['kept'])==int(max(z)<1)
            if max(z)<1:
                kept+=1
                e=max(abs(a-float(r['first_upper'])),abs(b-float(r['second_upper'])))
                maxerr=max(maxerr,e)
                assert e<1e-9
                for key,v in r.items():
                    if key.startswith('gain_'):fractional.append(F(v))
    assert kept==2*int(row['retained']) and max(fractional)==F(row['gain_upper'])
    assert F(row['lower'])>F(row['demand'])>max(fractional)
    assert 2*(F(row['section_kNm'])+F(row['reaction_kNm'])*max(fractional))<100
    return dict(bases=2*len(f),signed_vertices=kept,abs_error=maxerr)
def unit():
    a=np.array([[0,3,9],[0,0,3],[0,0,0]],dtype=np.int64)
    b=closure(a);assert b[0,2]==6
    key=[[(0,1,1),(1,2,1)],[(2,0,-5)]]
    st=[0,0];split_all(b.copy(),key,0,st)
    try:split_all(b.copy(),key[:1],0,[0,0])
    except ValueError:pass
    else:raise AssertionError('Suppressed feasible branch')
    assert sum(rotations(4).values())==64
    return True
def run(work,sample):
    path=work/'calculations/taps'
    stamp=read_json(path/'orbit_source.json')
    assert bool(stamp['trial'])==sample
    assert all(digest(path/(k+'.csv'))==v for k,v in stamp['files'].items())
    checks=[]
    for row in readrows(path/'envelope.csv'):
        m=int(row['excluded']);rec=vertices(path,row)
        records=[s for s in readrows(path/'tests.csv') if int(s['exclude'])==m]
        rays=probes(m,records);print(m,rec,'arcs',len(rays),flush=True)
        mult=rotations(m)
        qs=[(r['word'],int(r['orbit']),int(r['block']))for r in readrows(path/'orbits.csv') if int(r['exclude'])==m]
        assert sample or len(qs)==len(mult)==len(set(a for a,b,c in qs))
        assert all(mult[w]==cnt for w,cnt,b in qs)
        visited=branches=deep=0
        for w,cnt,b in qs:
            t,d=start(w)
            if d is None:continue
            visited+=1
            assert b in (1,2,3)
            allrows=list(clauses(d,t,rays,[0,16,29,100000][b]))
            st=[0,0]
            split_all(d,allrows,0,st)
            branches+=st[0];deep=max(deep,st[1])
        print(m,len(qs),visited,branches,deep,flush=True)
        checks.append(dict(excluded=m,full_orbits=len(mult),checked=len(qs),live=visited,branches=branches,depth=deep,
              intervals=len(records),**rec))
    assert len(checks)==2
    table(path/'partition.csv',checks)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--results',type=Path,default=OUT);p.add_argument('--unit',action='store_true')
    p.add_argument('--trial',action='store_true')
    a=p.parse_args();print('unit',unit())
    if not a.unit:run(a.results,a.trial)
