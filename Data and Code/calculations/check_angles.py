from pathlib import Path
import argparse,csv,datetime,hashlib,json,itertools,math,os,sys
from functools import lru_cache
from collections import Counter
from fractions import Fraction as F
import numpy as np
DIR=Path(__file__).resolve().parents[1]
M=10**15
ONE=130000
def read(f):
    with f.open(encoding='utf-8-sig',newline='')as stream:return list(csv.DictReader(stream))
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='milliseconds')
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def require(ok,where):
    if not ok:raise ArithmeticError(str(where))
def pi_check():
    def bounds(d):
        x=sum(F((-1)**j,(2*j+1)*d**(2*j+1))for j in range(18))
        return x,x+F(1,37*d**37)
    a,b=bounds(5);c,d=bounds(239)
    q=F('3.1415926535897932384626')
    require(q<16*a-4*d<16*b-4*c<q+F(1,10**22),'Machin bounds')
    return q
PI=pi_check()
@lru_cache(None)
def trig(t,n):

    require(n%4==0,'grid')
    k,j=divmod(t%n,n//4)
    x=PI*2*j/n
    def part(i):
        a=sum((-1)**z*x**(2*z+i)/math.factorial(2*z+i) for z in range(13))

        require(F(2**26,math.factorial(26))+F(1,10**22)<F(1,2*M),'rounding budget')
        return round(M*a)
    a,b=part(0),part(1)
    return [(a,b),(-b,a),(-a,-b),(b,-a)][k]

def arc_test(row):
    x,y=int(row['a']),int(row['b'])
    r=int(row['sector']);A,B=[(x,y),(-y,x),(-x,-y),(y,-x)][r]
    k=int(row['c']);den=int(row['c_scale']);s=int(row['scale'])
    require(s==10000 and den==10**8 and A*A+B*B<=4200**2,'arc scale')
    require(0<=10*(k-96520000)and(10*(k-96520000))**2<=553**2*(x*x+y*y),'safe arc level')
    a,b,c=F(A,s),F(B,s),F(k,den)
    def sample(pos):
        C,S=(F(j,M)for j in trig(pos,520000));d,v=(F(j,M)for j in trig(2*pos,520000))
        return d+a*C+b*S-c,-2*v-a*S+b*C
    if int(row['empty']):


        q=1+a+b*b/(4*(2+min(a,0)))
        if q>=c:
            l=-43000;r0=43000
            while r0-l>1:
                t=(l+r0)//2
                if sample(t)[1]>0:l=t
                else:r0=t
            v,g=sample(l)
            require(v+F(5,M)+(abs(g)+F(6,M))**2/2<0,('inactive arc',row))
        require(not row['l_milli']and not row['r_milli'],'disabled')
        return None
    l=int(row['l_milli']);h=int(row['r_milli'])
    require(-260000<6*l<6*h<260000,'central concave interval')
    v1,d1=sample(l);v2,d2=sample(h)
    require(v1<-F(4,M) and v2<-F(4,M) and d1>F(6,M) and d2<-F(6,M),('bound',row))
    return (l,h)
def arcs(path):
    rows=read(path/'arcs.csv');dd={};done=set();tools=[]
    for r in rows:
        a,b=int(r['a']),int(r['b']);p=int(r['pair'])
        if (a,b)not in dd:dd[a,b]=[None]*4
        i=int(r['sector']);require((a,b,i)not in done,'duplicate sector');done.add((a,b,i))
        dd[a,b][i]=arc_test(r)
        if i==3:
            require(all((a,b,x)in done for x in range(4)),'incomplete arc')
            for i0 in range(4):
                z=dd[a,b][i0:]+dd[a,b][:i0]
                tools.append((p,z))
    require(len(dd)*4==len(rows)==len(done),'sectors')
    z=dd[350,350]
    require(z[1]is None and z[2]is None and all(max(abs(k)for k in pair)<=16250 for pair in [z[0],z[3]]),'adjacent pair')
    require(F(trig(21900,520000)[0]+1,M)<F('.9652'),'maximum single gap')
    require(F(trig(31100,520000)[0]+1,M)<F('.9304'),'maximum double gap')
    return tools
def representatives(n):

    m=(1<<(2*n))-1
    visited=bytearray(1<<(2*n));last=n-1
    for q in range(1<<(2*last)):
        a=q;total=0;s=0
        for _ in range(last):
            digit=a&3;total+=digit;a>>=2;s=(s<<2)|digit
        end=(3-total)%4;f=(q<<2)|end
        if visited[f]:continue
        rev=(end<<(2*last))|s;count=0
        for i in (f,rev):
            for _ in range(n):
                if not visited[i]:visited[i]=1;count+=1
                i=((i<<2)&m)|(i>>(2*last))
        w=''.join(str((f>>(2*(n-j-1)))&3)for j in range(n))
        c=[0]
        for v in w[:-1]:c.append((c[-1]+int(v))%4)
        yield w,c,count
def basegraph(c,tick):

    n=len(c)
    edges=[]
    for a in range(n):
        for b in range(a+1,a+n):
            if b==a+1:
                edges.append((b%n,a,ONE*(b//n)))
                gap=21900
            elif b==a+2:gap=31100
            else:
                inside={(c[q%n]-q//n)%4 for q in range(a+1,b)}
                if (0 in inside and 2 in inside)or(1 in inside and 3 in inside):break
                gap=32500
            edges.append((a,b%n,gap-ONE*(b//n)))
    if tick:edges=[(a,b,v//1000)for a,b,v in edges]
    x=[0]*n
    for _ in range(n):
        changed=False
        for a,b,v in edges:
            if x[b]>x[a]+v:
                x[b]=x[a]+v;changed=True
        if not changed:return edges
    return None
def initial(edges,n):
    a=np.full((n,n),10000000,np.int64);np.fill_diagonal(a,0)
    for i,j,t in edges:a[i,j]=min(a[i,j],t)
    require(relax(a),'no negative initial cycle')
    return a
def relax(a):
    for k in range(len(a)):
        np.minimum(a,a[:,k,None]+a[None,k,:],out=a)
        if a[k,k]<0:return False
    return np.all(a.diagonal()>=0)
def constraints(c,tools,low,high,tick):
    n=len(c)


    tags={i:(c[i%n]-i//n)%4 for i in range(-n,2*n)}
    candidate=[]
    for i in range(n):


        rows=[]
        for a in range(i,i-n,-1):
            if any(tags[k]==tags[a]for k in range(a+1,i+1)):continue
            for b in range(i+1,a+n):
                if any(tags[k]==tags[b]for k in range(i+1,b)):continue
                rows.append((a%n,b%n,tags[a],tags[b],ONE*(b//n-a//n)))
        candidate.append(rows)
    unit=1000 if tick else 1
    used=set()
    for pos,ar in tools:
        if not low<=pos<high:continue
        for rows in candidate:
            v=tuple((a,b,(ar[y][1]-ar[x][0]-r)//unit)for a,b,x,y,r in rows if ar[x]and ar[y])
            if v not in used:
                used.add(v);yield v

def filter_sets(d,checks):




    while True:
        changed=False;left=[]
        for clause in checks:
            if any(d[i,j]<=v for i,j,v in clause):continue
            c=[(i,j,v)for i,j,v in clause if v>=-d[j,i]]
            if not c:return None
            al,be,z=zip(*c)
            b=(d[:,al].T[:,:,None]+d[be,:][:,None,:]+np.array(z)[:,None,None]).max(axis=0)
            if np.any(b<d):
                np.minimum(b,d,out=d)
                if not relax(d):return None
                changed=True
            if len(c)>1:left.append(c)
        if not changed:return left
        checks=left

def check_grid(d,clauses,stats):
    choices=[(i,j,t,l)for l,terms in enumerate(clauses)for i,j,t in terms]
    n,m=len(d),len(clauses)
    if choices:I,J,R,H=np.array(choices,dtype=np.int64).T
    def visit(a):
        stats[0]+=1
        while True:
            if not relax(a):return
            size=a+a.T
            if not choices:break
            sat=a[I,J]<=R
            done=np.bincount(H[sat],minlength=m)>0
            open_arms=(R>=-a[J,I])&(~done[H])
            alive=np.bincount(H[open_arms],minlength=m)
            if np.any((alive==0)&(~done)):return
            single=open_arms&(alive[H]==1)
            if single.any():
                np.minimum.at(a,(I[single],J[single]),R[single]);continue
            break
        if not size.any():
            yield tuple(map(int,a[0]))
            return
        if choices and open_arms.any():



            width=a[I,J]+a[J,I]+1
            score=np.bincount(H[open_arms],weights=((R+a[J,I]+1)/width)[open_arms],minlength=m)
            group=np.where(done,np.inf,score).argmin()
            pick=np.where(open_arms&(H==group),a[I,J]-R,-1).argmax()
            i,j,b=I[pick],J[pick],R[pick]
        else:
            i,j=np.unravel_index(size.argmax(),size.shape)
            b=(a[i,j]-a[j,i])//2
        assert -a[j,i]<=b<a[i,j]
        f=a.copy();f[i,j]=b
        yield from visit(f)
        a[j,i]=-b-1
        yield from visit(a)
    yield from visit(d.copy())
def check_group(folder,tick,tools,trial):
    n=11 if tick else 10
    expected={v['pattern']:v for v in read(folder/('stages_'+str(n)+'.csv'))}
    labels=('02020212222','11122222222','02222122222')
    if trial and tick:
        expected={k:v for k,v in expected.items() if k in labels}
    direct=set()
    total=accepted=rejected=0;stats=[0];last=0
    for label,c,sz in representatives(n):
        if trial and tick and label not in labels:continue
        total+=sz;accepted+=1
        adj=basegraph(c,tick)
        if adj is None:
            require(label not in expected,('initial',label))
            rejected+=1;continue
        v=expected.pop(label)
        require(v['orientations']==''.join(map(str,c))and int(v['orbit'])==sz,'class')
        d=initial(adj,n);pending=[]
        for lo,hi in [(0,27),(27,52),(52,111)]:
            pending=filter_sets(d,itertools.chain(pending,constraints(c,tools,lo,hi,tick)))
            if pending is None:break
        if pending is not None:
            require(tick,('real unresolved',label))
            s0=len(direct)
            for t in check_grid(d,pending,stats):
                p=tuple((z+130*u)%520 for z,u in zip(t,c))
                direct.add((label,t,p))
            require(len(direct)-s0==int(v['direct']),('unexamined',label,s0,len(direct),int(v['direct'])))
        else:require(int(v['direct'])==0,'different direct list')
    require(not expected and (total==4**(n-1)or(trial and tick)),(total,len(expected)))
    if tick:
        def ints(s):return tuple(map(int,s.split()))
        items={(r['pattern'],ints(r['positions']),ints(r['phases']))for r in read(folder/'remaining.csv')}
        if trial:items={r for r in items if r[0] in labels}
        require(items==direct,'selected grid sweep' if trial else 'full grid sweep')
    print('Verified angular patterns',n,accepted,total,rejected,stats[0],len(direct),flush=True)
    return dict(n=n,patterns=accepted,words=total,initial=rejected,visits=stats[0],direct=len(direct))

def coeff(k,n):
    a,b=trig(k,n);x,y=trig(2*k,n)
    return a,-b,x,-y
def determinant(m):
    if len(m)==2:return m[0][0]*m[1][1]-m[1][0]*m[0][1]
    return sum((-1)**k*a*determinant([r[:k]+r[k+1:]for r in m[1:]])for k,a in enumerate(m[0]))
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def direct_clock(path,rec,beam):




    n=int(rec['period_ticks']);t=tuple(map(int,rec['ticks'].split()))
    require(n in (520,1040)and len(t)==(12 if n==520 else 11)and t==tuple(sorted(set(t)))and t[-1]<n,'clock')
    X=[coeff(3*k,n)for k in t]
    codes={(r['times'],r['signs']):int(r['kept'])
           for r in read(path/('full_'+rec['name']+'.csv'))}
    K=10**12
    gain=[[math.ceil(beam[f,'magnitude_'+e][1]*K)for f in ('3/26','3/13')]for e in ['7.5','10','22.5','30']]
    tops=0;kept=0;alln=0;residual=0
    for I in itertools.combinations(range(len(t)),4):
        A=[X[i]for i in I];det=determinant(A);d=abs(det)
        C=[[(-1)**(i+j)*determinant([row[:i]+row[i+1:]for row in A[:j]+A[j+1:]])for j in range(4)]for i in range(4)]
        require(all(dot(A[j],v)==(det if i==j else 0)for i,v in enumerate(zip(*C))for j in range(4)),'adjugate')
        r=max(sum(map(abs,v))for v in zip(*C))
        require(d>4*r and F(d-4*r,d)>F('0.999999999'),'nonzero determinant')
        unused=[x for i,x in enumerate(X)if i not in I]
        stamp=' '.join(str(t[i])for i in I)
        for s in itertools.product((1,-1),repeat=4):
            v=[dot(c,s)for c in C];qmax=sum(map(abs,v))
            pad=(qmax*(4*M*r+d)+d-4*r-1)//(d-4*r)
            hits=max(abs(dot(v,x))for x in unused)
            require(abs(hits-d)>pad,'inconclusive rounding at additional row')
            key=stamp,' '.join(str(j*s[0])for j in s)
            require(codes[key]==int(hits<d),'opposite basis did not match')
            alln+=1
            if hits>d:continue
            kept+=1
            residual=max(residual,math.ceil(F(pad*M,d)))
            m1=M*(math.isqrt(v[0]**2+v[1]**2)+1)+pad
            m2=M*(math.isqrt(v[2]**2+v[3]**2)+1)+pad
            for h,g in gain:
                numerator=h*m1+g*m2
                require(numerator<9*K*d,'gain')
                tops=max(tops,(numerator+d-1)//d)
    require(len(codes)*2==alln==2*int(rec['vertices_tried'])and kept==2*int(rec['retained']),'audit counts')
    require(F(rec['gain_upper'])<=F(tops,K)<F(rec['gain_upper'])+F(1,10**8),'second enclosure')
    return dict(name=rec['name'],signed_bases=alln,kept=kept,upper_rounded=str(F(tops,K)),rounding_units=residual)
def validate_support(be):
    a=be['3/26','magnitude_22.5'][0]
    b=be['3/13','magnitude_22.5'][0]
    req=F('9.0002')
    require(a>F('0.07138')and b>F('8.68801'),'physical gain')
    require(a*a>2*(F('.00553')*req)**2 and b*(1-2*(F('3.142')/520)**2)>F('.9652')*req,'all magnitudes')
    x=F(1,200)
    require(F('.999999')+2*x*(1+req)>F('1.1'),'decision gap')
    e,f,g,h=[be[t,'inverse_'+label][1]for t in ('3/26','3/13')for label in ('M','R')]
    p=be['3/26','magnitude_22.5'][1];q=be['3/13','magnitude_22.5'][1]
    l=((e*p+f)*x*F('.8'))**2+(g*(1+2*x+q*x*F('1.12'))+h*x*F('1.12'))**2
    require(l<F('.956')**2,'norm for both worlds')
def direct_proof(path,be):

    todo={(v['id'],j):tuple((j*int(t))%520 for t in v['phases'].split())
          for v in read(path/'remaining.csv')for j in (1,-1)}
    largest=F(0);lowest=F(1000);n=0
    for v in read(path/'obstructions.csv'):
        idx=v['index'],int(v['orientation'])
        t=todo.pop(idx)
        require(t==tuple(map(int,v['phases'].split())),('layout',idx))
        z=[int(v[k])for k in ['q1r','q1i','q2r','q2i']];s=int(v['factor'])
        require(s==10**10 and dot(z[:2],z[:2])<(s*F('.8'))**2 and dot(z[2:],z[2:])<(s*F('1.12'))**2,'coefficient norms')
        m=max(abs(dot(coeff(k,520),z))for k in t)+sum(map(abs,z))
        require(m<s*M,'signed record');largest=max(largest,F(m,s*M))
        i=int(v['t_star']);require(0<=i<520,'test phase')
        A=coeff(i,520)
        val=F(0)
        for j,tone in enumerate(['3/26','3/13']):
            ab=[be[tone,'transfer_22.5_'+part]for part in ('Re','Im')]
            q,w=z[j*2:j*2+2];a,b=A[j*2:j*2+2]
            val+=min(F((q*a+w*b)*v0+(q*b-w*a)*v1-(abs(v0)+abs(v1))*(abs(q)+abs(w)),s*M)
                     for v0,v1 in itertools.product(*ab))
        require(val>F('9.0002'),'counterexample for joint section and reaction errors')
        lowest=min(lowest,val);n+=1
    require(not todo and n,'remaining clock was skipped')
    return dict(verified=n,record_bound=str(largest),minimum_response=str(lowest))
def prepare(root,trial):
    path=root/'angles'
    be={(v['topic'][2:],v['quantity']):(F(v['lower']),F(v['upper']))for v in read(root/'enclosure/bounds.csv')if v['topic'].startswith('f=')}
    validate_support(be)
    c=arcs(path)
    recs=read(path/'designs.csv')
    require(len(recs)==2 and {v['period_ticks']for v in recs}=={'520','1040'},'clocks')
    return path,be,c,recs
def unit():
    require(trig(0,520)==(M,0)and trig(130,520)==(0,M),'axis')
    for n in [3,4,5,6]:
        require(sum(count for _,_,count in representatives(n))==4**(n-1),'words')

    import random
    g=random.Random(22511);count=0
    for k in range(48):
        n=5;d=initial([(i,j,0 if i>=j else 6)for i in range(n)for j in range(n)],n)
        clauses=[[(g.randrange(n),g.randrange(n),g.randrange(-4,4))for i in range(g.randint(1,4))]for j in range(6)]
        a=set()
        for u in itertools.combinations_with_replacement(range(7),n-1):
            t=(0,)+u
            if all(any(t[j]-t[i]<=b for i,j,b in h)for h in clauses):a.add(t)
        f=filter_sets(d,clauses)
        b=set()if f is None else set(check_grid(d,f,[0]))
        require(a==b,'exhaustive comparison')
        count+=len(a)
    return dict(tests=48,solutions=count)
def main(result,trial):
    g=result/'calculations'
    rec=dict(start=utc(),trial=trial,unit=unit())
    path,be,ar,recs=prepare(g,trial)
    rec['positive']=[direct_clock(path,r,be)for r in recs]
    rec['signs']=direct_proof(path,be)
    print('Upper and residual checks',rec['positive'],rec['signs'],flush=True)
    rec['patterns']=[check_group(path,t,ar,trial)for t in (False,True)]
    rec.update(finish=utc(),primary={k:sha(path/(k+'.csv'))for k in ('arcs','designs','obstructions','remaining')})
    (path/'independent.json').write_text(json.dumps(rec,ensure_ascii=False,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use unoptimised Python')
    p=argparse.ArgumentParser()
    p.add_argument('--unit',action='store_true');p.add_argument('--trial',action='store_true')
    p.add_argument('--results',type=Path,default=DIR/'results')
    opts=p.parse_args()
    if opts.unit:print(unit())
    else:main(opts.results,opts.trial)

