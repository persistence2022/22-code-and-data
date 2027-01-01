from pathlib import Path
from itertools import combinations,product,permutations
from functools import lru_cache
import sys,argparse,math,gzip,csv
from fractions import Fraction as Q
from dyadic import D,PI,U,raw
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'src'))
from common import OUT,readrows,table,save_json,utc,digest,read_json
N=520
R=10**6
T=10**10
EXACT=[0,104,208,416]
SIX=[0,15,32,77,94,109]
ALT=[0,79,95,141,237,331]
SCHEMES={'four':[0,27,70,97],'five':[0,104,208,312,416],'six':SIX,'six_long':ALT,
         'seven':[0,14,27,42,107,121,266],'eight':[0,23,70,81,104,266,335,358]}
REQUIRED={4:11399,5:10359,6:9689,7:9389}
ETA={4:'0.00440',5:'0.00485',6:'0.00518',7:'0.00534'}
@lru_cache(None)
def cs(k,size=N):
    assert size>=4 and size%4==0
    k=k%size
    quarter,j=divmod(k,size//4)
    theta=PI*(2*j)/size

    assert 2**80*U<math.factorial(80)
    margin=raw(-1,1)
    a=D(1);x=a;y=D(0)
    for n in range(1,80):
        a=a*theta/n
        z=-a if n%4 in (2,3)else a
        if n%2==0:x+=z
        else:y+=z
    x+=margin;y+=margin
    return ((x,y),(-y,x),(-x,-y),(y,-x))[quarter]
def row(k):
    a,b=cs(k%N);c,d=cs(2*k%N)
    return (a,-b,c,-d)
def sampled():
    exact=[]
    for k in range(N):
        q=row(k);approx=[]
        for v in q:

            n=(v.a*T+U//2)//U
            assert (n-1)*U<=v.a*T<=v.b*T<=(n+1)*U
            approx.append(n)
        exact.append(tuple(approx))
    return exact
def contract(lo,hi):


    m=len(lo)
    while True:
        if any(x>y for x,y in zip(lo,hi)):return None
        g=N-lo[-1]
        lows=tuple(max(lo[j]-max(0,j-i)*g for j in range(m))for i in range(m))
        highs=tuple(min((i+1)*g,min(hi[j]+max(0,i-j)*g for j in range(m)))for i in range(m))
        if lo==lows and hi==highs:return lows,highs
        lo,hi=lows,highs
def coverage(src,n):
    m=n-1;end=N-N//n
    trig=sampled()
    stack=[(1,(0,)*m,(end,)*m)]
    leaves=em=nodes=mx=top=tc=0

    residual=(2*PI/N)**2*D('8.1')/8
    assert residual.below('.00015')
    with gzip.open(src,'rt',encoding='ascii',newline='')as f:
        for row in csv.DictReader(f):
            idx,lo,hi=stack.pop()
            assert int(row['id'])==idx
            lab=row['action'];tc+=1
            subset=contract(lo,hi)
            if lab=='empty':
                assert subset is None
                em+=1
                continue
            a=tuple(int(row['a'+str(i+1)])for i in range(m))
            b=tuple(int(row['b'+str(i+1)])for i in range(m))
            assert all(0<=x<=y<=end for x,y in zip(a,b))
            if subset is not None:
                low,high=subset
                assert all(x<=p and q<=y for x,p,q,y in zip(a,low,high,b))
            if lab.startswith('split_'):
                j=int(lab[6:])
                assert 0<=j<m and b[j]-a[j]>=2
                mid=(a[j]+b[j])//2
                low=list(a);high=list(b)
                low[j]=high[j]=mid
                stack.extend([(2*idx+1,tuple(low),b),(2*idx,a,tuple(high))])
                continue
            assert lab=='leaf'
            i,j,k,l=(int(row[c])for c in ['u_re','u_im','v_re','v_im'])
            usq=i*i+j*j;vsq=k*k+l*l
            assert 100*usq<=441*R*R and 4*vsq<=9*R*R

            assert 8687*math.isqrt(vsq)-72*(math.isqrt(usq)+1)>=REQUIRED[n]*R
            total=abs(i)+abs(j)+abs(k)+abs(l)
            ids={0}
            for x,y in zip(a,b):ids.update(range(x,y+1))
            nodes+=len(ids)
            for p in ids:
                w,x,y,z=trig[p]
                nmax=abs(w*i+x*j+y*k+z*l)+total
                assert nmax*100000<=99982*T*R
                mx=max(mx,nmax)
            leaves+=1
            top=max(top,idx.bit_length()-1)
    assert not stack and leaves
    return dict(leaves=leaves,empty_boxes=em,tree_nodes=tc,max_depth=top,checked_sample_endpoints=nodes,
                max_endpoint=(D(mx)/(T*R)).decimal(15)[1],interpolation_error=residual.decimal(15)[1],
                max_continuous=(D(mx)/(T*R)+residual).decimal(15)[1])
def determinant(mat):
    n=len(mat);value=D(0)
    for perm in permutations(range(n)):
        cnt=sum(int(perm[i]>perm[j])for i,j in combinations(range(n),2))
        q=D((-1)**cnt)
        for k,index in enumerate(perm):q=q*mat[k][index]
        value+=q
    return value
def inverse(mat):
    den=determinant(mat)
    assert not den.contains(0)
    a=[]
    for i in range(4):
        t=[]
        for j in range(4):
            sub=[[v for p,v in enumerate(row)if p!=i]for q,row in enumerate(mat)if q!=j]
            t.append(((-1)**(i+j))*determinant(sub)/den)
        a.append(t)
    return a,den
def inner(a,b):return sum((x*y for x,y in zip(a,b)),D(0))


def test_schedule(ticks,folder,name,obtain_rows=False):
    rows=[row(3*t)for t in ticks]
    rec=[];dets=[];mx=0;max30=0;max12=0
    for ids in combinations(range(len(ticks)),4):
        inv,den=inverse([rows[i]for i in ids])
        dets.append(abs(den))
        for s in product((1,-1),repeat=3):
            x=[inner(t,(1,)+s)for t in inv]
            violated=next((j for j,t in enumerate(rows)if abs(inner(t,x)).above(1)),None)
            if violated is None:
                for j,t in enumerate(rows):
                    if j not in ids:assert abs(inner(t,x)).below(1)
            u=(x[0]**2+x[1]**2).sqrt()
            v=(x[2]**2+x[3]**2).sqrt()
            a=D('.072')*u+D('8.70')*v
            b=D('.098')*u+D('3.97')*v
            if violated is None:
                assert a.below('12') and b.below('6')
                mx=max(mx,a.b);max30=max(max30,b.b);max12=max(max12,u.b)
            rec.append(dict(active=' '.join(str(ticks[i])for i in ids),signs=' '.join(map(str,(1,)+s)),
                            outcome='retained'if violated is None else 'excluded',
                            contradicted_tick=''if violated is None else ticks[violated],
                            first_upper=u.decimal(18)[1],second_upper=v.decimal(18)[1],
                            factor_22_5_upper=a.decimal(18)[1],factor_30_upper=b.decimal(18)[1]))
    if obtain_rows:return rec
    if folder is not None:table(folder/('vertices_'+name+'.csv'),rec)
    A=raw(mx,mx);B=raw(max30,max30)
    tol=D('.05')/A
    assert B.below(A)
    return dict(name=name,n=len(ticks),ticks=ticks,seconds=[v/20 for v in ticks],corner_pairs=len(rec),
                retained_pairs=sum(v['outcome']=='retained'for v in rec),abs_det_min=min(dets,key=lambda t:t.a).decimal()[0],
                upper_22_5=raw(mx,mx).decimal()[1],upper_30=raw(max30,max30).decimal()[1],
                threshold_eta_lower=tol.decimal()[0],diameter_at_0p005_MNm=(raw(max(mx,max30),max(mx,max30))/100).decimal()[1])
def limits(src):
    bounds={(r['topic'],r['quantity']):raw(int(r['dyadic_lower']),int(r['dyadic_upper']))for r in readrows(src)if int(r['power'])==204}
    def value(f,k):return bounds[('f='+f,k)]
    for f,k,a in [('3/26','magnitude_22.5','.072'),('3/13','magnitude_22.5','8.70'),
                  ('3/26','magnitude_30','.098'),('3/13','magnitude_30','3.97'),
                  ('3/13','inverse_M','.898'),('3/13','inverse_R','.794'),('3/26','inverse_R','1.089')]:
        assert value(f,k).below(a)
    assert value('3/13','magnitude_22.5').above('8.687')
    return bounds
def obstruction(n):


    fc=1-(2*PI/520)**2/2
    m=D('1.05');eta=D(ETA[n]);w=D(Q(REQUIRED[n],1000))
    du=eta*D('2.1');dv=eta*D('1.5')
    budget=((D('.898')*m+D('.794')*dv)**2+(D('1.089')*du)**2).sqrt()
    assert (m-D('8.7')*dv).above(0)
    high=m+eta*w-(1-fc)*(m+D('8.7')*dv)
    low=m-eta*w
    assert high.above('1.1') and low.below('1') and budget.below('.951')
    return dict(n=n,m_MNm='1.05',noise_MNm=ETA[n],margin_coefficient=str(REQUIRED[n]/1000),
                high_lower_MNm=high.decimal()[0],other_upper_MNm=low.decimal()[1],norm_upper=budget.decimal()[1])
def verify_four():
    den=abs(determinant([row(3*t)for t in EXACT]))
    assert den.above('2.79')
    return dict(ticks=EXACT,seconds=[v/20 for v in EXACT],det_lower=den.decimal()[0])
def main(dest,trial=False):
    folder=Path(dest)/'calculations/sampling'
    enclosure=Path(dest)/'calculations/enclosure/bounds.csv'
    limits(enclosure)
    start=utc()
    summary=[]
    for n in ([4]if trial else [4,5,6,7]):
        src=folder/('lower_'+str(n)+'.csv.gz')
        assert digest(src)==read_json(folder/('cover_'+str(n)+'.json'))['sha256']
        rec=dict(**obstruction(n),**coverage(src,n),source=digest(src))
        summary.append(rec)
        print(rec,flush=True)
    table(folder/'lower.csv',summary)
    upper=[test_schedule(t,folder,name)for name,t in SCHEMES.items()]
    table(folder/'upper.csv',[dict(r,ticks=' '.join(map(str,r['ticks'])),seconds=' '.join(map(str,r['seconds'])))for r in upper])
    for r in upper:
        assert D(r['threshold_eta_lower']).above(ETA.get(r['n']-1,0))
    result=dict(start=start,finish=utc(),beam=digest(enclosure),lower=summary,trial=trial,
                noiseless=verify_four(),upper=upper)
    save_json(folder/'certificates.json',result)
    print('Verified',len(summary),'lower covers and',len(upper),'upper schedules')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--results',type=Path,default=OUT)
    p.add_argument('--trial',action='store_true')
    args=p.parse_args()
    main(args.results,args.trial)
