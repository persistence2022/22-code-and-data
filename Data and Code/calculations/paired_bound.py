from fractions import Fraction as F
from math import comb
from functools import lru_cache
from pathlib import Path
import sys,json,csv,argparse,datetime
from itertools import product

LEVEL=F(1,40)
D=1<<18
def read(path):
    with path.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def table(path,v):
    with path.open('w',encoding='utf-8-sig',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(v[0]));w.writeheader();w.writerows(v)
def stamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='milliseconds')
@lru_cache(None)
def binomial(n):
    return tuple(comb(n,i)for i in range(n+1))
def threshold(n,t):
    if n<1 or not 0<t<=1:raise ValueError('Invalid tail order or number of trials')

    ans=[]
    for k in range(n+1):
        u=0;tot=1<<k
        for a,s in enumerate(binomial(k)):
            if (tot-u)*t.denominator<=t.numerator*tot:
                ans.append(a);break
            u+=s
        else:ans.append(k+1)
    assert all(b-a in (0,1)for a,b in zip(ans,ans[1:]))
    return tuple(ans)
def power_weights(n,v,b):

    left=[1];right=[1]
    for j in range(n):
        left.append(left[-1]*v);right.append(right[-1]*(b-v))
    return [tuple(c*left[i]*right[k-i]for i,c in enumerate(binomial(k)))for k in range(n+1)]
def coefs(cut,d):
    n=len(cut)-1
    assert -1<=d<=1
    b=2*d.denominator
    low=power_weights(n,2*abs(d.numerator),b)
    high=power_weights(n,d.denominator+d.numerator,b)
    result=[]
    for r in range(n+1):


        tail=[0]*(r+2)
        for j in range(r,-1,-1):tail[j]=tail[j+1]+high[r][j]
        total=0
        for s,v in enumerate(low[n-r]):
            index=cut[s+r]-(s if d>=0 else 0)
            if index<=r:total+=v*tail[max(0,index)]
        result.append(total)
    z=pow(b,n)
    assert min(result)>=0 and max(result)<=z
    return result,z
def split(nums):
    n=len(nums)-1
    a=[];b=[]
    for j in range(n+1):
        a.append(nums[0]<<(n-j));b.append(nums[-1]<<(n-j))
        nums=[x+y for x,y in zip(nums,nums[1:])]
    return a,b[::-1]
def locate(co,den):

    v=[x*LEVEL.denominator-den*LEVEL.numerator for x in co]
    stack=[(0,0,v)]
    leaves=[];depth=0
    while stack:
        k,h,z=stack.pop()
        depth=max(h,depth)
        if max(z)<=0:
            leaves.append((k,h))
            continue
        if z[0]>0 or z[-1]>0:
            return False,F(k+int(z[0]<=0),1<<h),depth
        if h>=80:raise ArithmeticError('No certificate at the requested tolerance')
        left,right=split(z)
        assert left[-1]==right[0]

        more=[(k*2,h+1,left),(k*2+1,h+1,right)]
        stack.extend(sorted(more,key=lambda item:max(item[-1])))
    return True,sorted(leaves),depth
def rejected(cut,t,d):
    if d>=0 and t>LEVEL:return False,'tail',0
    if d==0:

        co,z=coefs(cut,d)
        assert max(co)*t.denominator<=t.numerator*z
    return locate(*coefs(cut,d))
def exact(n,t):
    cut=threshold(n,t)
    if t==1:return -1,-1,[],None,0,0
    l,r=-D,D
    it=depth=0
    while l+1<r:
        m=(l+r)//2
        hit,_,b=rejected(cut,t,F(m,D));it+=1;depth=max(depth,b)
        if hit:l=m
        else:r=m
    lo=F(l,D);hi=F(r,D)
    left,leaves,_=rejected(cut,t,lo)
    right,witness,_=rejected(cut,t,hi)
    assert left and not right and hi-lo<=F(1,100000)
    assert (t<=LEVEL)==(lo>=0)
    return lo,hi,leaves,witness,depth,it
def audit(root,g):
    info=[]
    path=root/'calculations'/g
    rowset=read(path/'ladder.csv')
    proof={}
    begin=stamp()
    for row in rowset:
        n=int(row['n']);t=F(int(row['p_num']),int(row['p_den']))
        tag=f"{row['scheme']}.{row['method']}"
        assert tag not in proof
        lo,hi,blocks,w,depth,trials=exact(n,t)
        why='unit' if t==1 else 'floor' if w=='tail' else 'witness'
        s=F(abs(hi)+(1-abs(hi))*w)if why=='witness'else None
        q=dict(n=n,t=str(t),left=str(lo),right=str(hi),threshold=threshold(n,t),
               cells=blocks,why=why,exceedance=''if s is None else str(s),depth=depth,iterations=trials)
        proof[tag]=q
        info.append(dict(cohort=g,scheme=row['scheme'],method=row['method'],n=n,level=str(LEVEL),
                  primary_component=row['lower'],sample_gap=row['gap'],conditional=t,
                  ordered_low=float(lo),ordered_high=float(hi),lower_fraction=lo,upper_fraction=hi,
                  leaves=len(blocks),depth=depth,cause=why,witness=q['exceedance']))
        print(g,tag,str(t),float(lo),float(hi),depth,flush=True)
    assert len(info)==8
    table(path/'risk_limits.csv',info)
    (path/'limit_proof.json').write_text(json.dumps(proof,indent=1,sort_keys=True)+'\n','utf8')
    print(begin,stamp(),flush=True)
def unit():
    checks=points=0
    from itertools import product
    for n in range(1,7):
        grid={F(sum(comb(k,x)for x in range(i,k+1)),1<<k)for k in range(n+1)for i in range(k+1)}
        for t in sorted(grid):
            cut=threshold(n,t)
            for d in [F(k,4)for k in range(-4,5)]:
                nums,den=coefs(cut,d)
                for u in [F(0),F(1,3),F(1)]:
                    q=abs(d)+(1-abs(d))*u
                    probs=[(q+d)/2,(q-d)/2,1-q]
                    val=0
                    for z in product((0,1,2),repeat=n):
                        k=n-z.count(2);a=z.count(0)
                        if a<cut[k]:continue
                        w=F(1)
                        for i in z:w*=probs[i]
                        val+=w
                    out=sum(F(v,den)*b*u**j*(1-u)**(n-j)for j,(v,b)in enumerate(zip(nums,binomial(n))))
                    assert val==out
                    points+=1
                if t==1:assert max(nums)==den
            exact(n,t);checks+=1

    assert locate([0,4,0],100)[0]
    stop,v,_=locate([0,6,0],100);assert not stop and v==F(1,2)
    print(dict(orders=checks,checks=points,nontrivial_halves=2),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python with assertions enabled')
    p=argparse.ArgumentParser()
    p.add_argument('--unit',action='store_true')
    p.add_argument('--work',type=Path)
    p.add_argument('--groups',nargs='+',choices=('J','Y','Z'))
    arg=p.parse_args()
    if arg.unit:unit()
    else:
        for tag in arg.groups:audit(arg.work,tag)

