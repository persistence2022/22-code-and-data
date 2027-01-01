import numpy as np
from scipy.stats import beta,binom
from fractions import Fraction as Q
from itertools import product,combinations_with_replacement
from math import comb
from functools import lru_cache

@lru_cache(None)
def exact_tail(a,b):
    assert a>=0 and b>=0
    if a==0:return Q(1)
    m=a+b
    p=Q(sum(comb(m,j)for j in range(a,m+1)),2**m)
    assert abs(float(p)-binom.sf(a-1,m,.5))<1e-12
    return p
@lru_cache(None)
def cp(k,n,alpha):
    return ((0. if k==0 else float(beta.ppf(alpha,k,n-k+1))),
            (1. if k==n else float(beta.ppf(1-alpha,k+1,n-k))))
def gap_lower(a,b,n,alpha=.0125):return cp(a,n,alpha)[0]-cp(b,n,alpha)[1]

def profile(x,lo,hi,f):





    f=np.asarray(f,dtype=bool)
    n,k=lo.shape
    assert hi.shape==lo.shape and x.shape==f.shape==(n,)and np.all(np.isfinite(x))
    key,order=np.unique(x,return_inverse=True)
    states=np.array(list(product([-1,0,1],repeat=k)),dtype=np.int8)
    u=len(states);cap=int(f.sum())+1
    idx=np.arange(u);bidx=np.arange(cap)
    pred=(states[None,:,:]<=states[:,None,:]).all(axis=2)
    big=n+1
    D=np.full((u,cap),big,dtype=np.int32);D[:,0]=0
    trace=[]
    for g in range(len(key)):
        w=order==g
        bad=((states[:,None,:]<lo[w][None])|(states[:,None,:]>hi[w][None])).any(axis=2)
        a=(bad & ~f[w]).sum(axis=1)
        b=(~bad & f[w]).sum(axis=1)
        db=bidx[None,:]-b[:,None]
        allow=np.where(pred[:,:,None],D[None,:,:],big)
        prev=np.argmin(allow,axis=1)
        cost=allow[idx[:,None],prev,bidx]
        val=cost[idx[:,None],np.maximum(0,db)]+a[:,None]
        D=np.minimum(big,np.where(db>=0,val,big)).astype(np.int32)
        trace.append((b,prev))
    cache={}
    for b in range(cap):
        j=int(D[:,b].argmin());a=int(D[j,b])
        if a>=big:continue
        history=np.zeros(len(key),int);r=b
        for g in reversed(range(len(key))):
            history[g]=j
            step,prev=trace[g]
            r-=int(step[j])
            j=int(prev[j,r])
        assert r==0
        z=states[history];assert (np.diff(z,axis=0)>=0).all()
        selected=z[order]
        bad=((selected<lo)|(selected>hi)).any(axis=1)
        assert a==int((bad & ~f).sum()) and b==int((~bad & f).sum())
        cache[b]=a,selected
    assert cache
    return cache
def evaluate(x,lo,hi,f):
    n=len(x);nf=int(f.sum())
    result=profile(x,lo,hi,f)
    grid=[]
    for b,(a,labels)in result.items():
        p=exact_tail(a,b)
        grid.append(dict(a=a,b=b,both=nf-b,neither=n-nf-a,total_f=nf,total_g=nf-b+a,
                         p_num=p.numerator,p_den=p.denominator,p=float(p),risk_lower=gap_lower(a,b,n)))
    worst=max(grid,key=lambda r:Q(r['p_num'],r['p_den']))
    low=min(grid,key=lambda r:r['risk_lower'])
    few=min(grid,key=lambda r:r['total_g'])
    val=Q(worst['p_num'],worst['p_den'])
    counts=cp(nf,n,.025)
    rec=dict(n=n,f_bad=nf,f_prop=nf/n,f_lo=counts[0],f_hi=counts[1],
             g_min=few['total_g'],observed_gap=(few['total_g']-nf)/n,at_count_a=few['a'],at_count_b=few['b'],
             a=worst['a'],b=worst['b'],p_num=val.numerator,p_den=val.denominator,p=float(val),
             adjusted=float(min(Q(1),2*val)),reject=int(val<=Q(1,40)),risk_lower=low['risk_lower'],
             at_lower_a=low['a'],at_lower_b=low['b'],levels=len(grid),unique_scores=len(np.unique(x)))
    return rec,grid,result

def direct(x,L,H,f):

    key,order=np.unique(x,return_inverse=True)
    A=list(combinations_with_replacement([-1,0,1],len(key)))
    n,k=L.shape;cache={}
    for z in product(A,repeat=k):
        y=np.asarray(z).T[order]
        bad=((y<L)|(y>H)).any(axis=1)
        a=int((bad & ~f).sum());b=int((~bad & f).sum())
        cache[b]=min(a,cache.get(b,n+1))
    return cache,len(A)**k
def unit():
    gen=np.random.default_rng(8716214)
    checks=outcomes=tied=bound=0
    for i in range(114):
        n=int(gen.integers(1,7));k=1+i%3
        x=gen.integers(0,4,n);f=gen.integers(0,2,n).astype(bool)
        z=gen.integers(-1,2,(2,n,k))
        lo,hi=np.min(z,0),np.max(z,0)
        if i%7==0:lo[0,0]=1;hi[0,0]=-1
        v,grid,labels=evaluate(x,lo,hi,f)
        oracle,m=direct(x,lo,hi,f)
        assert oracle=={k:r[0]for k,r in labels.items()}
        assert v['g_min']==min(a-b for b,a in oracle.items())+int(f.sum())
        assert Q(v['p_num'],v['p_den'])==max(exact_tail(a,b)for b,a in oracle.items())
        assert v['risk_lower']==min(gap_lower(a,b,n)for b,a in oracle.items())
        checks+=1;outcomes+=m;tied+=int(len(np.unique(x))!=n)

    for m in range(101):
        for a in range(m+1):
            p=exact_tail(a,m-a)
            if a:assert p<=exact_tail(a-1,m-a)
            if m>a:assert p>=exact_tail(a,m-a-1)
        reject=sum(comb(m,a)for a in range(m+1)if exact_tail(a,m-a)<=Q(1,40))
        assert Q(reject,2**m)<=Q(1,40)
        bound+=1
    assert exact_tail(0,0)==1
    return dict(seed=8716214,instances=checks,policies=outcomes,with_ties=tied,exact_levels=bound)
if __name__=='__main__':print(unit())
