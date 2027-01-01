from common import *
from itertools import product
from pathlib import Path
FJ=CONFIG/'repeat.json'
J=read_json(FJ);PIVOT=J['pivot'];BAND=J['band'];CUT=J['main'];CUTS=J['family']
ELL=J['base']+J['extended']
SETS={'base':[0,1],'extended':[2,3],'all':[0,1,2,3]}
REFS=['standard','joint']
TASKS=CUTS+['grid','continuous']
def validate(p,l,h,s):
    p,l,h,s=np.broadcast_arrays(*[np.asarray(a,float)for a in (p,l,h,s)])
    if not(np.isfinite([p,l,h,s]).all()and np.all(l<=h)and np.all(s>0)):raise ValueError('invalid peak range')
    return p,l,h,s
def score(p,l,h,s,k,band=BAND,span=None):
    p,l,h,s=validate(p,l,h,s)
    P=np.max(np.maximum(abs(p-l),abs(p-h))/s,axis=-1)
    if k=='continuous':
        a,b=J['continuous'] if span is None else span
        assert a<=b
        hi=np.where(l<=b,np.maximum(0.,p-np.maximum(a,l)),0.)
        lo=np.where(h>=a,np.maximum(0.,np.minimum(b,h)-p),0.)
        high=np.where(h>=a+band,p-np.minimum(b,h-band),np.inf)
        low=np.where(l<=b-band,np.maximum(a,l+band)-p,np.inf)
        L=np.maximum(hi,lo)/s
        R=np.minimum(high,low)/s
    else:
        c=np.array(CUTS if k=='grid'else[k])
        f=p[...,None];mn=l[...,None];mx=h[...,None]
        L=np.max(np.where((mn<=c)&(f>c),f-c,np.where((mx>=c)&(f<c),c-f,0.)),axis=-1)/s
        R=np.min(np.minimum(np.where(mn<=c-band,c-f,np.inf),
                            np.where(mx>=c+band,f-c,np.inf)),axis=-1)/s
    assert (L>=0.).all()
    return P,np.max(L,axis=-1),np.min(R,axis=-1)
def decide(p,l,h,s,k,q,band=BAND):
    if q is None or not q>=0:raise ValueError('No rule to evaluate')
    p,l,h,s=validate(p,l,h,s)
    c=np.array(CUTS if k=='grid'else[k])
    v=(p[...,None]-c)/s[...,None];mn=l[...,None];mx=h[...,None]
    lo=v< -q;hi=v>q
    fl=lo&(mx>=c);fh=hi&(mn<=c)
    reqlo=mn<=c-band;reqhi=mx>=c+band
    fail_lo=reqlo&~lo;fail_hi=reqhi&~hi
    conflict=(reqlo&(mx>=c))|(reqhi&(mn<=c))
    bad=fl|fh|fail_lo|fail_hi
    return dict(answer=lo|hi,low=lo,high=hi,wrong=fl|fh,false_low=fl,false_high=fh,
        required=reqlo|reqhi,req_low=reqlo,req_high=reqhi,miss=fail_lo|fail_hi,miss_low=fail_lo,
        miss_high=fail_hi,req_defer=(reqlo|reqhi)&~(lo|hi),bad=bad,conflict=conflict)
def scalar(x):
    return float(x) if np.isfinite(x)else ('inf' if x>0 else '-inf')
def calibrate(P,L,R,pilot=False,center=PIVOT):
    n=len(P);assert n==len(R)==len(L)
    if not pilot:assert n==39
    assert max(L-P)<=1.e-10 and min(L)>=0
    assert np.all(np.isfinite(P)) and not np.isnan(R).any()
    k=n if pilot else 38
    v=lambda w:float(np.sort(w)[k-1])
    qp=v(P);qd=v(L);xl=float(max(L));xr=float(min(R))
    uq=np.maximum(L,2.*center-R)
    pivot=v(uq)
    return dict(n=n,rank=k,none=0.,peak=qp,decision=qd,joint=xl if xl<xr else None,
             centered=pivot if pivot<center else None,center=center,pivot=pivot,
             pivot_right=2*center-pivot,at_center=int(sum(uq<center)),left=xl,right=scalar(xr),
             gap=scalar(xr-xl),no_interval=int(sum(L>=R)))
def verify():


    def oracle(p,l,h,s,cuts,b):
        L=0;R=np.inf
        for y in (l,h):
            for c in cuts:
                if p>=c>=y or p<=c<=y:L=max(L,abs(p-c)/s)
                if y<=c-b:R=min(R,(c-p)/s)
                if y>=c+b:R=min(R,(p-c)/s)
        return L,R
    pc=0;gc=0
    for x,l,r in product(range(7),repeat=3):
        if r<l:continue
        p0,y0,y1,s=[np.array([[float(q)]])for q in (x,l,r,2)]
        for a,b in [(1,5),(3,3),(-1,9)]:
            P,L,R=score(p0,y0,y1,s,'continuous',1,(a,b))
            cuts=np.arange(a,b+.25,.25)
            assert (L.item(),R.item())==oracle(x,l,r,2,cuts,1)
            if (a,b)==(-1,9):
                assert L[0]==P[0] and R[0]==.5-P[0]
            if a==b:
                cov=score(p0,y0,y1,s,a,1)
                assert all(a0[0]==a1[0]for a0,a1 in zip(cov,(P,L,R)))
                for q in np.arange(0.,3.5,.5):
                    inf=decide(p0,y0,y1,s,a,q,1)
                    assert inf['wrong'].item()==(q<L[0]) and inf['miss'].item()==(q>=R[0])
                    gc+=1
            pc+=1


    L=np.full(39,.01);R=np.full(39,.05);P=np.ones(39)
    assert calibrate(P,L,R)['joint']==.01
    R[0]=.01;t=calibrate(P,L,R)
    assert t['joint']is None and t['centered']==.01 and t['at_center']==38
    R[1]=.02
    assert calibrate(P,L,R)['centered']is None

    z=np.random.default_rng(8133);worst=[0,0,0,0]
    for trial in range(72):
        L=z.choice([.001,.008,.01,.015],40)
        R=z.choice([.027,.04,.05],40)
        L[:trial%5]=[.03,.01,.025,.028][:trial%5]
        R[:trial%3]=[.017,.012][:trial%3]
        P=L+z.random(40)*.05
        v=np.zeros(4,int)
        for i in range(40):
            use=np.arange(40)!=i;k=calibrate(P[use],L[use],R[use])
            for j,lab in enumerate(['decision','peak','joint','centered']):
                q=k[lab]
                if q is not None and (q<L[i] or (j>=2 and q>=R[i])):v[j]+=1
        assert np.all(v<=2)
        worst=np.maximum(v,worst)
    return dict(continuous=pc,scalar_flags=gc,centers=3,held_out=72*40,largest=worst.tolist())
if __name__=='__main__':print(verify())
