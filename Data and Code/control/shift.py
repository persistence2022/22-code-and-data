from fractions import Fraction as Q
from itertools import permutations,product
from functools import lru_cache
from typing import NamedTuple

class Edge(NamedTuple):
    k:int; i:int; b:int; slope:int; j:int; old:int; target:int; rule:str; c:int
class Line(NamedTuple):
    edges:tuple; b:int; slope:int; strict:bool

@lru_cache(None)
def cycles(n):
    return tuple(tuple(zip(seq,seq[1:]+seq[:1]))for m in range(2,n+1)
                 for seq in permutations(range(n),m)if seq[0]==min(seq))
def potential(n,cost):

    a=[Q(0)]*n
    for _ in range(n-1):
        b=a.copy()
        for (k,i),v in cost.items():b[i]=max(b[i],a[k]+v)
        a=b
    assert all(a[i]-a[k]>=v for (k,i),v in cost.items())
    return tuple(x-a[0]for x in a)
def queries(n,mode):
    assert mode in ('all','fixed')
    return tuple((k,i)for k,i in permutations(range(n),2)if mode=='all'or k==0)

def envelope(P,mode):

    n=len(P);N=len(P[0]);pairs=queries(n,mode)
    assert n>1 and N>0 and all(len(r)==N for r in P)

    edges={}
    for k,i in pairs:
        for x,y in [(k,i),(i,k)]:
            if (x,y)in edges:continue
            v,j=max((P[y][j]-P[x][j],j)for j in range(N))
            edges[x,y]=Edge(x,y,v,-1,j,k,i,'error',0)
    rates=[]
    for cyc in cycles(n):
        if all(e in edges for e in cyc):
            part=tuple(edges[e] for e in cyc)
            rates.append((Q(sum(e.b for e in part),len(part)),part))
    err,crit=max(rates,key=lambda x:x[0])
    pairs_only=max(x for x,c in rates if len(c)==2)
    assert err>=pairs_only>=0
    a=potential(n,{ki:e.b-err for ki,e in edges.items()})
    dev=[P[k][j]+a[i]-a[k]-P[i][j]for k,i in pairs for j in range(N)]
    assert max(map(abs,dev))==err
    if mode=='fixed':assert pairs_only==err
    return err,crit,a,pairs_only

def reduced(P,mode,cuts,s):

    m=len(P[0])
    E={}
    def put(k,i,b,d,j,old,target,r,c):
        edge=Edge(k,i,b,d,j,old,target,r,c)
        u=E.setdefault((k,i),{})
        if d not in u or b>u[d].b:u[d]=edge
    for k,i in queries(len(P),mode):
        for j in range(m):
            x,y=P[k][j],P[i][j]
            for c in cuts:
                if y>=c+s:put(k,i,c-x,1,j,k,i,'must_high',c)
                if y<=c-s:put(i,k,x-c,1,j,k,i,'must_low',c)
                if y>=c:put(k,i,c-x,-1,j,k,i,'no_low',c)
                if y<=c:put(i,k,x-c,-1,j,k,i,'no_high',c)
    return E
def constraints(E,n):
    for cyc in cycles(n):
        if any(e not in E for e in cyc):continue
        for path in product(*(E[e].values()for e in cyc)):
            yield Line(path,sum(e.b for e in path),sum(e.slope for e in path),
                       any(e.slope>0 for e in path))
def check(P,mode,cuts,s,a,q):
    count=answered=mandatory=bad=0
    for k,i in queries(len(P),mode):
        shift=a[i]-a[k]
        for x,y in zip(P[k],P[i]):
            z=x+shift
            for c in cuts:
                u=int(z>c+q)-int(z<c-q)
                count+=1;answered+=abs(u);mandatory+=int(abs(y-c)>=s)
                bad+=int((u*(y-c)<=0 and u!=0)or(y>=c+s and u!=1)or(y<=c-s and u!=-1))
    return count,answered,mandatory,bad
def action(P,mode,cuts,s):

    assert s>0 and len(cuts)>0
    n=len(P);edges=reduced(P,mode,cuts,s)
    l=Q(0);h=None;lo=hi=False;lower=upper=obstacle=None
    lines=list(constraints(edges,n))
    for t in lines:
        if not t.slope:
            if t.b>0 or (t.b==0 and t.strict):
                if obstacle is None or t.b>obstacle.b:obstacle=t
            continue
        r=Q(-t.b,t.slope)
        if t.slope<0 and (r>l or (r==l and t.strict and not lo)):l,lo,lower=r,t.strict,t
        if t.slope>0 and (h is None or r<h or (r==h and t.strict and not hi)):h,hi,upper=r,t.strict,t
    ok=obstacle is None and (h is None or l<h or l==h and not (lo or hi))
    answer=dict(ok=ok,lower=l,upper=h,open_lower=lo,open_upper=hi,lower_cycle=lower,
                upper_cycle=upper,obstacle=obstacle,n_lines=len(lines))
    if not ok:return answer
    q=l+1 if h is None else (l+h)/2
    assert q>=0

    safe=[-(t.b+t.slope*q)/sum(e.slope==1 for e in t.edges)for t in lines if t.strict]
    eps=min(safe)/2 if safe else Q(1)
    assert eps>0
    weights={k:max(e.b+e.slope*q+(eps if e.slope==1 else 0)for e in d.values())for k,d in edges.items()}
    a=potential(n,weights)
    counts=check(P,mode,cuts,s,a,q)
    assert counts[-1]==0
    answer.update(q=q,strict_slack=eps,a=a,counts=counts)
    return answer
def allcuts(P,mode,s):
    e,w,a,two=envelope(P,mode)
    assert e>=0

    ok=2*e<s
    cuts=sorted({p+r for row in P for p in row for r in (0,s,-s)})
    q=e

    v=0
    for k,i in queries(len(P),mode):
        for x,y in zip(P[k],P[i]):
            z=x+a[i]-a[k]
            v+=int(abs(z-y)>q or z<=y-s+q or z>=y+s-q)
    assert ok==(v==0)
    return e,w,a,two,ok
