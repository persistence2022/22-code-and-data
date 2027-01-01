import sys, itertools
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy.optimize import linprog
from shift import envelope,action,queries,check
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from common import OUT,save_json

def value(P,mode,cuts=None,s=None):





    n=len(P);rows=set()
    cap=max([1]+[abs(p)for r in P for p in r])
    if cuts is not None:cap=max(cap,*map(abs,cuts),abs(s))

    for i in range(1,n)if mode=='fixed'else range(n):
        for k in ([0] if mode=='fixed'else range(n)):
            if k==i:continue
            d=[int(v==i)-int(v==k) for v in range(n)]
            opp=[-j for j in d]
            for x,y in zip(P[k],P[i]):
                if cuts is None:
                    rows.add(tuple(d+[-1,0,y-x]))
                    rows.add(tuple(opp+[-1,0,x-y]))
                    continue
                for c in cuts:
                    if y>=c+s:rows.add(tuple(opp+[1,1,x-c]))
                    if y<=c-s:rows.add(tuple(d+[1,1,c-x]))
                    if y>=c:rows.add(tuple(opp+[-1,0,x-c]))
                    if y<=c:rows.add(tuple(d+[-1,0,c-x]))
    mt=np.array(sorted(rows),float)
    obj=[0]*n+([1,0]if cuts is None else [0,-1])
    bounds=[(0,0)]+[(None,None)]*(n-1)+[(0,None),(0,1)]
    r=linprog(obj,mt[:,:-1],mt[:,-1]/cap,bounds=bounds,method='highs',
              options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    if cuts is None:
        assert r.success
        return r.fun*cap
    assert r.status in [0,2]
    return -1. if r.status==2 else r.x[-1]*cap
def brute(P,mode,s,cuts):
    assert len(P)==2


    for b in range(-20,21):
        for q in range(0,13):
            if check(P,mode,cuts,s,(0,Q(b,4)),Q(q,4))[-1]==0:return True
    return False
def test():
    nlp=enum=rot=full=0;mx=0;edges=0;strict=free=det=0
    for n in range(2,7):
        P=[[(i-j)%n for j in range(n)]for i in range(n)]
        e,cyc,a,v=envelope(P,'all')
        assert e==n-1 and len(cyc)==n and 2*v==n and e*n==2*(n-1)*v
        rot+=1
    for x in itertools.product(range(3),repeat=4):
        P=[x[:2],x[2:]]
        for mode in ('fixed','all'):
            a=action(P,mode,[1],1)
            assert a['ok']==brute(P,mode,1,[1])
            enum+=1
    rng=np.random.default_rng(659155)
    for i in range(148):
        n=int(rng.integers(2,6));m=int(rng.integers(1,8))
        P=rng.integers(-5,7,size=(n,m)).tolist()
        if i%8==0:P=(rng.integers(-2,5,(n,1))+rng.integers(-4,4,(1,m))).tolist()
        for mode in ('fixed','all'):
            e,w,a,v=envelope(P,mode)
            assert v<=e and e*n<=2*(n-1)*v
            h=value(P,mode)
            mx=max(mx,abs(h-float(e)));assert mx<1e-7
            d=[[x+j*j-i for j,x in enumerate(row)]for i,row in enumerate(P)]
            assert envelope(d,mode)[0]==e
            if e:
                from shift import allcuts
                assert not allcuts(P,mode,2*e)[-1] and allcuts(P,mode,2*e+Q(1,100))[-1]
                edges+=1
            for cuts in ([0],[-3,-1,0,2]):
                s=i%4+1;z=action(P,mode,cuts,s)
                h=value(P,mode,cuts,s)
                assert z['ok']==(h>1e-7),(P,mode,cuts,s,h,z)
                nlp+=1;strict+=int(0<=h<=1e-7);free+=int(z['ok']);det+=int(h<0)
            full+=1
    r=dict(seed=659155,sharp_examples=rot,enumerated=enum,lp_error=full,error_max=mx,strict_edges=edges,
           lp_action=nlp,action_feasible=free,zero_slack=strict,infeasible_even_relaxed=det)
    print(r);save_json(OUT/'validation/transfer_unit.json',r)
if __name__=='__main__':test()
