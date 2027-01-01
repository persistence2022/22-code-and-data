import argparse
from pathlib import Path
import csv
from decimal import Decimal
from fractions import Fraction
from math import comb
import warnings
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
from scipy.stats import beta

C=230000000
S=11500000
SCHEMES=('M','MR','MR_UH','MR_UH_sync')
METHODS=('spectrum','finite')
ROOT=Path(__file__).resolve().parents[1]
def read(q):
    with q.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def save(q,data):
    with q.open('w',encoding='utf-8',newline='') as f:
        wr=csv.DictWriter(f, data[0].keys(),lineterminator='\n')
        wr.writeheader()
        wr.writerows(data)
def nm(value):
    x=Decimal(value)*1000000
    assert abs(x-round(x)) < Decimal('0.00001')
    return round(x)
def interval(lo,hi):
    return (int(hi>=C+S)-int(hi<C),int(lo>C)-int(lo<=C-S))
def tail(a,b):
    return Fraction(sum(comb(a+b,k)for k in range(a,a+b+1)),2**(a+b))
def lower(a,b,n):
    return (0 if not a else beta.ppf(.0125,a,n-a+1))-(1 if b==n else beta.ppf(.9875,b+1,n-b))
def accepts(act,bounds):
    return all(x<=v<=y for v,(x,y) in zip(act,bounds))
def precedes(scheme,q,r):
    if scheme>=2 and (q['U'],q['H'])!=(r['U'],r['H']):
        return False
    return all(nm(q[k])<=nm(r[k]) for k in ('M','R','R_at_M')[:(1,2,2,3)[scheme]])
def changed(status,refs,pred,limit):
    cand={}
    for j,act in enumerate(pred):
        lo,hi=refs[j]
        for value in {C,C-S,C+S}:
            excursion=max(lo-value,value-hi,0)
            if not (0<excursion<=limit):
                continue
            new=interval(min(lo,value),max(hi,value))
            if new[0]>new[1] or new[0]<=act<=new[1]:
                continue
            alt=list(status)
            alt[j]=new
            alt=tuple(alt)
            v=(excursion,j,value)
            if alt not in cand or v<cand[alt]:
                cand[alt]=v
    return cand
def problem(z):
    paths=sorted(read(z/'signals.csv'),key=lambda r:r['tag'])
    n=len(paths)
    assert n==128 and len(set(r['tag'] for r in paths))==n
    ref={}
    for v in read(z/'obligations.csv'):
        peaks=[nm(v[k]) for k in ['standard','refined','native']]
        ll=(min(peaks),max(peaks))
        assert ll==(nm(v['lo']),nm(v['hi']))
        assert interval(*ll)==(int(v['lower']),int(v['upper']))
        ref[v['tag'],float(v['ell'])]=ll
    assert len(ref)==n*4
    actions={}
    for r in read(z/'decisions.csv'):
        key=(r['method'],r['tag'],float(r['ell']))
        z0=(float(r['forecast'])-230)/float(r['scale'])
        action=int(z0>float(r['guard']))-int(z0<-float(r['guard']))
        assert action==int(r['action'])
        actions[key]=action
    assert len(actions)==n*8
    return paths,ref,actions
def solve(problem_data,scheme,method,radius=0,cap=None):
    paths,ref,actions=problem_data
    n=len(paths)
    lengths=(7.5,10.,22.5,30.)
    pred=[];base=[];opts=[];stable=[];cap=n if cap is None else cap
    for i,q in enumerate(paths):
        bounds=[ref[q['tag'],ell] for ell in lengths]
        permitted=tuple(interval(*v)for v in bounds)
        issued=tuple(actions[method,q['tag'],ell]for ell in lengths)
        assert all(x<=y for x,y in permitted)
        base.append(permitted);pred.append(issued)
        miss=not accepts(issued,permitted)
        stable.append(not miss)
        opts.append((i,permitted,None,miss))
        if not miss and radius:
            choices=changed(permitted,bounds,issued,radius)
            for intervals,v in choices.items():
                opts.append((i,intervals,v,True))
            if choices:
                opts.append((i,None,min(choices.values()),True))
    pairs=[(i,j)for i,q in enumerate(paths)for j,r in enumerate(paths) if i!=j and precedes(scheme,q,r)]
    predmap=[[u for u,j in pairs if j==i]+[i]for i in range(n)]
    ids=[[] for i in range(n)]
    for k,(i,*_) in enumerate(opts):
        ids[i].append(k)
    size=len(opts)
    edges=[]
    for i,j in pairs:
        for u in ids[i]:
            for v in ids[j]:
                x,y=opts[u][1],opts[v][1]
                if x and y and any(l>h for (l,_),(_,h) in zip(x,y)):
                    edges.append([u,v])
    constraints=[]
    for ix in edges+[ii for ii in ids if len(ii)>1]:
        constraints.append(ix)
    coo=[(i,x)for i,row in enumerate(constraints)for x in row]
    ii,jj=zip(*coo)
    ma=csr_matrix((np.ones(len(coo)),(ii,jj)),(len(constraints),size))
    av=np.array([int(stable[i]) for i,*_ in opts])
    bv=np.array([int(bool(q) and bad)for i,q,v,bad in opts])
    cv=np.array([int(v is not None) for i,q,v,bad in opts])
    cons=[LinearConstraint(ma,-np.inf,1),LinearConstraint(cv,-np.inf,cap)]
    objective=-(n+1)*av-bv
    upper=0;records=[];proofs={}
    meta=dict(scheme=SCHEMES[scheme],method=method,radius_Nm=radius,change_budget=cap)
    while True:
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore',message='Unrecognized options detected.*')
            result=milp(objective,integrality=np.ones(size),bounds=Bounds(0,1),
                        constraints=cons+[LinearConstraint(bv,upper,np.inf)],
                        options={'mip_rel_gap':0.,'threads':1})
        if result.status==2:
            break
        assert result.success and abs(result.fun-result.mip_dual_bound)<1.e-6
        x=np.rint(result.x).astype(int)
        assert np.max(abs(result.x-x))<1.e-6 and np.max(ma@x)<=1 and cv@x<=cap
        a,b=sum(stable)-int(av@x),int(bv@x)
        assert b>=upper
        y=[opts[k] for k in np.flatnonzero(x)]
        assign={i:bounds for i,bounds,v,m in y if bounds}
        extra={i:v for i,_,v,_ in y if v}
        g=[tuple(max([assign[k][j][0] for k in predmap[i] if k in assign],default=-1)
                 for j in range(4))for i in range(n)]
        assert all(all(e<=f for e,f in zip(g[i],g[j])) for i,j in pairs)
        aa=bb=0
        proof=[]
        for i,r in enumerate(paths):
            final=list(base[i])
            d,j,value=extra.get(i,(None,None,None))
            if d is not None:
                lo,hi=ref[r['tag'],lengths[j]]
                assert max(lo-value,value-hi)==d and d<=radius
                final[j]=interval(min(lo,value),max(hi,value))
                assert final[j][0]<=final[j][1]
            eg=not accepts(g[i],final)
            ef=not accepts(pred[i],final)
            aa+=eg and not ef
            bb+=ef and not eg
            proof.append(dict(**meta,a=a,b=b,path=r['tag'],length_m='' if j is None else lengths[j],
                              added_Nm=value,excursion_Nm=d,rule=' '.join(map(str,g[i])),
                              predicted=' '.join(map(str,pred[i])),comparator_failure=int(eg),predictor_failure=int(ef)))
        assert (aa,bb)==(a,b),(a,b,aa,bb)
        proofs[a,b]=proof
        records.append(dict(**meta,a=a,b=b,changed=len(extra),tail=str(tail(a,b)),probability=float(tail(a,b)),
                            difference=(a-b)/n,component=lower(a,b,n)))
        upper=b+1
    assert records
    peak=max(records,key=lambda row:Fraction(row['tail']))
    chosen=proofs[peak['a'],peak['b']]
    if radius==696300 and cap==3:
        alt=proofs[19,8]
        def changed_rows(items):
            return {(q['path'],q['length_m'],q['added_Nm'])for q in items if q['added_Nm'] is not None}
        assert changed_rows(chosen)==changed_rows(alt)=={
            ('zt007',7.5,C),('zt026',22.5,C),('zt043',22.5,C)}
        assert tail(19,8)==Fraction(3505699,134217728)
        chosen=chosen+alt
    return records,chosen
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--data',type=Path,default=ROOT)
    ap.add_argument('--quick',action='store_true')
    args=ap.parse_args()
    z=args.data/'results/calculations/Z'
    out=args.out.resolve()
    if out.exists() or out.is_relative_to(args.data.resolve()):
        raise ValueError('Choose a new external output folder.')
    out.mkdir(parents=True)
    pd=problem(z)
    base=read(z/'ladder.csv')
    allpts=[];witness=[];results=[]
    tests=[(i,m,0,None)for i in range(4)for m in METHODS]
    if args.quick:
        tests=tests[2:4]
    else:
        tests.extend((1,'spectrum',r,cap)for r,cap in [(696299,None),(696300,2),(696300,3),(696300,None)])
    for i,m,r,cap in tests:
        pts,proof=solve(pd,i,m,r,cap)
        mx=max(pts,key=lambda x:Fraction(x['tail']))
        gap=min(v['a']-v['b']for v in pts)
        lb=min(v['component']for v in pts)
        p=Fraction(mx['tail'])
        if not r:
            row,=[y for y in base if y['method']==m and y['scheme']==SCHEMES[i]]
            assert p==Fraction(int(row['p_num']),int(row['p_den']))
            assert int(row['g_min'])==gap+int(row['fail'])
            assert abs(lb-float(row['lower']))<1.e-12
        elif r==696299 or cap==2:
            assert p<=Fraction(1,40)
        elif cap==3:
            assert p>Fraction(1,40)
        else:
            assert p==Fraction(536155,16777216)
        results.append(dict(**mx,gap_paths=gap,minimum_lower=lb,points=len(pts)))
        print(i,m,r,cap,mx['a'],mx['b'],float(p),len(pts),gap,flush=True)
        allpts.extend(pts);witness.extend(proof)
    save(out/'Limits.csv',results)
    save(out/'Pairs.csv',allpts)
    save(out/'Assignments.csv',witness)
if __name__=='__main__':
    main()
