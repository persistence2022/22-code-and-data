from pathlib import Path
from datetime import datetime, timezone
from fractions import Fraction
from functools import lru_cache
from collections import defaultdict, Counter
from itertools import combinations
import argparse, csv, hashlib, json, math, os, sys, platform
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[var]='1'
if not __debug__:
    raise RuntimeError('Run with assertions enabled')
import numpy as np
import scipy
from scipy.stats import beta

def stamp():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')

def dig(file):
    with file.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()

def write(name, rows):
    with (output/name).open('w',encoding='utf-8-sig',newline='') as f:
        wr=csv.DictWriter(f,list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)

def track(file):
    input_hash[file.relative_to(package.parent).as_posix()]=dig(file)
    return file

def rows(key):
    path=track(package/'results'/(key+'.csv'))
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def pick(records, **spec):
    return [r for r in records if all(r[k]==str(v) for k,v in spec.items())]

def one(records, **spec):
    f,=pick(records,**spec)
    return f

def check(paragraph, key, value, expected, tol=None):
    if tol is None:
        assert value==expected,(key,value,expected)
    else:
        assert abs(value-expected)<=tol,(key,value,expected,tol)
    tests.append(dict(paragraph=paragraph,check=key,observed=str(value),reference=str(expected),
                      absolute_tolerance=tol if tol is not None else 'exact',passed=True))

def allowed(peaks):

    lo,hi=min(peaks),max(peaks)
    return {k for k,flag in [(-1,hi<230000000),(0,lo>218500000 and hi<241500000),
                              (1,lo>230000000)] if flag}

def action(z,w):
    return int(z>w)-int(z< -w)

def tail(a,b):
    return Fraction(sum(math.comb(a+b,j) for j in range(a,a+b+1)),2**(a+b))

def lower(n,a,b):
    la=0 if a==0 else beta.ppf(.0125,a,n-a+1)
    ub=1 if b==n else beta.ppf(.9875,b+1,n-b)
    return float(la-ub)

def dominant(pairs):


    last=-1
    out=[]
    for a,b in sorted(set(pairs),key=lambda x:(x[0],-x[1])):
        if b>last:
            out.append((a,b))
            last=b
    return tuple(out)

def setbits(mask):
    while mask:
        x=mask&-mask
        yield x.bit_length()-1
        mask ^= x

def search(adj, failures):




    n=len(adj)
    allbits=(1<<n)-1
    @lru_cache(maxsize=None)
    def rec(m):
        if not m:
            return ((0,0),)
        isolated=sum(1<<i for i in setbits(m) if not adj[i]&m)
        if isolated:
            extra=(isolated&failures).bit_count()
            return tuple((a,b+extra) for a,b in rec(m^isolated))
        comp=fringe=m&-m
        while fringe:
            nextbits=0
            for i in setbits(fringe):
                nextbits|=adj[i]
            fringe=nextbits&m&~comp
            comp|=fringe
        if comp!=m:
            return dominant((a+c,b+d) for a,b in rec(comp) for c,d in rec(m^comp))
        i=max(setbits(m),key=lambda x:(adj[x]&m).bit_count())
        chosen=1<<i
        near=adj[i]&m
        pay=int(not (failures&chosen))
        regain=1-pay
        forced=(near&~failures).bit_count()
        skip=[(a+pay,b) for a,b in rec(m^chosen)]
        keep=[(a+forced,b+regain) for a,b in rec(m^chosen^near)]
        return dominant(skip+keep)
    result=rec(allbits)
    visited=rec.cache_info().misses
    rec.cache_clear()
    return result,visited

def tests_small():
    check('D01','central and outer ties',[sorted(allowed([v])) for v in (218500000,230000000,241500000)],[[-1],[0],[1]])
    check('D03','common deferral through a sign change',sorted(allowed([226876700,236955600])),[0])
    check('D03','opposite obligations',sorted(allowed([218500000,230000000])),[])
    check('D08','deferral at equality',[action(v,.25) for v in [-.2501,-.25,.25,.2501]],[-1,0,0,1])
    check('D06','paired null and adverse split',[tail(0,0),tail(17,4)<tail(18,5)],[Fraction(1),True])
    check('D12','unopposed pairs',tail(29,0),Fraction(1,536870912))

    count=0
    for n in (3,4,5,6,7):
        for rep in range(7):
            adj=[0]*n
            for i,j in combinations(range(n),2):
                if (i*3+j*7+i*j+rep)%5 in (0,2):
                    adj[i]|=1<<j
                    adj[j]|=1<<i
            for bad in [0,1,(1<<n)-1,5,((1<<n)-1)//3]:
                allbits=(1<<n)-1
                direct=dominant(((allbits & ~m & ~bad).bit_count(),(m&bad).bit_count()) for m in range(1<<n)
                                if all(not adj[i]&m for i in setbits(m)))
                assert search(adj,bad)[0]==direct
                count+=1
    check('D06','small graphs and predictor assignments',count,175)

def data():
    runs=pick(rows('agreement/units'),group='Z')
    z=defaultdict(dict)
    for r in runs:
        k=r['tag']
        ell=float(r['ell'])
        assert ell not in z[k]
        actions=allowed([int(r[x+'_Nm'])for x in ('standard','refined','native')])
        assert actions==set(range(int(r['low']),int(r['high'])+1))
        for p in ['s','f']:
            st=(float(r[p+'_peak'])-230)/float(r['scale'])
            assert abs(st-float(r[p+'_z']))<1e-13
            act=action(st,float(r[p+'_q']))
            assert act==int(r[p+'_action']) and (act not in actions)==bool(int(r[p+'_bad']))
        z[k][ell]=r
    assert all(set(v)=={7.5,10,22.5,30} for v in z.values())
    return runs,z

def order(z,reduced):
    summaries={r['tag']:r for r in rows('calculations/Z/signals')}
    assert set(z)==set(summaries)
    keys=sorted(z)
    if reduced:
        keys=keys[:16]
    n=len(keys)
    ladder=rows('calculations/Z/ladder')
    target=rows('calculations/Z/frontier')
    witnesses=rows('calculations/Z/witnesses')
    results=[]
    upper=[]
    for scheme in ['M','MR','MR_UH','MR_UH_sync']:
        def less(i,j):
            p,q=summaries[keys[i]],summaries[keys[j]]
            if 'UH' in scheme and (p['U'],p['H'])!=(q['U'],q['H']):
                return False
            signals=['M']+(['R'] if scheme!='M' else [])+(['R_at_M'] if 'sync' in scheme else [])
            return all(float(p[k])<=float(q[k]) for k in signals)
        adj=[0]*n
        arcs=[]
        for i,j in combinations(range(n),2):
            for u,v in [(i,j),(j,i)]:
                if less(u,v):
                    arcs.append((u,v))
                    if any(int(z[keys[u]][ell]['low'])>int(z[keys[v]][ell]['high']) for ell in z[keys[u]]):
                        adj[u]|=1<<v
                        adj[v]|=1<<u
        edges=sum(k.bit_count() for k in adj)//2
        for m,ch in [('spectrum','s'),('finite','f')]:
            fail=sum(1<<i for i,k in enumerate(keys) if any(int(r[ch+'_bad']) for r in z[k].values()))
            counts,nodes=search(adj,fail)
            if reduced:
                brute=dominant(((~s&((1<<n)-1)&~fail).bit_count(),(s&fail).bit_count())for s in range(1<<n)
                               if all(not adj[j]&s for j in setbits(s)))
                assert counts==brute
            else:
                ref=one(ladder,scheme=scheme,method=m)
                assert len(arcs)==int(ref['comparable']) and edges==int(ref['edges'])
                assert int(ref['fail'])==fail.bit_count()
                expected={(int(q['a']),int(q['b']))for q in pick(target,scheme=scheme,method=m)}
                assert set(counts)==expected,(scheme,m,counts,expected)
                for u,v in counts:
                    items=pick(witnesses,scheme=scheme,method=m,a=u,b=v)
                    lookup={row['tag']:list(map(int,row['ordered'].split()))for row in items}
                    assert len(lookup)==len(items)==n
                    assert all(all(x<=y for x,y in zip(lookup[keys[i]],lookup[keys[j]]))for i,j in arcs)
                    lost=0
                    for j,k in enumerate(keys):
                        assert len(lookup[k])==4 and set(lookup[k])<={-1,0,1}
                        if any(not (int(z[k][ell]['low'])<=answer<=int(z[k][ell]['high']))
                               for ell,answer in zip(sorted(z[k]),lookup[k])):
                            lost|=1<<j
                    assert ((lost&~fail).bit_count(),(fail&~lost).bit_count())==(u,v)
            mincount=min(u-v for u,v in counts)+fail.bit_count()
            most=max(tail(u,v) for u,v in counts)
            lb=min(lower(n,u,v) for u,v in counts)
            if not reduced:
                assert mincount==int(ref['g_min']) and most==Fraction(int(ref['p_num']),int(ref['p_den']))
                assert abs(lb-float(ref['lower']))<1e-12
            results.append(dict(scope=scheme,predictor=m,n=n,predictor_failed=fail.bit_count(),conflicts=edges,
                                minimum=mincount,difference_pp=100*(mincount-fail.bit_count())/n,
                                maximum_tail_fraction=str(most),maximum_tail=float(most),
                                primary_lower_pp=(100*lb if scheme=='MR' and not reduced else ''),visited=nodes))
            for u,v in counts:
                upper.append(dict(scope=scheme,predictor=m,a=u,b=v,comparator_fail=fail.bit_count()+u-v,
                                  tail_exact=str(tail(u,v)),at_minimum=int(mincount==fail.bit_count()+u-v),
                                  at_largest_tail=int(most==tail(u,v))))
    write('Class_comparisons.csv',results)
    write('Discordant_counts.csv',upper)
    if reduced:
        check('D06','exhaustive comparison for 16 paths',len(results),8)
        return
    check('D06','minimum paths by class',[u['minimum']for u in results[::2]],[39,31,22,21])
    check('D06','nondominated attainable pairs with witnesses',len(upper),47)
    check('D06','largest paired tails for the pooled two-peak class',[x['maximum_tail_fraction']for x in results[2:4]],['5569/1048576','1/536870912'])
    check('D06','component lower endpoints in percentage points',[round(r['primary_lower_pp'],4) for r in results[2:4]],[-1.7481,11.5167])
    check('D07','conditioning on wind and waves',results[4]['maximum_tail'],.2517,.00005)
    check('D07','minimum for fourth class versus least favourable comparison',
          [x['comparator_fail'] for x in upper if x['scope']=='MR_UH_sync'and x['predictor']=='finite'and x['at_largest_tail']],[22])

def beam():
    ab=rows('calculations/phase/damping')
    errors=[]
    for r in ab:
        m,reac,g=(1.28,.45,.25) if r['family']=='W3'else (.518,.24,.30)
        h=complex(float(r['h_re']),float(r['h_im']))
        pp,pm=abs(m+h*complex(reac,g)),abs(m+h*complex(reac,-g))
        errors.extend([abs(pp-float(r['peak_plus_MNm'])),abs(pm-float(r['peak_minus_MNm'])),
                       abs(pp**2-pm**2+4*m*g*h.imag)])
    check('D01','phase identity, maximum absolute numerical residual',max(errors),0,1e-12)
    s=one(ab,family='W3',damping_factor='0.0')
    check('D01','quadrature reversal with zero damping',round(float(s['peak_plus_MNm']),4),.8461)
    assert float(s['peak_plus_MNm'])==float(s['peak_minus_MNm'])
    subset=rows('calculations/range/extrema')
    for family,reference in [('four',5.7551),('all',4.9243)]:
        x=one(subset,quantity='second_'+family)
        limits=one(subset,quantity='critical_'+family+'_MNm')
        lo,hi=50/float(x['upper']),50/float(x['lower'])
        assert abs(lo-1000*float(limits['lower']))<1.e-8 and abs(hi-1000*float(limits['upper']))<1.e-8
        check('D03',family+' limiting reaction tolerance in kN m',[round(v,4) for v in [lo,hi]],[reference]*2)
    pairs=rows('calculations/range/interior')
    critical=[]
    for x in set(r['ell_m'] for r in pairs):
        a,b=pick(pairs,ell_m=x)
        assert abs(float(a['r_re'])+float(b['r_re']))<1.e-12 and abs(float(a['r_im'])+float(b['r_im']))<1.e-12
        assert all(float(q['norm'])<=1 and abs(complex(float(q['r_re']),float(q['r_im'])))<=.005+1.e-14 for q in (a,b))
        left,right=sorted(float(q['peak_MNm'])for q in (a,b))
        if (left<=1 and right>=1.1) or (left<=.9 and right>=1):
            critical.append(round(float(x),4))
    check('D03','conflicting witness at an interior length in m',critical,[23.709])
    v=one(rows('calculations/radii/offsets'),section_n=52,reaction_n=11,section_offset=9)
    gain=5/int(v['scale'])
    check('D04','separate maxima and common-phase upper bound in kN m',
          [round(gain*int(v[k]),4) for k in ('separate_lower','continuous_ceiling')],[50.0121,49.9983])
    spacing=rows('calculations/alias/spacing')
    assert set(range(1,40))-{int(v['tick']) for v in spacing}=={20}
    full=[];ok=[]
    for j in range(1,40):
        tm=(np.arange(13)[:,None]*40+np.array([0,j])).reshape(-1)
        phi=2*np.pi*np.outer(tm,[3,6,20])/520
        A=np.column_stack([np.cos(phi),-np.sin(phi)])
        if np.linalg.matrix_rank(A,tol=1e-10)==6:
            full.append(j)
        block=pick(spacing,tick=j)
        if block and all(k['classification']=='admit'for k in block):
            assert len(block)==4
            ok.append(j)
    check('D04','rank-six offsets and admissible offsets, 50 ms ticks',[len(full),ok],[38,[10,11,29,30]])


    reports=rows('calculations/decision/compression_reports')
    kk=rows('calculations/decision/decisions')
    cases=[]
    for sign in (-1,1):
        block=sorted(pick(reports,world=sign),key=lambda x:float(x['second']))
        times=np.array([float(x['second'])for x in block])
        assert np.array_equal(times,np.arange(26))
        ph=2*np.pi*np.outer(times,[3,6])/26
        mat=np.column_stack((np.cos(ph),-np.sin(ph)))
        y=np.array([float(x['reported'])for x in block])
        err=y-np.array([float(x['old_reaction'])for x in block])
        weights,res,rank,_=np.linalg.lstsq(mat,y,rcond=None)
        assert np.max(np.abs(err))<=0.005+1e-15 and rank==4
        v=one(kk,world=sign,ell_m='22.5',target='clock')
        assert float(v['lower_MNm'])<=float(v['peak'])<=float(v['upper_MNm'])
        assert float(v['load'])<=1
        if sign<0:
            assert float(v['peak'])<1 and float(v['upper_MNm'])<1.1
        else:
            assert float(v['peak'])>=1.1 and float(v['lower_MNm'])>1
        cases.append(dict(world=sign,max_fit_coefficient_MNm=float(max(abs(weights))),
                          max_error_MNm=float(max(abs(err))),rank=int(rank),peak_MNm=v['peak'],
                          low_MNm=v['lower_MNm'],high_MNm=v['upper_MNm'],action=v['action']))
    write('Least_squares.csv',cases)
    check('D04','both reports give zero fitted coefficients in MN m',max(x['max_fit_coefficient_MNm']for x in cases),0.0,tol=2e-16)
    check('D04','incompatible peak obligations with equal harmonic summaries',
          [[round(float(x['peak_MNm']),4),x['action']]for x in cases],[[.997,'defer'],[1.1074,'high']])
    store=one(rows('calculations/grouping/costs'),section_kNm='5.000000',reaction_kNm='5.000000')
    check('D04','linear storage bounds and readings',[int(store[k])for k in ['general_low','general_high','readings']],[8,9,14])

def conditioning():
    series=pick(rows('calculations/Z/rank_samples'),control='reaction')
    check('D07','reaction order control, minimum no higher than 31',
          [len(series),sum(int(q['minimum'])<=31 for q in series)],[4096,1103])
    check('D07','fixed number of comparable pairs',sorted({int(r['comparable']) for r in series}),[6257])
    b=one(rows('calculations/Z/orientation'),scheme='MR_UH_sync_both',method='finite')
    check('D07','exploratory finite-memory tail with either reaction order',
          [int(b['smallest']),round(int(b['maximum_num'])/int(b['maximum_den']),4)],[7,.0898])
    control=pick(rows('calculations/bench/reflection_summary'),cohort='Z')
    check('D05','failures for reflected and sign-reversed corrections',
          [[int(one(control,method=m,variant=k)['bad_paths']) for k in ('reflection','negative')]for m in ['spectrum','finite']],[[59,74],[59,74]])
    best=[]
    for c in 'JYZ':
        offs=rows('calculations/subtick/'+c+'_summary')
        best.append([int(one(offs,method='spectrum',side=v)['min_fail']) for v in [-1,1]])
    check('D05','smallest spectral counts for negative then positive time shifts',best,[[7,4],[3,4],[18,15]])
    sub=one(offs,method='spectrum',side=1)
    check('D05','total improved and best widths in ms',[round(float(sub[k]),4)for k in ['better_width_ms','best_width_ms']],[16.3642,3.7295])
    exchange=pick(rows('calculations/Z/exchange'),reference='refined')
    assert all(float(r['delta_Nm'])==float(r['new_Nm'])-float(r['old_Nm'])for r in exchange)
    check('D05','magnitude rises at the new maximum while the peak falls',sum(float(r['at_new_Nm'])>0>float(r['delta_Nm']) for r in exchange),145)
    check('D05','shared maximiser and falling moment at old maximum with rising peak',
          [len(exchange),sum(int(r['overlap'])for r in exchange),sum(float(r['at_old_Nm'])<0<float(r['delta_Nm'])for r in exchange)],[512,22,204])

def thresholds(raw):
    shared=[r for r in raw if int(r['s_action']) and int(r['f_action'])]
    extra=[r for r in raw if int(r['s_action']) and not int(r['f_action'])]
    check('D08','common answers, opposite directions, extra spectral answers and errors',
          [len(shared),sum(r['s_action']!=r['f_action'] for r in shared),len(extra),sum(int(r['s_bad'])for r in extra)],[456,0,43,17])
    check('D08','compulsory requests and errors',[sum(int(q['compulsory'])for q in raw),
          sum(int(q['compulsory'])*(int(q['s_bad'])+int(q['f_bad']))for q in raw)],[300,0])
    def mismatches(dat):
        return min((sum(action(float(x['s_z']),v)!=int(x['f_action'])for x in dat),v)
                   for v in [0]+[abs(float(x['s_z']))for x in dat])
    check('D08','minimum mismatches at one unrestricted nonnegative width',mismatches(raw)[0],11)
    groups=defaultdict(list)
    for q in raw:
        groups[(int(np.sign(float(q['s_z']))),float(q['ell']),int(q['U']),int(q['H']))].append(q)
    conflicts=[];groupstats=[]
    for key,group in sorted(groups.items()):
        loss,w=mismatches(group)
        pairs=[(a,b) for a in group for b in group if a['f_action']=='0' and b['f_action']!='0'
               and abs(float(a['s_z']))>=abs(float(b['s_z']))]
        sign,ell,u,h=key
        for a,b in pairs:
            conflicts.append(dict(sign=sign,ell_m=ell,wind_ms=u,H_m=h,deferred=a['tag'],answered=b['tag'],
                                  deferred_score=abs(float(a['s_z'])),answered_score=abs(float(b['s_z']))))
        groupstats.append(dict(sign=sign,ell_m=ell,wind_ms=u,H_m=h,n=len(group),inversions=len(pairs),
                               min_mismatch=loss,smallest_optimal_width=w))
    write('Group_comparisons.csv',groupstats)
    write('Inverted_pairs.csv',conflicts)
    check('D08','groups, incompatible groups, pairs and irreducible mismatches',
          [len(groups),sum(r['inversions']>0 for r in groupstats),len(conflicts),sum(r['min_mismatch']for r in groupstats)],[32,5,7,5])
    assert all(r['min_mismatch']==int(r['inversions']>0) for r in groupstats)
    budgets=[]
    for count in [439,440,456]:
        answers=[]
        for p in ['s','f']:
            rank=sorted(raw,key=lambda q:-abs(float(q[p+'_z'])))
            assert abs(float(rank[count-1][p+'_z']))>abs(float(rank[count][p+'_z']))
            keys={(r['tag'],r['ell']) for r in rank[:count]}
            failed=set()
            for k,r in enumerate(rank):
                act=int(np.sign(float(r[p+'_z'])))if k<count else 0
                if not int(r['low'])<=act<=int(r['high']):
                    failed.add(r['tag'])
            answers.append((keys,len(failed)))
        budgets.append([len(answers[0][0]&answers[1][0]),answers[0][1],answers[1][1]])
    check('D08','equal counts 439 440 456, shared answers and failed paths',budgets,[[433,1,2],[433,1,2],[449,5,2]])

def middle():
    sums=[]
    for case in ['zt045','zt070']:
        with np.load(track(package/'inputs'/'section_moments'/(case+'.npz')),allow_pickle=False)as z:
            assert list(z['lengths_m'])==[10,16.25,22.5]
            x,v,y=z['section_Nm'].astype(np.float64)
        pk=lambda s:float(np.abs(s).max())
        assert len(x)==108001
        mix=(x+y)/2
        w=(abs(x)+abs(y))/2
        a=(pk(x)+pk(y))/2
        zpk=pk(mix)
        r=int(np.argmax(abs(mix)))
        components=[pk(w)-a,zpk-pk(w),abs(v[r])-zpk,pk(v)-abs(v[r])]
        assert abs(sum(components)-(pk(v)-a))<1e-6
        if case=='zt070':
            check('D03','Z070 separation of native times in seconds',round(abs(int(np.argmax(abs(x)))-int(np.argmax(abs(y))))/400,4),30.7325)
            check('D03','Z070 loss from opposing signs in N m',float(components[1]),0.0)
            check('D03','Z070 native high removed, deferral retained',sorted(allowed([pk(x),pk(y),pk(v)])),[0])
            check('D03','Z070 old pair, peak loss and intermediate in MN m',
                  [round(q/1e6,4) for q in [pk(x),pk(y),a-pk(w),pk(v)]],[236.9556,234.4925,9.4098,226.8767])
        sums.append(dict(path=case,left_Nm=pk(x),right_Nm=pk(y),intermediate_Nm=pk(v),
                         common_time_Nm=components[0],sign_Nm=components[1],held_Nm=components[2],reselection_Nm=components[3]))
    write('Middle_restraint.csv',sums)
    records=pick(rows('calculations/Z/interior/decomposition'),reference='native')
    changes=[]
    for key in ['history_mix_Nm','peak_mix_Nm']:
        count=0
        for r in records:
            held=float(r['target_Nm'])-float(r['gain_Nm'])
            ref=float(r[key])
            count+=int((held-ref)*(float(r['target_Nm'])-ref)<0)
        changes.append(count)
    check('D03','reversals against the peak of the mean history and mean of peaks',changes,[10,7])

def aero():
    query=dict(tag='jt030',ell='22.5',method='spectrum')
    values=rows('calculations/common_time/J/magnitudes')
    separate=one(values,rule='separate',**query)
    joint=one(values,rule='matched',**query)
    loss=one(rows('calculations/common_time/J/losses'),**query)
    shift,bias,ip=float(separate['bias_shift']),float(joint['bias_N']),float(loss['interaction'])
    assert abs(shift+ip-float(joint['bias_shift']))<1.e-12
    assert abs(bias+shift+ip-float(joint['bias_O']))<1.e-12
    check('D09','J030 opposing changes from signed errors',[(2*shift+ip)*(2*(shift+bias)+ip)<0,abs(shift+ip)<abs(shift),
          abs(bias+shift+ip)>abs(bias+shift)],[True,True,True])
    check('D09','J030 separate and joint predictions, MN m',[round(float(r['prediction']),4)for r in (separate,joint)],[231.917,225.6726])
    check('D09','J030 gain in shift accuracy and loss in peak accuracy, MN m',
          [round(abs(shift)-abs(shift+ip),4),round(abs(bias+shift+ip)-abs(bias+shift),4)],[6.2444,6.2444])
    paths=pick(rows('calculations/rotor/Z/decomposition'),method='spectrum')
    counts=[sum(int(x[k]) for x in paths) for k in ('NN','ON','NO','OO','interaction')]
    check('D09','Z, matched and crossed failures at standard output and their interaction',counts,[15,19,13,13,-4])
    assert counts[0]+counts[3]-counts[1]-counts[2]==counts[-1]
    check('D09','Z088 joint failure contrast',int(one(paths,tag='zt088')['interaction']),1)

def refine(raw):
    counts=Counter()
    checks=[]
    failures=defaultdict(set)
    original={(q['tag'],float(q['ell'])):q for q in raw}
    changed=set()
    tags=set()
    items=pick(rows('calculations/census/result/cases'),clock='joint')
    assert len(items)==len(original)==512
    for q in items:
        key=q['tag'],float(q['ell'])
        assert key not in tags
        tags.add(key)
        old=original[key]
        oldpk=[int(old[s+'_Nm'])for s in ('standard','refined','native')]
        assert [min(oldpk),max(oldpk)]==[int(q[k])for k in ('old_lo_Nm','old_hi_Nm')]
        newpk=oldpk+[int(q[k])for k in ('common_Nm','native_Nm')]
        before,after=allowed(oldpk),allowed(newpk)
        assert before==set(map(int,q['original'].split()))
        assert after<=before and after==set(map(int,q['permitted'].split()))
        down=min(oldpk)-min(newpk)
        up=max(newpk)-max(oldpk)
        lower=[];upper=[]
        if 1 in before:
            lower.append(min(oldpk)-230000000)
        if -1 in before:
            upper.append(230000000-max(oldpk))
        if 0 in before:
            lower.append(min(oldpk)-218500000)
            upper.append(241500000-max(oldpk))
        radius=min(lower+upper)
        assert int(q['distance_Nm'])==radius
        assert (max(down-min(lower,default=math.inf),up-min(upper,default=math.inf))>=0)==(before!=after)
        counts.update(dict(widened=int(max(down,up)>0),radial=int(max(down,up)>=radius),removed=len(before-after),
                           first=int(q['batch']=='first'),first_change=int(q['batch']=='first' and before!=after)))
        if before!=after:
            changed.add(key[0])
        for p in 'sf':
            if int(old[p+'_action']) not in after:
                failures[p].add(key[0])
        checks.append(dict(path=key[0],length_m=key[1],initial_batch=q['batch'],old_lower_Nm=min(oldpk),old_upper_Nm=max(oldpk),
                           new_lower_Nm=min(newpk),new_upper_Nm=max(newpk),radius_Nm=radius,
                           excursion_Nm=max(down,up),lost=' '.join(map(str,sorted(before-after))),remaining=' '.join(map(str,sorted(after)))))
    write('Boundary_checks.csv',checks)
    check('D10','expanded, flagged, removed, initial budget, losses found, affected paths',
          [counts[k] for k in ('widened','radial','removed','first','first_change')]+[len(changed)],[460,23,9,128,9,9])
    check('D10','paths failing with five numerical readings',[len(failures[p])for p in 'sf'],[20,3])
    high=max(checks,key=lambda q:q['excursion_Nm'])
    check('D10','largest excursion and remaining decisions',[high[k] for k in ['path','length_m','new_upper_Nm','excursion_Nm','remaining']],
          ['zt048',22.5,239318180,3841960,'0 1'])
    low=next(q for q in checks if q['path']=='zt026'and q['length_m']==22.5)
    check('D10','smaller excursion removes low',[low[k] for k in ['radius_Nm','excursion_Nm','lost','remaining']],[79900,1637580,'-1','0'])

def retrieve():
    obs=pick(rows('calculations/timing/inspections'),style='top',budget=5)
    ref={(r['tag'],float(r['ell'])):float(r['max_Nm'])for r in rows('calculations/timing/targets')}
    assert len(ref)==320
    failures=defaultdict(set)
    eligible=set()
    times=defaultdict(set)
    lookup={}
    for r in obs:
        method=r['method']
        tag=r['tag']
        k=tag,float(r['ell'])
        indices=list(map(int,r['indices'].split()))
        magnitudes=list(map(lambda x:abs(float(x)),r['values_Nm'].split()))
        assert len(set(indices))==len(indices)==len(magnitudes)==5
        for j,x in zip(indices,magnitudes):
            assert 0<=j<5401 and lookup.setdefault((k,j),x)==x
        if method in ('spectrum','finite'):
            times[k].update(indices)
        if ref[k]>=230000000:
            eligible.add(tag)
        miss=any(max(magnitudes)<cut<=ref[k] for cut in [230000000,241500000])
        assert miss==bool(int(r['miss']))
        if miss:
            failures[method].add(tag)
    assert len({s[0]for s in ref})==80 and len(times)==len(ref)
    old,spec,fin=[failures[m] for m in ['old','spectrum','finite']]
    union=spec|fin
    check('D12','eligible paths and five-reading misses',[len(s) for s in [eligible,old,spec,fin,union]],[53,32,1,3,3])
    check('D12','paired paths and one-sided tail',[len(old-union),len(union-old),str(tail(len(old-union),len(union-old)))],[29,0,'1/536870912'])

    m,n=len(union),len(eligible)
    up=beta.ppf(.95,m+1,n-m)
    tail_eq=sum(math.comb(n,j)*up**j*(1-up)**(n-j)for j in range(m+1))
    check('D12','one-sided upper endpoint checked by binomial inversion',float(tail_eq),.05,2.e-13)
    check('D12','one-sided confidence bound rounded upwards',math.ceil(up*10000)/10000,.1399)
    unique=sum(map(len,times.values()))
    check('D12','union cost in unique target times',[unique,round(unique/320,4)],[1779,5.5594])
    write('Detection.csv',[dict(path=z,eligible=int(z in eligible),section=int(z in old),
                                 spectral=int(z in spec),finite=int(z in fin),either=int(z in union),
                                 readings_for_both=sum(len(v)for (tag,_),v in times.items()if tag==z))
                           for z in sorted({s[0]for s in ref})])
    timing=rows('calculations/localization/W/paths')
    check('D12','failures with common and separate timing errors',
          [[sum(int(x['miss'])for x in pick(timing,method=m,timing=c))for m in ('spectrum','finite')]for c in ('common','separate')],
          [[3,5],[16,17]])
    samples=rows('attainment/outcomes')
    selected=[]
    for case,method in [('wt036','spectrum'),('wt053','finite')]:
        s=one(samples,tag=case,method=method,ell='30')
        selected.append([round(float(s['predicted_MNm']),4),int(s['level_Nm']),int(s['first'])])
    check('D12','underprediction with a hit and overprediction without a hit',selected,[[237.3252,241500000,1],[230.2957,230000000,6]])

def measured():
    field=pick(rows('calculations/field/summary'),scope='all',budget='8',record='R',scheme='rank')
    ma=one(field,relation='matched')
    pe=one(field,relation='orthogonal')
    check('D11','rated strain, comparisons and exact recoveries',[int(ma['n']),int(ma['exact'])],[56,46])
    check('D11','rated retention for matched, perpendicular and shifted perpendicular',
          [round(float(q[k]),4) for q,k in [(ma,'mean'),(pe,'mean'),(pe,'mean_control')]],[.9973,.2696,.2664])


    for panel,entry in [('a',ma),('b',pe)]:
        names=track(package/'Figure_sources.csv')
        with names.open(encoding='utf-8-sig',newline='') as f:
            mapping=one(list(csv.DictReader(f)),Figure='Fig. S69')
        item=track(package/mapping['TableFolder']/(panel+'.csv'))
        with item.open(encoding='utf-8-sig',newline='')as f:
            trace=one(list(csv.DictReader(f)),record='R',scheme='rank',scope='all',budget='8')
        assert entry['relation']==trace['relation']
        assert all(float(entry[tag])==float(trace[tag]) for tag in ['median','mean','mean_control'])

    permutations=pick(rows('orion/controls/permutations'),mode='raw')
    q=[]
    for n in [8192,32768]:
        cases=pick(permutations,window=n)
        assert len(cases)==6 and len({j['assignment']for j in cases})==6
        control=one(cases,assignment=123)
        q.append([sum(float(r[t])<float(control[t]) for r in cases)for t in ['wave_error','obligation']])
    check('D11','assignments improving waveform error or threshold loss at the two lengths',q,[[0,3],[0,5]])


def weighted(z,pilot):








    signals={r['tag']:r for r in rows('calculations/Z/signals')}
    keys=sorted(z)
    if pilot:
        keys=sorted(keys,key=lambda k:float(signals[k]['M']))[60:68]
    n=len(keys)
    adj=[0]*(2*n)
    arcs=[]
    def interval(i,ell):
        r=z[keys[i%n]][ell]
        L,H=int(r['low']),int(r['high'])
        assert L<=H
        return (L,H) if i<n else (min(L,0),max(H,0))
    for i,j in combinations(range(n),2):
        for u,v in ((i,j),(j,i)):
            a,b=signals[keys[u]],signals[keys[v]]
            if not all(float(a[p])<=float(b[p]) for p in ('M','R')):
                continue
            arcs.append((u,v))
            for c,d in [(u,v),(u+n,v),(u,v+n)]:
                if any(interval(c,e)[0]>interval(d,e)[1] for e in z[keys[u]]):
                    adj[c]|=1<<d
                    adj[d]|=1<<c
    assert all(not (adj[i+n]&~adj[i]) for i in range(n))
    pairs,nodes=search(adj,((1<<n)-1)<<n)
    raw=sorted((n-b,a-(n-b))for a,b in pairs)
    assert all(0<=w<=w+o<=n for w,o in raw)
    if pilot:

        from itertools import product
        vals=set()
        for mode in product((0,1,2),repeat=n):
            if all(mode[u]==2 or mode[v]==2 or
                   all(interval(u+mode[u]*n,e)[0]<=interval(v+mode[v]*n,e)[1]for e in z[keys[u]])
                   for u,v in arcs):
                vals.add((n-mode.count(0),n-mode.count(2)))
        check('D08','two nested requirements against direct enumeration',pairs,dominant(vals))
        return
    ref=pick(rows('calculations/Z/price'),level='MR')
    check('D08','ordered path counts with wrong directions and omissions alone',
          raw,sorted((int(r['wrong']),int(r['deferred_only'])) for r in ref))
    q=Fraction(1,10)
    cost,wr,omit=min((Fraction(w)+q*o,w,o) for w,o in raw)
    cut=[]
    predictors=[]
    for m,c in [('spectrum','s'),('finite','f')]:
        failures=[any(int(p[c+'_bad'])for p in z[k].values())for k in keys]
        wrong=[any(int(p[c+'_bad'])and int(p[c+'_action'])!=0 for p in z[k].values())for k in keys]
        assert failures==wrong
        count=sum(wrong)
        predictors.append(count)
        assert all(w>=count or o>0 for w,o in raw)
        left=max([Fraction(0)]+[Fraction(count-w,o)for w,o in raw if o>0])
        r=one(rows('calculations/Z/crossings'),method=m,scheme='MR')
        assert left==Fraction(r['begin']) and cost==Fraction(r['cheapest_at_tenth'])
        cut.append(str(left))
    check('D08','relative omission cost of one tenth',[wr,omit,str(cost),*predictors],[1,64,'37/5',18,2])
    check('D08','lower endpoints for spectral then finite memory',cut,['10/31','2/75'])
    write('Omission_cost.csv',[dict(wrong=w,omissions_only=o,total=w+o,relative_cost='1/10',loss=str(w+q*o),
                                   minimum_at_one_tenth=int(w+q*o==cost),graphs=nodes)for w,o in raw])


def cross_checks():
    import decimal


    def four(v):
        ctx=decimal.getcontext()
        with decimal.localcontext(ctx) as co:
            co.prec=48
            q=decimal.Decimal(v.numerator)/decimal.Decimal(v.denominator)
            return str((q*100).quantize(decimal.Decimal('0.0001'),rounding=decimal.ROUND_HALF_UP))
    table4=track(package/'Tables/Table_04.csv')
    with table4.open(encoding='utf-8-sig',newline='')as f:tb=list(csv.DictReader(f))
    cert=json.loads(track(package/'results/calculations/Z/limit_proof.json').read_text(encoding='utf-8-sig'))
    details=[]
    for method,r in zip(['spectrum','finite'],tb,strict=True):
        p=one(rows('calculations/Z/risk_limits'),scheme='MR',method=method)
        p2=one(rows('calculations/Z/limit_check'),comparison='MR.'+method)
        assert p2['lower_check']==p2['upper_check']=='1'
        l,h=Fraction(p['lower_fraction']),Fraction(p['upper_fraction'])
        certcase=cert['MR.'+method]
        assert [Fraction(certcase[k])for k in ['left','right']]==[l,h]
        assert l<h and h-l==Fraction(1,262144)
        assert four(l)==r['Paired'] and four(Fraction(p['sample_gap']))==r['Difference']
        assert four(Fraction(p['primary_component']))==r['Component'].strip('$') and r['Largest tail'].strip('$')==p['conditional']
        details.append([str(l),str(h),four(l),r['Component'].strip('$')])
    check('D06','paired inversion brackets, left endpoints and separate bounds',
          details,[['6419/262144','1605/65536','2.4487','-1.7481'],['41231/262144','2577/16384','15.7284','11.5167']])
    guards=pick(rows('calculations/widths/exchange'),group='Z',method='spectrum',rule='joint')
    tab=track(package/'Tables/Table_06.csv')
    with tab.open(encoding='utf-8-sig',newline='')as f:tab6=list(csv.DictReader(f))
    names={'two':'Full','uniform25':'1 Hz'}
    triplets=[]
    for r in guards:
        width=float(one(rows('calculations/widths/calibration'),method='spectrum',archive=r['width_from'])['left'])
        assert width==float(r['q'])
        comp=one(tab6,Reaction=names[r['record']],Guard=names[r['width_from']])
        vals=[int(r[x])for x in ['failed','answered','wrong','missed']]
        assert vals==[int(comp[y])for y in ['Failed','Answers','Wrong','Missed']]
        triplets.append([comp['Reaction'],comp['Guard'],*vals])
    check('D08','spectral record and deferral width crossed on identical cases',
          sorted(triplets),sorted([['Full','Full',18,499,19,0],['1 Hz','Full',24,502,28,0],
                                   ['Full','1 Hz',2,442,2,0],['1 Hz','1 Hz',6,441,5,1]]))
    dec=pick(rows('calculations/rotor/Z/decisions'),tag='zt023',ell='10',method='spectrum')
    obligations=pick(rows('calculations/rotor/Z/obligations'),tag='zt023',ell='10')
    retrieved={}
    for p in obligations:
        target=p['target']
        a=allowed([int(p['lo_Nm']),int(p['hi_Nm'])])
        retrieved[target]=a
        assert a==set(range(int(p['lower']),int(p['upper'])+1))
        for k in pick(dec,target=target):
            assert (int(k['action'])not in a)==bool(int(k['bad']))
    assert retrieved['N3']&retrieved['O1']==retrieved['N3O1']
    check('D09','Z023 at 10 m, nominal triple, shorter setting and combined actions',
          [sorted(retrieved[k])for k in ('N3','O1','N3O1')],[[0,1],[-1,0],[0]])
    r=one(rows('calculations/rotor/Z/decomposition'),tag='zt023',method='spectrum')
    check('D09','Z023, matched cases then crossed cases',[int(r[k])for k in ('NN','OO','NO','ON')],[0,0,1,1])

def main():
    global package,output,input_hash,tests
    ap=argparse.ArgumentParser()
    ap.add_argument('phase',choices=['unit','pilot','all'])
    ap.add_argument('--out',required=True,type=Path)
    args=ap.parse_args()
    start=stamp()
    package=Path(__file__).resolve().parents[1]
    output=args.out.resolve()
    if output.exists() or output.is_relative_to(package.parent):
        raise ValueError('Select a new output directory outside the chapter')
    output.mkdir(parents=True)
    input_hash={}
    tests=[]
    tests_small()
    if args.phase!='unit':
        raw,z=data()
        order(z,args.phase=='pilot')
        weighted(z,args.phase=='pilot')
    if args.phase=='all':
        beam()
        middle()
        conditioning()
        thresholds(raw)
        aero()
        refine(raw)
        retrieve()
        measured()
        cross_checks()
        field=pick(rows('calculations/field/summary'),scope='all',budget='8',record='R',scheme='rank')
        check('D11','plotted median retention at matched and perpendicular bearings',
              [round(float(one(field,relation=k)['median']),4)for k in ('matched','orthogonal')],[1.0,0.1759])

        z88=pick(rows('calculations/rotor/Z/decisions'),method='spectrum',tag='zt088')
        cross=['NN','NO','ON','OO']
        masks=[]
        for ell in ['7.5','10','22.5','30']:
            masks.append([int(one(z88,ell=ell,old=ab[0],target=ab[1]+'1')['bad']) for ab in cross])
        check('D09','Z088 spectral failure by restraint in the order NN, NO, ON and OO',masks,
              [[0,0,0,0],[0,0,0,0],[1,0,1,0],[0,0,1,1]])
        failures=[max(u) for u in zip(*masks)]
        excess=[sum(u)-max(u) for u in zip(*masks)]
        contrast=lambda q:q[0]+q[3]-q[1]-q[2]
        assert contrast(failures)==sum(contrast(u) for u in masks)-contrast(excess)
        check('D09','Z088 individual contrasts, path failures, excess and path contrasts',
              [[contrast(q)for q in masks],failures,contrast(excess),contrast(failures)],
              [[0,0,0,0],[1,0,1,1],-1,1])
    write('Checks.csv',tests)
    info=dict(start=start,end=stamp(),scope=args.phase,tests=len(tests),python=sys.version,
              scipy=scipy.__version__,numpy=np.__version__,program=dig(Path(__file__)),sources=input_hash,
              products={k.name:dig(k) for k in sorted(output.glob('*.csv'))})
    (output/'Evidence.json').write_text(json.dumps(info,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    print(args.phase,len(tests),'checks passed,',len(input_hash),'inputs,',len(info['products']),'outputs')

if __name__=='__main__':
    main()

