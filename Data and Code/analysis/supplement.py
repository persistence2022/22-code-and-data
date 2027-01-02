import argparse
from pathlib import Path
from itertools import product,combinations
from collections import defaultdict,Counter
from statistics import mean,median
from fractions import Fraction
from math import comb,prod,isclose,fsum
import hashlib,csv,json,sys
import numpy as np
from scipy.stats import beta

ROOT=Path(__file__).resolve().parents[1]
if not __debug__:
    raise RuntimeError("Run without -O. Numerical assertions are required.")
REPORT=[]
SOURCES={}
def records(file):
    p=Path(file)
    if not p.is_absolute():
        p=ROOT/p
    with p.open("rb") as f:
        digest=hashlib.file_digest(f,"sha256").hexdigest()
    SOURCES[p.relative_to(ROOT.parent).as_posix()]=digest
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
def read(s):
    return records("results/calculations/"+s+".csv")
def result(s):
    return records("results/"+s+".csv")
def num(x,*fields):
    return [float(x[k]) for k in fields]
def same(u,v,tol=1e-10):
    assert isclose(u,v,rel_tol=tol,abs_tol=tol),(u,v)
def rowset(s,**kw):
    return [r for r in s if all(r[key]==str(val) for key,val in kw.items())]
def unique(s,**kw):
    z=rowset(s,**kw)
    if len(z)!=1:raise ValueError((kw,len(z)))
    return z[0]
def check(section,test,observed,target,atol=0.):
    if atol:
        np.testing.assert_allclose(observed,target,rtol=0,atol=atol,err_msg=test)
    else:
        assert observed==target,(test,observed,target)
    REPORT.append(dict(section=section,quantity=test,value=observed,expected=target,tolerance=atol))
def archive():
    global F
    F=[row for row in records("Figure_sources.csv") if row["Figure"].startswith("Fig. S")]
    inputs=[row for row in records("Panel_sources.csv") if row["Figure"].startswith("Fig. S")]
    assert len(inputs)==452 and len(F)==77
    listed={r["File"]:r["SHA256"]for r in records("Files.csv")}
    attached=(ROOT.parent/"Figures").exists()
    for i,x in enumerate(F,1):
        assert x["Figure"]=="Fig. S"+str(i)
        files={Path(item["File"]).name:item for item in inputs if item["Figure"]==x["Figure"]}
        for nm,r in files.items():
            assert Path(r["File"]).parent==Path(x["TableFolder"])
            values=records(r["File"])
            assert len(values)==int(r["Rows"])
            assert SOURCES["Data and Code/"+r["File"]]==r["SHA256"]
        for panel_id in x["Panels"]:
            assert panel_id+".csv" in files,(i,panel_id)
        for k in ("Source","PDF","EMF","SVG"):
            key=x[k]
            assert key in listed and len(listed[key])==64
            if attached or not key.startswith("Figures/"):
                source=(ROOT.parent/key).resolve()
                assert source.is_relative_to(ROOT.parent) and source.is_file()
                with source.open("rb")as stream:
                    assert hashlib.file_digest(stream,"sha256").hexdigest()==listed[key]
    check("S1-S9","Figure folders and associated CSV files",[len(F),len(inputs)],[77,452])
def panel(n,p):
    return records(F[n-1]["TableFolder"]+"/"+p+".csv")
def actions(lo,hi):

    assert lo<=hi
    return {k for k,valid in [(-1,hi<230000000),(0,lo>218500000 and hi<241500000),(1,lo>230000000)] if valid}
def mechanics():

    values=[215000000,218500000,220000000,230000000,235000000,241500000,245000000]
    for a,b in combinations(values,2):
        assert actions(a,b)==(actions(a,a)&actions(b,b))
        assert bool(not actions(a,b))==((a<=230000000 and b>=241500000) or (a<=218500000 and b>=230000000))
    check("S1","Closed threshold pairs checked",len(list(combinations(values,2))),21)
    cases=read("tight/diameters")
    assert len(set((x["target"],x["id"]) for x in cases))==len(cases)
    gaps=defaultdict(list)
    for r in cases:
        lo,hi,v=num(r,"lower_MNm","upper_MNm","computed_gap_MNm")
        assert lo-1e-11<=v<=hi+1e-11
        same(v,2*float(r["witness_MNm"]),1e-9)
        gaps[r["target"]].append((hi-v)*1e6)
    check("S1","Enclosed separations by clock",[len(gaps[x])for x in ("clock","continuous")],[1842,1842])
    check("S1","Largest normalised load",max(float(x["high_cost"])for x in cases),.9626,.00005)
    check("S1","Upper gap below 0.000029 and 0.000785 N m",[max(gaps[k])<b for k,b in [("clock",.000029),("continuous",.000785)]],[True,True])
    check("S1","Pairs with incompatible actions",sum(r["action"]=="incompatible"for r in cases),2875)
    u=panel(17,"d")
    check("S1","Sign changes on refitting at 224 elements",[int(unique(u,coordinates=nm,elements=224,refit=1)["crossings"])for nm in ("extrema","curvature")],[1,0])
    v=unique(read("precision/chain"),elements=224,refit=1,side=-1)
    check("S1","Reference and displaced clearances in N m",num(v,"reference_Nm","reported_Nm"),[.043388,-.015894],5e-7)
    e=read("angles/decisions")
    check("S1","Peaks covered by design intervals",sum(float(x["lower_MNm"])-1e-10<=float(x["actual_MNm"])<=float(x["upper_MNm"])+1e-10 for x in e),528)
    for a,b in product(range(-4,5),repeat=2):
        same((abs(a+b)+abs(a-b))/2,max(abs(a),abs(b)))
    group=read("grouping/checks")
    for r in group:
        g,m,lo,v,err=num(r,"groups","retained","lower","attained","summary_error")
        assert g+2==m and v+1e-9>=lo and err<1e-8
    check("S2","Grouping configurations",len(group),96)
    levels=read("compression/Z_scores")
    check("S2","Score cells and distinct reaction archives",[len(levels),len(set(r["archive"]for r in levels))],[136,17])
def paths():
    table=records(ROOT/"Tables"/"Table_S01.csv")
    for r in table:
        assert sum(int(r[c])for c in list(r)[1:5])==int(r["Total"])
    check("S3","Independent wind records by function",[int(r["Total"])for r in table],[64,39,100,80,128,80])
    z=read("Z/interior/decomposition")
    for r in z:
        a,b,c,d,e,f,g=num(r,"left_Nm","right_Nm","target_Nm","alignment_loss_Nm","sign_loss_Nm","held_Nm","gain_Nm")
        same(c-(a+b)/2.,f+g-d-e,1.e-6)
        assert min(d,e,g)>-1.e-6
    for label in ["standard","refined","native"]:
        sub=rowset(z,reference=label)
        check("S4","Separate paths for "+label,len({r["tag"]for r in sub}),128)
    native=rowset(z,reference="native")
    counts=Counter()
    for r in native:
        a,b,c=num(r,"left_Nm","right_Nm","target_Nm")
        if c<min(a,b):counts["below"]+=1
        if c>max(a,b):counts["above"]+=1
    check("S4","Native intermediate peaks outside both endpoints",[counts["below"],counts["above"]],[29,9])
    bycase=defaultdict(lambda:defaultdict(list))
    for r in z:
        for key in ["left_Nm","target_Nm","right_Nm"]:
            bycase[r["tag"]][key].append(float(r[key]))
    lost=[];ok=0
    for tag,m in bycase.items():
        left,mid,right=[actions(min(m[k]),max(m[k]))for k in ["left_Nm","target_Nm","right_Nm"]]
        both=left&right
        if both:
            ok+=1
            assert both & mid
            lost.extend((tag,j)for j in sorted(both-mid))
    check("S4","Nonempty endpoint intersections",ok,122)
    check("S4","Actions excluded by the intermediate support",sorted(lost),[("zt045",0),("zt070",1)])


def refinements():
    raw=read('census/result/cases')
    observed={}
    for scope in ('common','native','joint'):
        loss=[];changes=reach=needed=0
        cells=defaultdict(lambda:[0,0,0])
        rows=rowset(raw,clock=scope)
        assert len(rows)==len({(r["tag"],r["ell"])for r in rows})==512
        for r in rows:
            u,v,c,k=map(int,[r[x]for x in ['old_lo_Nm','old_hi_Nm','common_Nm','native_Nm']])
            assert k>=c
            added={'common':[c],'native':[k],'joint':[c,k]}[scope]
            a,b=min([u]+added),max([v]+added)
            assert a==int(r["lo_Nm"]) and b==int(r["hi_Nm"])
            x,y=actions(u,v),actions(a,b)
            assert x==set(map(int,r["original"].split())) and y==set(map(int,r["permitted"].split()))
            assert y and y<=x
            changes+=int(a<u or b>v)
            if 0 not in y:needed+=1
            reach+=int(max(u-a,b-v)>=int(r['distance_Nm']))
            cell=cells[(r['U'],r['H'],r['ell'])]
            cell[0]+=1
            cell[1]+=int(r['purpose']!='unqueried')
            cell[2]+=int(x!=y)
            if y<x:
                loss.extend([(r['tag'],r['ell'],j)for j in sorted(x-y)])
                assert r['purpose']!='unqueried'
        observed[scope]=sorted(loss)
        check("S5","Excluded actions at "+scope+" cadence",[len(set(k[0]for k in loss)),sum(j[-1]==-1 for j in loss),sum(j[-1]==0 for j in loss)],[9,4,5])
        if scope=='joint':
            check("S5","Expanded ranges, excursions reaching a distance, lost actions, and compulsory requests",[changes,reach,len(loss),needed],[460,23,9,305])
            assert len(cells)==16 and sum(v[1]for v in cells.values())==128
            controls=[[(512,128,9)],list(cells.values())]
            mu=[sum(Fraction(k*(N-n),N)for N,n,k in design)for design in controls]
            pr=[prod(Fraction(comb(N-k,n-k),comb(N,n))for N,n,k in design)for design in controls]
            check("S5","Expected missed losses under two allocations",list(map(float,mu)),[6.7500,6.6759],5e-5)
            check("S5","All losses observed under two random allocations",list(map(float,pr)),[3.0706e-6,3.2095e-6],5e-11)
    assert observed['joint']==observed['common']==observed['native']
    table=records(ROOT/"Tables"/"Table_S02.csv")
    check("S5","Requests per reference definition",[sum(int(r[k])for r in table)for k in ('Three peaks','Five peaks')],[512,512])
    check("S5","Extra spectral actions under either definition",[sum(int(r[k])for r in table[3:])for k in ('Three peaks','Five peaks')],[43,43])
def rotor():
    g=result("radial/diagnostic/peaks")
    for n,(a,b) in enumerate([('NtoO','NtoI'),('ItoB','OtoB')]):
        def collect(tag):
            return {(r['tag'],r['ell']):r for r in rowset(g,arm=tag)}
        x,y=collect(a),collect(b)
        assert x.keys()==y.keys() and len(x)==18
        stats=[sum(abs(float(x[k][s]))>abs(float(y[k][s]))for k in x)for s in ['rms_signal','max_signal','difference']]
        check("S6","Larger outer effects for "+a+" versus "+b,stats,[18,18,7+n])
    for group,n,clock,moves,old,peaks,new,cross,counts,start in [
        ('J',100,'c',160,71,87,127,4,[[6,5,4,2],[0,1,0,0]],'g_paths'),
        ('Z',128,'d',217,83,109,145,11,[[15,19,13,13],[2,3,2,1]],'h_paths')]:
        r=panel(60,clock)
        assert len(r)==4*n and n==len(set(q['tag']for q in r))
        pos=Counter()
        for q in r:
            a,b,d=num(q,'at_old','at_new','change')
            same(d,float(q['O_peak'])-float(q['N_peak']))
            assert a<=d+1e-10 and d<=b+1e-10
            for label,value in [('old',a),('new',b),('all',d)]:
                pos[label]+=int(value>0)
            pos['move']+=int(q['N_time']!=q['O_time'])
            pos['cross']+=int((float(q['N_peak'])-230)*(float(q['O_peak'])-230)<0)
        check("S6",group+" changed times, increases at old, free and new times, and crossings",[pos[k]for k in ['move','old','all','new','cross']],[moves,old,peaks,new,cross])
        runs=read("rotor/"+group+"/runs")
        if group=="J":
            check("S6","Mach warning by setting in J",[sum(int(z["mach"])for z in rowset(runs,arm=m))for m in ["N","O"]],[900,0])
        else:
            warn=[z['tag']for z in rowset(runs,arm='O')if int(z['mach'])]
            check("S6","Warning locations in Z under O",warn,['zt078']*5)
        a=panel(61,start)
        v=read("transmission/"+group+"/corners")
        g=read("common_time/"+group+"/losses")
        e=read("common_time/"+group+"/magnitudes")
        for j,m in enumerate(["spectrum","finite"]):
            rows=rowset(a,method=m)
            assert len(rows)==n
            chk=[sum(int(q[k])for q in rows)for k in ["NN","ON","NO","OO"]]
            check("S6",group+" "+m+" path counts N, predictor, target and both",chk,counts[j])
            assert chk[0]+chk[3]-chk[1]-chk[2]==sum(int(q['interaction'])for q in rows)
            ix=lambda q:(q["tag"],q["ell"])
            def lookup(seq,**kw):
                return {ix(k):k for k in rowset(seq,method=m,**kw)}
            losses=lookup(g)
            added=lookup(e,rule='separate')
            together=lookup(e,rule='matched')
            opposite=[0,0];by=defaultdict(list);excluded=0
            for q in rowset(v,method=m):
                k=ix(q);r=losses[k]
                inter=Fraction(q["interaction_fraction"])
                assert inter==Fraction(r['matched_loss_fraction'])-Fraction(r['mixed_loss_fraction'])
                assert Fraction(q['lower_fraction'])<=inter<=Fraction(q['upper_fraction'])
                assert int(r['matched_sync'])==(Fraction(r['matched_loss_fraction'])==0)
                assert int(r['mixed_sync'])==(Fraction(r['mixed_loss_fraction'])==0)
                excluded+=int(Fraction(q['lower_fraction'])>0 or Fraction(q['upper_fraction'])<0)
                t=Fraction(q['target_fraction'])
                de=Fraction(q['separate_fraction'])-t
                same(float(de),float(added[k]['bias_shift']))
                assert de+inter==Fraction(q['matched_fraction'])-t
                pe=float(added[k]["bias_O"]);es=float(de);change=float(inter)
                gains=[abs(z)-abs(z+change)for z in [es,pe]]
                assert abs(gains[0]-gains[1])<=2*min(abs(change),abs(pe-es))+1e-9
                by[k[0]].append((abs(es),abs(es+change)))
                opposite[0]+=int(added[k]['shift_improves_peak_worsens'])
                opposite[1]+=int(added[k]['shift_worsens_peak_improves'])
                same(abs(es+change),float(together[k]['shift_err']))
                same(abs(pe+change),float(together[k]['peak_err']))
                if min(map(abs,gains))>1.e-10:
                    assert (gains[0]*gains[1]<0)==((2*es+change)*(2*pe+change)<0)
                    assert int(added[k]['shift_improves_peak_worsens'])==(gains[0]>0>gains[1])
                    assert int(added[k]['shift_worsens_peak_improves'])==(gains[0]<0<gains[1])
            tag=group+" "+m
            check("S6",tag+" opposing gains and intervals excluding zero",opposite+[excluded],{"J":[[109,30,123],[93,30,137]],"Z":[[160,33,142],[138,27,169]]}[group][j])
            assert len(by)==n and all(len(z)==4 for z in by.values())
            stats=[mean(max(pair[h]for pair in z)for z in by.values())for h in (0,1)]
            check("S6",tag+" mean path errors in MN m",stats,{"J":[[2.5446,.8141],[2.7143,.9204]],"Z":[[2.4543,.8195],[2.4321,1.0296]]}[group][j],5e-5)

        by=defaultdict(list)
        for q in panel(60,clock):
            by[q['tag']].append((float(q['ell'])/2.5,float(q['change'])))
        plot=panel(64,'a' if group=='J'else'b')
        wins=Counter();worse=0
        for key,data in by.items():
            target=sorted(data)
            ef=.5*max(abs(y-((c-b)*x+(b-a)*z)/(c-a))for (a,x),(b,y),(c,z)in combinations(target,3))
            er=.5*min(max([0.]+[s*(x-y)for (_,x),(_,y)in combinations(target,2)])for s in [-1,1])
            q=unique(plot,tag=key)
            same(er,float(q["minimum"]))
            zero,s1,s2=num(q,'zero','joint_s','joint_f')
            assert er<=ef+1e-9 and ef<=zero+1e-9
            for k,err in enumerate([s1,s2]):
                wins[k]+=int(err<ef-1e-10)
                wins[k+2]+=int(err<er-1e-10)
            wins[4]+=int(max(s1,s2)<er-1e-10)
            worse+=int(min(s1,s2)>zero+1e-10)
        check("S6",group+" affine, monotone, joint advantage and joint loss",[wins[j]for j in range(5)]+[worse],{"J":[11,11,2,4,2,11],"Z":[10,5,3,1,1,9]}[group])


def retrieval():
    def paired(z,w):
        first=Counter()
        for r in z:
            tag=r["tag"]
            a,b,c,d,j,k=num(r,'free','local','closed_free','closed_local','extra_inside','extra_outside')
            assert d-c==j-k
            assert float(r['free_min'])<=a<=float(r['free_max'])<=c
            assert float(r['local_min'])<=b<=float(r['local_max'])<=d
            first['hit']+=int(a==1)
            first['global']+=int(a<b)
            first['connected']+=int(b<a)
            first['delay']+=int(a==b and a>1)
            first['flip']+=int((a-b)*(c-d)<0)
            first['untie']+=int(a==b and c!=d)
            w[tag]=[max(i,x)for i,x in zip(w[tag],[a,b])]
        return [first[k]for k in ('hit','global','connected','delay','flip','untie')]
    z=rowset(read("connected/Z/requests"),clock="standard",method="old",threshold_Nm=230000000)
    cost=defaultdict(lambda:[0,0])
    check("S7","First-hit counts and different comparisons at whole levels",paired(z,cost),[153,66,21,31,6,1])
    assert len(cost)==85 and len(z)==271
    u,v=np.array(list(cost.values()),dtype=int).T

    assert np.all(np.sort(u)<=np.sort(v))
    check("S7","Faster contiguous paths, global and contiguous coverage at five",list(map(int,[sum(v<u),sum(u<=5),sum(v<=5)])),[10,43,39])
    loc=rowset(read('localization/Z/paths'),clock='standard')
    for m,ref,wins,sm in [('spectrum',[0,1,21],33,.3490),('finite',[0,0,20],38,.5422)]:
        cols=[rowset(loc,method=m,timing=q)for q in ['fixed','common','separate']]
        assert all(len(g)==85 for g in cols)
        check("S7",m+" Z misses for three offset models",[sum(int(r['miss'])for r in g)for g in cols],ref)
        check("S7",m+" Z smallest score radius",min(float(r['radius_MNm'])for r in cols[0]),sm,5e-5)
        check("S7",m+" Z path ties allowing failure at the boundary",sum(int(r['miss_at_radius'])for r in cols[0]),wins)
        assert sum(int(r['impossible'])for r in cols[-1])==20

    source=ROOT/'inputs/paired_records/W_standard.npz'
    with source.open('rb')as f:SOURCES[source.relative_to(ROOT.parent).as_posix()]=hashlib.file_digest(f,"sha256").hexdigest()
    with np.load(source,allow_pickle=False)as ar:
        waves={(str(label),float(length)):np.abs(y)for label,yy in zip(ar['tag'],ar['changed_Nm'])for length,y in zip(ar['length_m'],yy)}
    assert len(waves)==320 and all(v.shape==(5401,)for v in waves.values())
    levels={k:(241500000 if max(v)>=241500000 else 230000000 if max(v)>=230000000 else 0)for k,v in waves.items()}
    valid={k[0]for k,q in levels.items()if q}
    check("S7","Qualifying paths and records at lower and upper levels",[len(valid),sum(i>0 for i in levels.values()),len({k[0]for k,i in levels.items()if i>230000000}),sum(i>230000000 for i in levels.values())],[53,174,34,107])
    pairs=read("timing/inspections")
    maps=defaultdict(set);fail=defaultdict(set);shared=defaultdict(set);sep=defaultdict(set)
    absent=set();identified=set()
    for k,y in waves.items():
        c=levels[k]
        if c and not np.any((y[:-2]>=c)&(y[1:-1]>=c)&(y[2:]>=c)):
            absent.add(k[0])
    for row in pairs:
        k=(row['tag'],float(row['ell']))
        x=waves[k];ids=list(map(int,row['indices'].split()))
        assert len(set(ids))==len(ids)==int(row['budget'])
        assert np.array_equal(x[ids],np.abs(np.asarray(row['values_Nm'].split(),dtype=float)))
        m=row['rule'];c=levels[k]
        assert found_or_missed(x,ids,c,row)
        if not c:continue
        if max(x[ids])<c:fail[m].add(k[0])
        if m in ('spectrum_top_5','finite_top_5'):

            hits=np.array([[0<=j+h<len(x) and x[j+h]>=c for j in ids]for h in [-1,0,1]])
            if not hits.any(axis=1).all():shared[m].add(k[0])
            if not hits.all(axis=0).any():sep[m].add(k[0])
            if not hits[1].any():identified.add(k)
    for row in rowset(pairs,style='top',budget=5):
        if row['method']in ('spectrum','finite'):
            maps[(row['tag'],row['ell'])].update(map(int,row['indices'].split()))
    counts=[len(fail[m+'_top_'+str(i)])for i in [1,5,20]for m in ['old','reaction','spectrum','finite']]
    check("S7","Missed paths by budget and ranking in W",counts,[38,42,3,9,32,32,1,3,11,18,0,0])
    check("S7","Adjacent readings and uniform control",[len(fail[k])for k in ('spectrum_window_5','finite_window_5','uniform_spread_5')],[2,1,52])
    check("S7","Distinct times across both lists",sum(map(len,maps.values())),1779)
    check("S7","Locations of misses",sorted(identified),[("wt036",30.),("wt053",30.),("wt054",30.)])
    check("S7","Common offsets, separate offsets and unavoidable losses in W",[len(v[k])for v in [shared,sep]for k in ['spectrum_top_5','finite_top_5']]+[len(absent)],[3,5,16,17,16])
    section=fail['old_top_5'];anylist=fail['spectrum_top_5']|fail['finite_top_5']
    a=len(section-anylist);b=len(anylist-section)
    check('S7','Paired counts',[a,b,len(section&anylist),len(valid-(section|anylist))],[29,0,3,21])
    p=sum(comb(a+b,i)for i in range(a,a+b+1))/2**(a+b)
    check("S7","Exact paired probability",p,2**-29)
    check("S7","Upper bound before directional rounding",float(beta.ppf(.95,len(anylist)+1,len(valid)-len(anylist))),.13984873235230535,1e-12)
    assert sum(0<np.count_nonzero(waves[k]>=v)<=2 for k,v in levels.items() if v)==21
    ranks={(r['tag'],float(r['ell']),r['method'],int(r['limit_Nm'])):r['first']for r in read('timing/ranks')}
    miss=[];retained=[]
    for nm in ['spectrum','finite']:
        found=0
        for r in read("timing/targets"):
            k=(r['tag'],float(r['ell']));c=levels[k]
            if not c:continue
            ix=int(ranks[(*k,nm,c)])
            if k in identified:miss.append(ix)
            found+=int(float(r[nm+'_MNm'])*1e6<c and ix<=5)
        retained.append(found)
    check("S7","First ranks for W036, W053 and W054",miss,[1,7,5,6,6,9])
    check("S7","Forecast below the highest attained level but retrieval succeeds",retained,[12,11])

def found_or_missed(x,ids,c,row):
    assert bool(int(row["miss"]))==bool(c and max(x[ids])<c)
    return True


def physical():
    for state,label,counts,minima,ranks in [('P','parked',[30,40,19],[.9137,.9252,.8928,.8698],[.9929,.3233,.2935]),('R','rated',[39,46,36],[.9367,.9751,.9140,.8901],[.9973,.2696,.2664])]:
        stamp=records("field/tables/"+label+"_timestamps.csv")
        assert len(rowset(stamp,hz=100,valid=840000,ten_minute_windows=14))==4
        comparisons=rowset(read('field/budgets'),budget=8,record=state)
        same_bearing=rowset(comparisons,relation='matched')
        rotated=rowset(comparisons,relation='orthogonal',scheme='rank')
        g=[rowset(same_bearing,scheme=s)for s in ['neighbours','rank','sep2']]
        for rows in g+[rotated]:
            assert len({r['case']for r in rows})==len(rows)==56
            for r in rows:
                peak,found,ratio,control,gain=num(r,'peak','accessed','ratio','circle_mean','lift')
                same(found/peak,ratio)
                same(ratio-control,gain)
                assert found<=peak and int(r['exact'])==(peak==found)
        check('S8',label+' matched hits',[sum(int(q['exact'])for q in w)for w in g],counts)
        check('S8',label+' minima with and without timing offsets',[min(float(q[k])for q in w)for k in ['ratio','d10_min']for w in g[1:]],minima,5e-5)
        check('S8',label+' mean retention and rotated timing control',[mean(float(q[k])for q in w)for w,k in [(g[1],'ratio'),(rotated,'ratio'),(rotated,'circle_mean')]],ranks,5e-5)
    raw=result("pile/conversion")
    check('S8','Channel pairs and departures after common prefix',[len(raw),sum(int(r['first_break'])<min(int(r[k])for k in ['raw_len','conv_len'])for r in raw)],[35,12])
    assert all(float(r['gap_common'])<1e-6 and int(r['first_break'])==int(r['common'])for r in raw)
    ps=result("pile/summary")
    for name,expected in [('primary',[0,0]),('band_primary',[19,10]),('band_high_r2',[16,8])]:
        check('S8','Matched inputs for '+name,[int(unique(ps,setting=name,axes='both',mount=m,tolerance='0.1',location='depth')['pairs'])for m in ['cap','shaker']],expected)
    rows=rowset(result('pile/error_split'),location="depth")
    for r in rows:
        e,w,b=num(r,'E','W','B')
        same(e*e,w*w+b*b)
    cap=rowset(rows,mount='cap')
    for endpoint,sz,ref in [(False,18,[1.1553,.8642,.7667]),(True,20,[.1956,.0785,.1316])]:
        group=[r for r in cap if (int(r['nominal'])>=5)==endpoint]
        assert len(group)==sz
        check('S8','Pile medians above 4 Hz'if endpoint else 'Pile medians through 4 Hz',[median(float(q[k])for q in group)for k in ['E','W','B']],ref,5e-5)
    for nl,domain,block,sub,first,second,target in [
        ('a','bridge','stress','reference','all_rebuild','all_update',[0,2]),
        ('b','bridge','local','reference','all_rebuild','all_update',[7,4]),
        ('c','frame','top','repeat','keep','all_rebuild',[16,10]),
        ('d','frame','top','repeat','all_rebuild','meter_rebuild',[16,8])]:
        outcomes=rowset(result(domain+'/states'),block=block)
        diff=[]
        for r in panel(71,nl):
            u=unique(outcomes,state=r['state'],method=first)
            v=unique(outcomes,state=r['state'],method=second)
            deltas=[(float(v[key])-float(u[key]))*100 for key in ['wave_l2','peak_l2']]
            for term,key in zip(deltas,['wave_l2_change','peak_l2_change']):same(term,float(r[key]))
            if r['category']!=sub:diff.append(deltas)
        assert len(diff)==(8 if domain=='bridge'else 16)
        check('S8','Fig. S71('+nl+') reductions by state',[sum(x<0 for x in k)for k in zip(*diff)],target)
    gap=rowset(result("frame/trials"),category="gap",method="meter_rebuild")
    check('S8','Frame gap trials and underestimated peaks',[len(gap),sum(float(r["peak_bias"])<0 for r in gap)],[25,24])
    orion=result("orion/records")
    n=Counter((r["beam"],r["level"],r["torque"])for r in orion)
    assert len(n)==60 and set(n.values())=={9}
    check('S8','Orion records and reduced-torque targets',[len(orion),sum(int(r["torque"])!=80 for r in orion)],[540,432])
    for r in result('orion/controls/peaks'):
        p,a,b,e,o=num(r,'p','plus','minus','even','odd')
        same(e,(a+b)/2-p)
        same(o,(a-b)/2)
        assert e>=-1e-12
    for n,others,z in [(8192,3,[.7177,.6754,.6773,.1578,.1611]),(32768,5,[.3112,.2349,.2241,.1216,.1244])]:
        rows=rowset(panel(72,'d'),window=n)
        assert len(rows)==len(set(r["assignment"]for r in rows))==6
        best=unique(rows,assignment='123')
        check("S8",str(n)+" segment alternatives improving waveform and threshold loss",[sum(float(r[k])<float(best[k])for r in rows)for k in ['wave_error','obligation']],[0,others])
        overall=result('orion/controls/overall')
        vals=[float(unique(overall,window=n,mode=v,method=q)['obligation'])for v,q in [('raw','none'),('raw','identity'),('raw','reverse'),('equal_rms','none'),('equal_rms','identity')]]
        check('S8',str(n)+' segment losses for addition, reversal and amplitude matching',vals,z,5e-5)
    rows=panel(73,'a')
    part=defaultdict(list);both=0
    for r in rows:
        base,u,v,a,b=num(r,'base','plus','minus','lo','hi')
        x=(a+b)/2-base;even=(u+v)/2-base;odd=(u-v)/2
        before,after,rev=[max(abs(y-a),abs(y-b))for y in [base,u,v]]
        sy=before-(after+rev)/2;dr=(rev-after)/2
        same(sy,abs(x)-max(abs(x-even),abs(odd)))
        same(sy,float(r['symmetric_saving']))
        same(dr,float(r['directional_saving']))
        assert (max(after,rev)<before)==(abs(x-even)+abs(odd)<abs(x))
        if max(after,rev)<before:
            assert x>0
            both+=1
        part[r['tag']].append([sy,dr,before-after])
    assert len(part)==100 and set(map(len,part.values()))=={4}
    check('S8','Both signs improve despite the same increment magnitude',both,104)
    vals=np.asarray([np.mean(part[k],axis=0)for k in sorted(part)])
    check("S8","Mean symmetric, directional and net gain",list(vals.mean(axis=0)),[-2.4784,10.2911,7.8127],5e-5)
    draw=np.random.default_rng(240812).integers(0,100,(10000,100))
    quant=np.percentile(vals[:,2][draw].mean(axis=1),[2.5,97.5])
    check("S8","Bootstrap limits from paired means",list(quant),[6.5748,9.1149],5e-5)


def decisions():
    estimates=result('sensitivity/OffsetMatched')
    table=result('sensitivity/Thresholds')
    bands=panel(74,'a')
    counts=panel(75,'b')
    checks=result('broadband/Summary')
    for i,method in enumerate(['spectrum','finite']):
        effect=unique(estimates,method=method,length_m='all')
        check('S9','All restraints '+method,num(effect,'matched_offset_failed','feedback_failed'),[60,[21,19][i]])
        quarter=unique(bands,method=method,threshold='230')
        check('S9','Critical half-band '+method,float(quarter['min_half_band']),[6.1237,9.8781][i],1e-8)
        check('S9','Feasible thresholds '+method,sum(int(x['feasible']) for x in table if x['method']==method),12)
        channel=['spectral','finite'][i]
        for e,expected in [('5',1),('100',[14,6][i]),('1000',[75,90][i])]:
            obs=unique(counts,method=channel,epsilon_kNm=e)
            check('S9','Changes at '+e+' kN m '+method,int(obs['changed']),expected)
    total=[sum(int(r[n]) for r in checks) for n in ['certified','mix_certified','changed','unresolved']]
    check('S9','Pointwise margin, mixture, witnesses and unclassified',total,[36116,3,745,0])
    contrasts=result('interactions/Contrasts')
    matched=result('interactions/Coverage')
    cal=result('interactions/Calibration')
    for method,expected in [('spectrum',35),('finite',37)]:
        row=unique(contrasts,cohort='Z',threshold=230,method=method)
        check('S9','Additional paths gained under reselection '+method,int(row['interaction_count']),expected)
    check('S9','Matched totals and conflicting directions',[len(matched),sum(int(q['opposite']) for q in matched)],[53,0])
    q=unique(matched,answers=456)
    check('S9','Common requests, wrong answers and complete paths',[int(q[field]) for field in ('shared_answers','shared_wrong','spectrum_four','finite_four','shared_four')],[449,2,90,88,86])
    for design,expected in [('20_5+22_4',[502.4,15.8]),('20_4+22_5',[467.2,5.4]),('all4',[486.72,11.24])]:
        q=unique(cal,design=design,method='finite')
        check('S9','Equal calibration size '+design,num(q,'mean_answers','mean_failed'),expected,1e-10)
    assert all(sum(int(r[n]) for n in ['certified','mix_certified','changed','unresolved'])==512 for r in checks)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--until',type=int,choices=range(1,10),default=9)
    opt=ap.parse_args()
    if opt.out.resolve().is_relative_to(ROOT):
        raise ValueError('Choose an output directory outside Data and Code.')
    opt.out.mkdir(parents=True,exist_ok=False)
    print("Starting",flush=True)
    for n,func in [(0,archive),(1,mechanics),(3,paths),(5,refinements),(6,rotor),(7,retrieval),(8,physical),(9,decisions)]:
        if n<=opt.until:
            func()
            print(func.__name__,len(REPORT),flush=True)
    rows=dict(checks=REPORT,sha256=SOURCES,total=len(REPORT),inputs=len(SOURCES))
    (opt.out/'Supplement.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2,allow_nan=False,default=lambda x:x.item())+'\n',encoding='utf-8')
    with (opt.out/'Checks.csv').open('w',encoding='utf-8-sig',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(REPORT[0]))
        w.writeheader()
        w.writerows(REPORT)
if __name__=="__main__":main()

