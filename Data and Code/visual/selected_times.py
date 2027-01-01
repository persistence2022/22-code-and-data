from group import *
from collections import Counter
from fractions import Fraction
from math import comb,ceil,log10
from matplotlib.patches import Rectangle
RANK=[('old','Section',GREY,'s',':'),('reaction','Reaction',PLUM,'D','-.'),*MODES]
ORDER_KEYS=[r[0]for r in RANK]
LABELS=['Section','Reaction','Spectral','Finite']
def linekey(ax,items,**kw):
    opt=dict(handlelength=1.3,columnspacing=.85,handletextpad=.36,fontsize=8.1)
    opt.update(kw)
    above(ax,items,**opt)
def integer_axis(ax,y,top=.09,low=.055):
    h=max(max(y),1)
    ax.set_ylim(-max(.25,low*h),h*(1.+top))
    nice(ax,5,integer=True);fix_ticks(ax)
def hist(v):
    if v<=1:return 0
    if v<=5:return 1
    if v<=20:return 2
    return 3
def list_cost(primary,records):
    out=[];used=set()
    pred=[q for q in records if q['style']=='top'and int(q['budget'])==5 and q['method']in('spectrum','finite')]
    seen={(q['tag'],float(q['ell']),q['method']):q for q in pred}
    assert len(seen)==len(pred)==len(primary)*2
    for row in primary:
        tag=row['tag'];ell=float(row['ell'])
        assert (tag,ell)not in used
        used.add((tag,ell))
        rr=[seen[tag,ell,k]for k in ('spectrum','finite')]
        a,b=[set(map(int,x['indices'].split()))for x in rr]
        assert len(a)==len(b)==5 and min(a|b)>=0 and max(a|b)<=5400
        assert len(a|b)==10-len(a&b)
        out.append(dict(tag=tag,ell_m=ell,spectrum=rr[0]['indices'],finite=rr[1]['indices'],
                        overlap=len(a&b),distinct=len(a|b)))
    return out
def comparison():
    trial=PROOF
    p=Work(49,509)
    folder='timing_rehearsal/' if trial else 'timing/'
    group='Z'if trial else 'W'
    def source(t):return p.csv(folder+t)
    data=source('primary')[0]
    truth,checks,controls,orders=[source(v)for v in ('targets','inspections','controls','ranks')]
    traces=source('paths')
    n=int(data['paths']);h=int(data['eligible'])
    assert n==(8 if trial else 80) and len(truth)==n*4 and len(checks)==17*len(truth)
    ids={z['tag']for z in traces};elig={z['tag']for z in traces if int(z['eligible'])}
    assert len(ids)==n and len(elig)==h and h>0
    origins=[r for r in p.csv('localization/'+group+'/paths')if r['tag']in ids and r['clock']=='standard']
    assert len(origins)==len(elig)*12
    u={(x['tag'],x['method'],x['timing']):x for x in origins}
    assert len(u)==len(origins)
    def stage(tag,key0):return int(u[tag,key0,'fixed']['required'])
    ticks={k:[stage(z,k) for z in sorted(elig)]for k in ORDER_KEYS}
    for tag in sorted(elig):
        for m in ORDER_KEYS:
            j=max(int(y['first'])for y in orders if y['tag']==tag and y['method']==m and int(y['attained']))
            assert stage(tag,m)==j
    a,b,c,d,e,f=p.layout(3,2,pad=(41,23,9,33))

    aa=[];x=np.arange(len(LENGTHS));legs=[]
    for level,cut,color,mark in [(1,230,TEAL,'o'),(2,241.5,GOLD,'D')]:
        q=[]
        for ell in LENGTHS:
            y=[r for r in truth if float(r['ell'])==ell]
            assert len(y)==n
            hits=sum(int(r['level'])>=level for r in y)
            q.append(hits)
            misses=[v for v in checks if float(v['ell'])==ell and int(v['truth'])>=level and v['rule']=='old_top_5']
            assert len(misses)==hits
            aa.append(dict(ell_m=ell,cut_MNm=cut,paths=n,attained=hits,section_unresolved=sum(int(m['seen'])<level for m in misses)))
        t=x+(-.135 if level==1 else .135)
        for i,j in zip(t,q):
            solid(a,[i,i],[0,j],color,lw=1.35)
            label(a,i,j+n*.067,str(j),color,8.1,'center')
        dots(a,t,q,color,mark,open=level==2,size=4.9)
        legs.append(sample('%g MN m'%cut,color,mark,level==2))
        assert sum(q)==int(data['lower_targets'if level==1 else'upper_targets'])
    linekey(a,legs,columnspacing=1.5)
    cats(a,['%g'%v for v in LENGTHS]);axes(a,'Equivalent length (m)','Records reaching level')
    integer_axis(a,[max(z['attained']for z in aa)+.115*n],.045)
    p.data('a',aa)

    bb=[];items=[]
    for j,(k,txt,col0,m,sty)in enumerate(RANK):
        r=np.sort(ticks[k])
        grid=np.arange(1,21)
        vals=len(r)-np.searchsorted(r,grid,side='right')
        for m0 in (1,5,20):
            row=single(controls,U='all',rule=k+'_top_'+str(m0))
            assert int(row['failed_paths'])==vals[m0-1]
        bb.extend(dict(method=k,budget=i,eligible=h,failures=y)for i,y in zip(grid,vals))
        b.step(grid,vals,where='post',color=col0,ls=sty,lw=1.04,zorder=2.5)
        pts=[1,3,5,9,14,19]if j%2==0 else [2,4,6,11,16,20]
        dots(b,pts,[vals[i-1]for i in pts],col0,m,open=j%2==1,size=3.56)
        items.append(key(txt,col0,m,sty,open=j%2==1,ms=3.5))
    linekey(b,items,columnspacing=.71)
    ref(b,5,INK,True,':',.83)
    axes(b,'Readings per target','Missed paths',xr=(.38,20.62),xt=[1,5,10,15,20])
    integer_axis(b,[v['failures']for v in bb])
    p.data('b',bb);p.data('b_ranks',orders)

    table=Counter();cc=[]
    for z in sorted(elig):
        x0=stage(z,'old');fs=stage(z,'spectrum');ff=stage(z,'finite')
        y0=max(fs,ff)
        ix=hist(x0);iy=hist(y0)
        table[ix,iy]+=1
        rec=single(traces,tag=z)
        assert (int(rec['old_top_5']),int(rec['either']))==(int(ix>=2),int(iy>=2))
        cc.append(dict(tag=z,original=x0,spectral=fs,finite=ff,both=y0,old_bin=ix,forecast_bin=iy))
    discord=Counter()
    rendered=[]
    for xi in range(4):
        for yi in range(4):
            k=('neither' if xi<2 else 'a')if yi<2 else ('b' if xi<2 else 'both')
            v=table[xi,yi];discord[k]+=v
            color=dict(a=TEAL,b=GOLD,neither=GREY,both=GREY)[k]
            p0=.16+.75*(v/max(table.values()))**.55 if v else 0
            c.add_patch(Rectangle((xi-.487,yi-.487),.974,.974,lw=0,facecolor=hue(color,p0)if v else LIGHT,zorder=1.2))
            label(c,xi,yi,str(v),('white'if p0>.70 else INK)if v else GREY,9.1,'center',b=bool(v))
            rendered.append(dict(old_bin=xi,forecast_bin=yi,count=v,result=k))
    assert sum(discord.values())==h
    for k0,v in discord.items():assert v==int(data[k0])
    va,vb=discord['a'],discord['b']
    assert Fraction(data['tail'])==Fraction(sum(comb(va+vb,i)for i in range(va,va+vb+1)),2**(va+vb))
    levels=['1','2–5','6–20','>20']
    axes(c,'Required rank from section','Larger forecast rank',xr=(-.5,3.5),yr=(-.5,3.5),grid=None)
    c.set_xticks(range(4),levels);c.set_yticks(range(4),levels)
    ref(c,1.5,INK,True,'-',.97);ref(c,1.5,INK,False,'-',.97)
    note(c,.5,1.102,f'{h} eligible paths',INK,sz=8.6,ha='center',b=False)
    p.data('c',rendered);p.data('c_paths',cc);p.data('c_primary',[data])

    dd=[]
    for i,policy in enumerate(('top','window','spread')):
        qs=[]
        options=ORDER_KEYS if i!=2 else ['uniform']
        for j,t in enumerate(options):
            z=single(controls,U='all',method=t,style=policy,budget=5);dd.append(z)
            qs.append(int(z['failed_paths']))
        cl,m,off0=[(TEAL,'o',-.125),(GOLD,'s',.125),(PLUM,'D',0)][i]
        js=np.arange(len(qs))+off0+(4 if i==2 else 0)
        for pos,y in zip(js,qs):solid(d,[pos,pos],[0,y],cl,lw=1.)
        dots(d,js,qs,cl,m,open=i==1,size=4.6)
    linekey(d,[sample('Ranked',TEAL,'o'),sample('Adjacent',GOLD,'s',True),sample('Uniform',PLUM,'D')])
    cats(d,LABELS+['Grid'])
    axes(d,'Source of five times','Missed paths')
    integer_axis(d,[int(r['failed_paths'])for r in dd])
    p.data('d',dd)
    ee=[];items=[]
    for k,(what,display,color,mark)in enumerate([('fixed','Exact',TEAL,'o'),('common','Common',PLUM,'s'),('separate','Separate',GOLD,'^')]):
        vals=[]
        for method in ORDER_KEYS:
            zz=[u[tag,method,what]for tag in elig]
            misses=sum(int(j['miss'])for j in zz)
            no_order=sum(int(j['impossible'])for j in zz)
            ee.append(dict(method=method,timing=what,paths=h,failed=misses,unavoidable=no_order))
            vals.append(misses)
        xx=x+off(k,3,.19)
        for pos,y in zip(xx,vals):solid(e,[pos,pos],[0,y],color,lw=.87)
        dots(e,xx,vals,color,mark,open=k==1,size=4.32)
        items.append(sample(display,color,mark,k==1))
    forced={i['unavoidable']for i in ee if i['timing']=='separate'}
    assert len(forced)==1
    for k in ORDER_KEYS:
        nums=[y['failed']for y in ee if y['method']==k]
        assert nums==sorted(nums)
        assert nums[0]==next(int(y['failed_paths'])for y in dd if y['method']==k and y['style']=='top')
    linekey(e,items)
    cats(e,LABELS)
    axes(e,'Source of ranked times','Paths without a guarantee')
    integer_axis(e,[s['failed']for s in ee])
    p.data('e',ee)
    p.data('e_paths',[q for q in origins if q['tag']in elig])

    zz=list_cost(truth,checks)
    ff=[];items=[]
    for i,(ell,(cl,m,st))in enumerate(zip(LENGTHS,SUP)):
        counter=Counter(y['distinct']for y in zz if y['ell_m']==ell)
        assert sum(counter.values())==n
        items.append(sample('%g m'%ell,cl,m,i%2==1))
        t=np.arange(5,11)+off(i,4,.185);ns=[counter[j]for j in range(5,11)]
        for pos,y,j in zip(t,ns,range(5,11)):
            ff.append(dict(ell_m=ell,unique_times=j,shared=10-j,targets=y))
            solid(f,[pos,pos],[0,y],cl,lw=.88)
        dots(f,t,ns,cl,m,open=i%2==1,size=3.66)
    linekey(f,items,columnspacing=.57)
    axes(f,'Distinct readings to audit both lists','Target records',xr=(4.47,10.53),xt=list(range(5,11)))
    integer_axis(f,[y['targets']for y in ff])
    p.data('f',ff);p.data('f_positions',zz)
    p.finish()
if __name__=='__main__':main({'49':comparison})

