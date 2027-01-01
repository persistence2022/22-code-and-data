from pathlib import Path
import sys
import argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'figures'))
from style import *
BASE=HERE/'tables'
METHODS=[('spectrum','Spectral',BLUE,'o','-'),('finite','Finite memory',RED,'^','--')]

def supply(p,path):
    f=BASE/path
    location='refinement/completion/tables/'+path
    p.sources[location]=dict(location=location,sha256=digest(f))
    return readrows(f)

def endplate(p):
    p.finish()
    row=json.loads((CHECK/(p.num+'.json')).read_text('utf-8-sig'))
    if row['outside']or row['text_overlap']or any(z['possible']for z in row['legends']):
        raise ValueError('Inspect layout for '+p.num)


def bounded(ax,n=5,axis='y',integer=False):
    cur=ax.xaxis if axis=='x'else ax.yaxis
    lo,hi=sorted(cur.get_view_interval())
    ticks=MaxNLocator(n,integer=integer,min_n_ticks=3).tick_values(lo,hi)
    cur.set_ticks([float(u)for u in ticks if lo<=u<=hi])




def markings(ax,centers,lo,value,width,kind,spacing):

    if kind is None:return
    for i,left,size in zip(centers,lo,value):
        if size<=0:continue
        if kind=='//':
            ys=np.arange(left+spacing*.5,left+size,spacing)
            for y in ys:
                x0=max(-width*.43, (left+spacing*.1-y)*width/spacing*.46)
                x1=min(width*.43,(left+size-spacing*.1-y)*width/spacing*.46)
                if x0<x1:
                    ax.plot([i+x0,i+x1],[y+x0*spacing/width/.46,y+x1*spacing/width/.46],
                            color=WHITE,ls='-',lw=.53)
        else:
            ny=max(1,int(round(size/spacing)))
            for j,y in enumerate(left+(np.arange(ny)+.5)*size/ny):
                ax.plot(i+width*(np.linspace(-.33,.33,3)if not j%2 else np.array([-.165,.165])),
                        [y]*(3 if not j%2 else 2),color=WHITE,marker='o',ms=1.12,mew=0,linestyle='none')

def panel90():
    p=Plate('S90',508)
    a,b,c,d,e,f=p.layout(3,2,pad=(44,22,12,31),gaps=(1.,2.))
    complete=supply(p,'full_coverage.csv')
    summary=supply(p,'audit_groups.csv')
    costs=supply(p,'audit_costs.csv')
    comps=supply(p,'audit_components.csv')
    odds=supply(p,'audit_joint.csv')
    assert len(complete)==320 and len(costs)==321*4 and len(comps)==160*4 and len(odds)==321
    assert sum(int(r['over_radius']) for r in complete)==int(single(summary,group='all')['outside'])


    groups=[('complement','Other',GREY,'s',':'),('query','Selected',PLUM,'D','-'),
            ('diagnostic','Diagnostic',TEAL,'^','--')]
    aa=[];bb=[];ha=[];hb=[]
    for name,t,co,m,ls in groups+[('unseen_paths','Other 40',GOLD,'o','-.')]:
        part=select(complete,earlier_group_unseen=1) if name=='unseen_paths' else select(complete,group=name)
        assert len(part)==int(single(summary,group=name)['requests'])
        mid=(col(part,'lo_Nm')+col(part,'hi_Nm'))/2e6
        distance=col(part,'distance_Nm')/1e6
        signed=np.sign(col(part,'peak_Nm')/1e6-mid)*distance
        if name!='unseen_paths':
            curve(a,mid,signed,co,m,None,open=name!='diagnostic',size=3.3 if name!='diagnostic'else 4.45,markeredgewidth=.68)
            aa.extend(dict(r,mid_MNm=u,signed_MNm=v) for r,u,v in zip(part,mid,signed))
            ha.append(sample(t,co,m,open=name!='diagnostic'))
        levels=np.sort(np.unique(np.r_[0.,distance]))
        count=np.array([sum(distance>x) for x in levels])
        survival=count/len(part)
        curve(b,levels,survival,co,m,ls,open=name!='diagnostic',drawstyle='steps-post',
              lw=.96,size=3.35,markevery=max(1,len(levels)//6))
        hb.append(key(t if name!='diagnostic'else 'Diag.',co,m,ls,open=name!='diagnostic',ms=3.55))
        bb.extend(dict(group=name,n=len(part),distance_MNm=x,above=y,fraction=z)
                  for x,y,z in zip(levels,count,survival))
    ref(a,0,BORDER)
    for v in (-5.75,5.75):ref(a,v,GOLD,ls=':',lw=.82)
    peak=max(5.75,max(abs(v['signed_MNm'])for v in aa))
    axes(a,'Original interval midpoint (MN m)','Signed gap (MN m)',yr=(-peak*1.1,peak*1.1))
    bounded(a,5,'x');bounded(a,5)
    above(a,ha,columnspacing=.83,handlelength=1.)
    p.data('a',aa);p.data('a_groups',summary)
    axes(b,'Absolute gap (MN m)','Fraction above gap',yt=[0,.25,.5,.75,1],yr=(-.035,1.047))
    bounded(b,6,'x')
    above(b,hb,columnspacing=.68,handletextpad=.28,handlelength=1.05)
    p.data('b',bb)


    prefs=[('edges','Edges',GREY,'s',':'),('centre','Centre',GOLD,'^','-.'),
           ('local','Local',BLUE,'o','-.'),('path','Path',PLUM,'D','-')]
    hc=[];hd=[];markers=[]
    for name,term,co,m,ls in prefs:
        rows=sorted(select(costs,priority=name),key=lambda r:int(r['budget']))
        y=col(rows,'unresolved')
        x=col(rows,'job_s')/3600
        assert np.all(np.diff(x)>0) and np.all(np.diff(y)<=0)
        assert y[0]==64 and y[-1]==0
        k=np.flatnonzero(y==0)[0]
        j=max(k,71)
        if name=='local' and np.array_equal(y,col(select(costs,priority='path'),'unresolved')) and np.allclose(
                x[:j+1],col(select(costs,priority='path'),'job_s')[:j+1]/3600):
            continue
        curve(c,x[:j+1],y[:j+1],co,None,ls,lw=1.,drawstyle='steps-post')
        curve(c,x[71],y[71],co,m,None,size=4.25,open=name!='path')
        hc.append(key('Local / path' if name=='path'else term,co,m,ls,open=name!='path'))
        markers.append(dict(rule=name,first_closed=int(k),first_job_h=x[k],displayed_through=int(j),at71_job_h=x[71]))
    axes(c,'Cumulative solver time (h)','Open components',yt=[0,16,32,48,64],yr=(-2.5,67))
    bounded(c,6,'x')
    above(c,hc,columnspacing=.78,handlelength=1.11,handletextpad=.35)
    p.data('c',costs);p.data('c_marks',markers)


    cohort=[]
    for name,term,co,m,ls in prefs:
        q=single(costs,priority=name,budget=71)
        cmp=select(comps,priority=name)
        assert len(cmp)==160 and sum(col(cmp,'missed'))==int(q['missed'])
        for method,title,colour,shape,line in METHODS:
            ks=select(cmp,method=method)
            cohort.append(dict(rule=name,method=method,method_label=title,policy=term,
                       unresolved=int(sum(col(ks,'unresolved'))),missed=int(sum(col(ks,'missed'))),
                       seen=int(sum(col(ks,'seen'))),prior=int(sum(col(ks,'prior'))),
                       paths=int(sum(col(ks,'final')))))
    idx=np.arange(4)
    high=np.zeros(4)
    for method,title,colour,shape,line in METHODS:
        vals=col(select(cohort,method=method),'unresolved')
        d.bar(idx,vals,.61,bottom=high,color=colour,edgecolor=WHITE,linewidth=.57)
        if method=='finite':markings(d,idx,high,vals,.61,'//',max(.87,max(high+vals)/14.))
        hd.append(swatch(title,colour))
        high+=vals
    top=max(1,max(high))
    for i,r in enumerate(high):
        label(d,i,r+.08*top,str(int(r)),INK,8.7,'center',b=True)
    axes(d,'Order at 71 queries','Open components',xt=idx,xr=(-.57,3.57),yr=(0,1.18*top))
    d.set_xticks(idx,[v[1]for v in prefs])
    bounded(d,5,integer=True)
    above(d,hd)
    p.data('d',cohort);p.data('d_flags',comps)


    x=col(odds,'budget')
    he=[];hf=[]
    observed=col(odds,'new_components')
    assert min(observed)==max(observed)
    if observed[0]:


        ends=[]
        for i,(name,term,co,m,ls)in enumerate(prefs):
            records=sorted(select(costs,priority=name),key=lambda r:int(r['budget']))
            first=next(int(r['budget'])for r in records if int(r['missed'])==0)
            closed=next(int(r['budget'])for r in records if int(r['unresolved'])==0)
            assert 0<first<=closed
            y=3-i
            if i%2==0:e.axhspan(y-.46,y+.46,facecolor=LIGHT,lw=0)
            e.hlines(y,first,closed,color=BORDER,lw=1.3)
            curve(e,first,y,RED,'o',None,open=True,size=4.45)
            curve(e,closed,y,TEAL,'D',None,size=4.05)
            label(e,first-5.2,y,str(first),RED,8.6,'right',b=True)
            label(e,closed+5.2,y,str(closed),TEAL,8.6,'left',b=True)
            ends.append(dict(order=name,seen=first,closed=closed))
        e.grid(False)
        axes(e,'Queries',None,[0,50,100,150,200],range(4),(-22,211),(-.51,3.51),None)
        e.set_yticks(range(4),[r[1] for r in prefs[::-1]])
        he=[sample('Failures seen',RED,'o',True),sample('All settled',TEAL,'D')]
        p.data('e_stops',ends)
        for field,title,co,ls in [('any_missed','Any miss',RED,'-'),('no_new_seen','None seen',GREY,'--'),
                                  ('correct_and_closed','All settled',TEAL,'-.')]:
            y=col(odds,field)
            if field=='no_new_seen' and np.array_equal(y,col(odds,'any_missed')):continue
            curve(f,x,y,co,None,ls,lw=1.08)
            hf.append(key(title,co,None,ls))
        axes(f,'Query budget','Probability',[0,71,160,240,320],[0,.25,.5,.75,1],(-5,325),(-.04,1.05))
        ref(f,71,BORDER,True,':')
    else:


        mean=col(odds,'mean_unresolved')
        for count,term,co,ls in [(1,'One',TEAL,'-'),(2,'Two',BLUE,'--'),(3,'Three',PLUM,'-.'),(4,'Four',GOLD,':')]:
            terms=[s for s in select(comps,priority='path') if s['need'] and len(s['need'].split('|'))==count]
            if not terms:continue
            y=np.array([len(terms)*(1-np.prod([(k-i)/(320-i)for i in range(count)])) for k in x])
            curve(e,x,y,co,None,ls,lw=1.08)
            he.append(key(term,co,None,ls))
        axes(e,'Query budget','Mean open components',[0,71,160,240,320],None,(-5,325))
        bounded(e,5,integer=True)
        ref(e,71,BORDER,True,':')
        y=col(odds,'closed')
        ok=y>0
        curve(f,x[ok],np.log10(y[ok]),TEAL,None,'-',lw=1.12)
        curve(f,x[71],np.log10(y[71]),PLUM,'D',None)
        axes(f,'Query budget','Log₁₀ closure probability',[71,120,160,200,240,280,320],None,(66,325))
        bounded(f,5)
        hf=[key('Random subset',TEAL,None,'-'),sample('71 queries',PLUM,'D')]
    above(e,he,columnspacing=.68,handletextpad=.27,handlelength=1.05)
    above(f,hf,columnspacing=.86,handletextpad=.37,handlelength=1.2)
    p.data('e',costs if observed[0]else odds);p.data('f',odds)
    endplate(p)



def panel91():
    p=Plate('S91',509)
    a,b,c,d,e,f=p.layout(3,2,pad=(43,22,12,31),gaps=(1.,2.))
    events=supply(p,'full_events.csv')
    pairs=supply(p,'full_pairs.csv')
    summaries=supply(p,'full_stats.csv')
    scores=supply(p,'class_summary.csv')
    bounds=supply(p,'class_envelopes.csv')
    native=select(events,clock='native')
    x0=select(pairs,clock='native')
    assert len(native)==len(x0)==320
    assert [(r['tag'],r['ell'])for r in native]==[(r['tag'],r['ell'])for r in x0]


    x=col(x0,'fixed_Nm')/1e6
    y=col(x0,'delta_Nm')/1e6
    assert min(y-x)>=-1e-12
    r0=min(max(y),max(x));l0=max(min(x),min(y))
    curve(a,[l0,r0],[l0,r0],GREY,None,':',lw=1.)
    for ax in (a,b):
        ref(ax,0,BORDER)
        ref(ax,0,BORDER,True)
    ha=[]
    for k,title,co,m in [(0,'Other',GREY,'o'),(1,'Reversed',RED,'^')]:
        ok=col(x0,'flip')==k
        if not ok.any():continue
        curve(a,x[ok],y[ok],co,m,None,open=not k,size=3.55 if k else 3.04,markeredgewidth=.65)
        ha.append(sample(title,co,m,not k))
    a.set_xscale('asinh',linear_width=.4)
    a.set_yscale('asinh',linear_width=.4)
    def clean_ticks(ax,way,ticks):
        axis=ax.xaxis if way=='x'else ax.yaxis
        left,right=axis.get_view_interval()
        z=[i for i in ticks if left<=i<=right]
        axis.set_ticks(z,[f'{v:g}'.replace('-','−') for v in z])
        axis.set_minor_locator(mpl.ticker.NullLocator())
    ticks=[-100,-20,-5,-1,0,1,5,20,100]
    axes(a,'Oriented update (MN m)','Peak change (MN m)')
    clean_ticks(a,'x',ticks);clean_ticks(a,'y',ticks)
    above(a,ha+[key('Equal',GREY,None,':')],columnspacing=.9,handlelength=1.21)
    p.data('a',x0)
    hb=[]
    for j,title,co,m in [(0,'Same set',GREY,'o'),(1,'Changed set',PLUM,'D')]:
        z=select(native,net_changed=j)
        if not z:continue
        curve(b,col(z,'shift_ticks')*1.25,col(z,'gain_Nm')/1e6,co,m,None,
            open=not j,size=4.0 if j else 3.04,markeredgewidth=.63)
        hb.append(sample(title,co,m,not j))
    b.set_xscale('asinh',linear_width=8.)
    b.set_yscale('asinh',linear_width=.04)
    axes(b,'Shift of the peak (ms)','Reselection gain (MN m)')
    clean_ticks(b,'x',[-100000,-1000,-30,0,30,1000,100000])
    clean_ticks(b,'y',[0,.05,.2,1,5,20,100])
    above(b,hb)
    p.data('b',native)
    clocks=[('native','1.25',TEAL,'o'),('middle','2.5',GOLD,'s'),('coarse','50',PLUM,'^')]

    hc=[];hd=[];parts=[];rr=[]
    for j,(clock,title,co,m) in enumerate(clocks):
        z=[single([r for r in summaries if r['ell']!='all'],clock=clock,ell=ell)for ell in (7.5,10.,22.5,30.)]
        assert all(int(r['n'])==80 for r in z)
        x=np.arange(4)+.215*(j-1)
        y0=col(z,'median_abs_delta_Nm')/1e6
        y1=col(z,'q95_abs_delta_Nm')/1e6
        c.vlines(x,y0,y1,lw=1.15,color=co)
        curve(c,x,y0,co,m,None,size=4.17)
        curve(c,x,y1,co,m,None,open=True,size=4.17)
        hc.append(key(title+' ms',co,m,'-',open=True));parts+=z
        rr.append(single(summaries,clock=clock,ell='all'))
    axes(c,'Flexibility length (m)','Absolute change (MN m)',xt=np.arange(4),xr=(-.53,3.53),yr=(0,max(col(parts,'q95_abs_delta_Nm'))*1.1e-6))
    c.set_xticks(range(4),['7.5','10','22.5','30'])
    bounded(c,5)
    above(c,hc,columnspacing=.9,handlelength=1.13)
    p.data('c',parts)

    trans=[('by_fixed_update','Held'),('by_reselection','Time'),('restored','Restored'),('two_changes','Both')]
    nr=np.arange(len(trans))
    ymax=max(1,max(int(t[k])for k,lbl in trans for t in rr))
    for j,(clock,title,co,m) in enumerate(clocks):
        y=[int(rr[j][k]) for k,t in trans]
        x=nr+.228*(j-1)
        d.bar(x,y,.211,color=co,linewidth=.46,edgecolor=WHITE)
        for xi,yi in zip(x,y):
            label(d,xi,yi+.075*ymax,str(yi),INK,8.15,'center')
        hd.append(swatch(title+' ms',co))
    axes(d,'Change in allowed actions','Requests',xt=nr,xr=(-.55,3.55),yr=(0,ymax*1.18))
    d.set_xticks(nr,[label0 for name,label0 in trans])
    bounded(d,5,integer=True)
    above(d,hd,columnspacing=1.,handlelength=1.08)
    p.data('d',rr);p.data('d_sets',events)
    keys=['prior','zero_only','four_only','prior_zero','prior_held','prior_four','prior_both',
          'prior_middle','prior_coarse','prior_clocks','prior_query']
    tags=['P','0','4','P0','PH','P4','B','M','C','T','Q']
    ix=np.arange(len(keys))
    he=[];hf=[]
    for ax in [e,f]:
        ax.axvspan(4.61,5.39,facecolor=FAINT,zorder=.1,edgecolor='none')
        for cut in [2.5,6.5,9.5]:ref(ax,cut,BORDER,True,ls=':',lw=.69,z=.9)
    for j,(method,term,co,m,ls)in enumerate(METHODS):
        rec=[single(scores,comparison=key0,method=method)for key0 in keys]
        if not j:
            curve(e,ix,col(rec,'g_min'),GREY,'s',None,True,size=4.3)
            he.append(sample('Ordered',GREY,'s',True))
        curve(e,ix+(j-.5)*.24,col(rec,'f_bad'),co,m,None,size=4.2)
        curve(f,ix+(j-.5)*.24,col(rec,'p'),co,m,None,size=4.35)
        he.append(sample('S' if j==0 else 'F',co,m));hf.append(sample(term,co,m))
    axes(e,'Reference set','Failed paths',xt=ix,xr=(-.5,len(ix)-.5),yr=(0,max(col(scores,'g_min'))*1.12))
    e.set_xticks(ix,tags)
    bounded(e,5,integer=True)
    above(e,he)
    p.data('e',scores)
    ref(f,.025,INK,ls=':',lw=.83)
    f.set_yscale('log')
    z0,z1=f.get_ylim()
    ticks=[10.**j for j in range(-30,1) if z0<10.**j<z1]
    if len(ticks)>6:ticks=ticks[::2]
    f.set_yticks(ticks,['10'+str(int(round(np.log10(v)))).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))for v in ticks])
    f.minorticks_off()
    axes(f,'Reference set','Largest paired tail',xt=ix,xr=(-.5,len(ix)-.5))
    f.set_xticks(ix,tags)
    above(f,hf+[key('0.025',INK,None,':')],columnspacing=.92,handlelength=1.15)
    p.data('f',scores);p.data('f_bounds',bounds)
    endplate(p)



def panel93():
    p=Plate('S93',512)
    a,b,c,d,e,f=p.layout(3,2,pad=(44,22,13,31),gaps=(1.,2.))
    status=supply(p,'full_phase_status.csv')
    plans=supply(p,'full_phase_plans.csv')
    equal=supply(p,'full_phase_equal.csv')
    transfer=supply(p,'full_phase_transfer.csv')
    shifts=supply(p,'full_phase_checks.csv')
    witness=supply(p,'full_phase_witness.csv')
    assert len(status)==5*len(select(status,goal='both')) and len(plans)==15
    assert len(equal)==450 and len(transfer)==12 and len(shifts)==168
    assert not any(int(v['empty'])for v in status)



    seq=['zero','four','both','intersect','combined']
    names=['M0','M4','Both','Pair','All']
    colors=[GREY,RED,BLUE,PLUM,TEAL]
    symbols=['s','^','o','D','v']
    tt=[(r['tag'],r['ell'])for r in select(status,goal='zero')]
    mat={g:{(r['tag'],r['ell']):set(int(i)for i in r['single_offsets'].split('|') if i)
            for r in select(status,goal=g)} for g in seq}
    phases=[]
    for j in range(40):
        misses={g:{k for k in tt if j not in mat[g][k]}for g in seq}
        assert misses['both']==misses['zero']|misses['four']
        assert misses['combined']<=misses['intersect']<=misses['both']
        for g in seq:
            assert int(single(equal,goal=g,stride=40,shift=j)['changes'])==len(misses[g])
        phases.append(dict(offset=j,time_ms=1.25*j,zero_only=len(misses['zero']-misses['four']),
                         four_only=len(misses['four']-misses['zero']),both=len(misses['zero']&misses['four']),
                         need_pair=len(misses['both']-misses['intersect']),
                         masked_by_old=len(misses['intersect']-misses['combined']),
                         residual=len(misses['combined']),separate=len(misses['both'])))
    xx=col(phases,'time_ms')
    yy=max(1,max(col(phases,'separate')))
    for ax,task,keys in [(a,'a',[('zero_only','M0 only',GREY),('four_only','M4 only',RED),('both','Both',BLUE)]),
                         (b,'b',[('residual','Remain',TEAL),('masked_by_old','Prior',PLUM),('need_pair','Pair',GOLD)])]:
        handles=[];high=np.zeros(40)
        for key0,term,co in keys:
            size=col(phases,key0)
            if not np.any(size):continue
            ax.bar(xx,size,width=1.2,bottom=high,facecolor=co,edgecolor=WHITE,linewidth=.2)
            high+=size
            handles.append(swatch(term,co))
        assert np.array_equal(high,col(phases,'separate'))
        axes(ax,'Single phase in 50 ms period (ms)','Changed requests'if task=='a'else 'Requests by recovery stage',
             [0,10,20,30,40,50],None,(-.93,50.4),(0,yy*1.1))
        bounded(ax,5,integer=True)
        above(ax,handles,columnspacing=1.05,handlelength=1.12)
        p.data(task,phases)
    p.data('a_active',[r for r in status if int(r['single_slots'])<40]or status)
    p.data('b_states',status)


    modes=[('free','Free',GREY,'s'),('keep','Keep 0',GOLD,'^'),('any','Any',PLUM,'D')]
    x=np.arange(5)
    hc=[];highest=0;price=[]
    for j,(mode,term,co,m)in enumerate(modes+[('uniform','Equal',TEAL,'o')]):
        group=[single(plans,mode='any'if mode=='uniform' else mode,goal=g)for g in seq]
        y=50./col(group,'uniform_ms') if mode=='uniform' else col(group,'count')
        assert np.all(y==np.rint(y))
        highest=max(highest,max(y))
        X=x+(j-1.5)*.185
        c.vlines(X,0,y,color=co,lw=.96)
        curve(c,X,y,co,m,None,open=j in (0,3),size=4.14)
        hc.append(sample(term,co,m,j in (0,3)))
        price.extend(dict(goal=g,condition=mode,slots=int(z))for g,z in zip(seq,y))
    above(c,hc,handlelength=.95,columnspacing=.83,handletextpad=.32)
    axes(c,'Recovery target','Positions per period',x,None,(-.52,4.52),(0,highest*1.13))
    bounded(c,5,integer=True);c.set_xticks(x,names)
    p.data('c',price);p.data('c_uniform',equal)
    phase_values=supply(p,'full_phase_slots.csv')
    cells=supply(p,'full_phase_cells.csv')
    original=[int(v)for v in single(plans,goal='zero',mode='any')['offsets'].split('|')]
    regular=[int(v)for v in single(plans,goal='four',mode='any')['offsets'].split('|')]
    assert original==[0,9,18,27,31] and regular==[0,8,16,24,32]
    delta=1.25*np.arange(40)
    probe=[]
    for tag,co,ms,sty in [('yt039',BLUE,'o','-'),('yt040',GOLD,'s','--')]:
        r=single(cells,tag=tag,ell=10.)
        assert r['criterion']=='>' and int(r['qualifying'])==8
        vals=sorted(select(phase_values,tag=tag,ell=10.),key=lambda v:int(v['offset']))
        assert len(vals)==40 and [int(q['offset'])for q in vals]==list(range(40))
        margin=col(vals,'peak_Nm',int)-int(r['boundary_Nm'])
        slots=np.flatnonzero(margin>0)
        assert np.all(np.diff(slots)==1)
        def shifted(refs):
            return np.array([max(margin[(i+k)%40]for k in refs)for i in range(40)])
        old=shifted(original);new=shifted(regular)
        assert min(new)>0
        for j in range(40):
            q=single(shifts,mode='any',target='four',shift=j)
            assert (old[j]<=0)==(tag+'@10.0'in q['at'])
            probe.append(dict(tag=tag,ell=10,shift=j,shift_ms=delta[j],
                boundary_Nm=int(r['boundary_Nm']),M0_clock_margin_Nm=old[j],
                regular_clock_margin_Nm=new[j],regular_min_Nm=min(new)))
        curve(d,delta,old/1e3,co,ms,sty,lw=.86,open=tag=='yt040',size=2.72,markeredgewidth=.63)
        ref(d,min(new)/1e3,co,False,':',.86)
    ref(d,0,GREY,False,'-',.73)
    axes(d,'Common shift (ms)','Margin at 10 m (kN m)',[0,10,20,30,40,50],[-5,0,5,10,15,20],(-1,50.45),(-6.5,24.1),None)
    d.grid(False)
    above(d,[key('039',BLUE,'o'),key('040',GOLD,'s','--',open=True),
             key('Regular minima',GREY,None,':')],columnspacing=.9,handlelength=1.1,handletextpad=.31)
    p.data('d',probe);p.data('d_plans',plans)



    tgt=seq[1:2]+seq[3:]
    labs=['M4','Pair','All']
    e.grid(False)
    reuses=[]
    for i,(mode,term,co,m) in enumerate(modes):
        y=2-i
        initial=single(plans,mode=mode,goal='zero')
        for j,g in enumerate(tgt):
            q=single(transfer,mode=mode,target=g)
            assert int(initial['named_clocks'])==int(q['solutions'])
            x0=float(q['proportion']);assert 0<=x0<=1
            val='0'if int(q['transferable'])==0 else '100'if q['solutions']==q['transferable'] else (
                    '<0.1'if x0<.001 else '>99.9'if x0>.999 else f'{100*x0:.1f}')
            col0=hue(TEAL,.055+.9*x0)
            e.add_patch(plt.Rectangle((j-.5,y-.5),1.,1.,facecolor=col0,edgecolor=WHITE,lw=1.1))
            label(e,j,y,val+'%',WHITE if x0>.62 else INK,8.8,'center',b=True)
            reuses.append(dict(origin=mode,target=g,source_solutions=q['solutions'],
                               reusable=q['transferable'],share=x0))
    axes(e,'Transfer target',None,[0,1,2],[0,1,2],(-.5,2.5),(-.5,2.5),grid=False)
    e.set_yticks(range(3),[v[1]for v in modes][::-1]);e.set_xticks([0,1,2],labs)
    above(e,[swatch('Share of optimal M0 clocks',TEAL,TEAL)])
    p.data('e',reuses);p.data('e_witness',witness)


    from math import comb
    def shortest_arcs(goal):
        spans=[]
        for arc in mat[goal].values():
            if len(arc)==40:continue
            assert arc and sum((x-1)%40 not in arc for x in arc)==1
            spans.append(len(arc))
        return min(spans)
    u,v=shortest_arcs('zero'),shortest_arcs('four')
    assert (u,v)==(9,8)
    assert mat['four']['yt039','10.0']==set(range(29,37))
    assert mat['four']['yt040','10.0']==set(range(8))




    actions=[dict(added=z,positions=5+z,clocks=8*comb(5,z)*comb(4,z),
                  missed_four=2*z,missed_pair=z,missed_all=z,shifts=40)
             for z in range(5)]
    assert sum(r['clocks'] for r in actions)==int(single(plans,goal='zero',mode='any')['named_clocks'])
    assert all(int(single(transfer,target=g,mode='any')['transferable'])==actions[0]['clocks'] for g in seq[1:])
    f.grid(False)
    x=np.arange(5)
    y=col(actions,'clocks')
    f.bar(x,y,width=.67,color=[TEAL]+[PLUM]*4,edgecolor="none")
    for j,ct in enumerate(y):label(f,j,ct+25,str(int(ct)),INK,8.7,'center',b=True)
    axes(f,'Extra positions per period','Optimal M0 clocks',x,[0,100,200,300,400,500],(-.58,4.58),(0,552),grid=False)
    above(f,[swatch('Retained',TEAL,TEAL),swatch('Augmented',PLUM,PLUM)],columnspacing=1.25)
    p.data('f',actions);p.data('f_transfer',transfer);p.data('f_shifts',shifts)
    endplate(p)



def panel92():
    p=Plate('S92',505)
    a,b,c,d,e,f=p.layout(3,2,pad=(42,22,12,31),gaps=(1.,2.))
    neutral=supply(p,'neutral.csv')
    plan=supply(p,'allocation.csv')
    optimum=supply(p,'budget_frontier.csv')
    prob=supply(p,'budget_distribution.csv')
    witness=supply(p,'budget_allocations.csv')
    policy=supply(p,'order_list.csv')
    bounds=supply(p,'order_frontier.csv')
    local=supply(p,'order_obstruction.csv')

    counts=[]
    assert len(local)==80 and len(plan)==len(policy)==320
    a.grid(False)
    for x in range(5):
        for y in range(5):
            z=len(select(local,a=x,b=y))
            active=x+y>0
            shade=FAINT if not active else WHITE if z==0 else hue(TEAL,.12+.85*z/9.)
            a.add_patch(plt.Rectangle((x-.5,y-.5),1,1,facecolor=shade,edgecolor=EDGE,lw=.5))
            if z:label(a,x,y,str(z),WHITE if active and z>=5 else INK,9.5,'center',b=True)
            counts.append(dict(spectral=x,finite=y,paths=z))
    axes(a,'Required readings for S','Required readings for F',range(5),range(5),(-.5,4.5),(-.5,4.5),grid=False)
    above(a,[swatch('Already fixed',FAINT,BORDER),swatch('Affected paths',TEAL)])
    p.data('a',counts);p.data('a_sets',local)

    assert all(r['path']==r['local']for r in optimum)
    qb=optimum[:84]
    x=col(qb,'budget')
    handles=[]
    ref(b,71,INK,True,ls=':',lw=.78)
    for k,t,co,ls in [('edges','Edges',GREY,':'),('centre','Centre',GOLD,'-.'),
                      ('path','P, L',PLUM,'--'),('min_open','Optimum',TEAL,'-')]:
        curve(b,x,col(qb,k),co,None,ls,lw=1.14,drawstyle='steps-post')
        handles.append(key(t,co,None,ls))
    axes(b,'Query budget','Unresolved components',[0,15,30,45,60,71,83],
         [0,16,32,48,64],(-1,84),(-2,67))
    above(b,handles,columnspacing=.79,handletextpad=.32,handlelength=1.3)
    p.data('b',optimum)

    handles=[];dist=[]
    for n,co,m,ls in [(32,BLUE,'o','-'),(71,PLUM,'D','--'),(160,TEAL,'s','-.')]:
        subset=select(prob,budget=n)
        x=col(subset,'unresolved')
        y=col(subset,'probability')
        assert abs(sum(y)-1)<1e-12
        curve(c,x,y,co,None,ls,lw=.97)
        visible=y>.002
        curve(c,x[visible],y[visible],co,m,None,n!=32,size=3.45)
        handles.append(key(str(n)+' reads',co,m,ls,open=n!=32))
        dist.extend(subset)
    axes(c,'Unresolved components','Probability',[0,10,20,30,40,50,60,64],None,(-1.4,65.4),(-.008,.27))
    bounded(c,5);above(c,handles,columnspacing=1.,handlelength=1.24)
    p.data('c',dist)

    interior=32
    find=lambda r:r['tag']+'@'+r['ell']
    need={(r['tag'],m):set()for r in plan for m in ('spectrum','finite')}
    for r in plan:
        for m in ['spectrum','finite']:
            if int(r[m]):need[r['tag'],m].add(find(r))
    tags=sorted({s for (s,m),t in need.items()if t})
    q=single(optimum,budget=interior)
    j=single(bounds,budget=interior)
    block=set(map(find,policy[:interior]))
    best=set(single(witness,budget=interior)['positions'].split('|'))
    strategies=[('edges','Edges'),('centre','Centre'),('path','P, L'),
                ('block','Blocks'),('opt','Optimum')]
    hist=[];links=[]
    for name,title in strategies:
        ids=best if name=='opt'else block if name=='block'else {find(r)for r in plan if int(r[name+'_rank'])<=interior}
        assert len(ids)==interior
        counts=[0,0,0]
        for t in tags:
            bad=sum(bool(need[t,m]-ids) for m in ('spectrum','finite'))
            links.append(dict(rule=name,tag=t,open=bad))
            counts[bad]+=1
        u=counts[1]+counts[2]*2
        assert u==int(q['min_open'] if name=='opt'else j['open_components'] if name=='block'else q[name])
        if name in ['edges','centre','path']:
            assert counts[1]+counts[2]==int(single(neutral,priority=name,budget=interior)['unresolved_paths'])
        hist.append(dict(policy=name,budget=interior,closed=counts[0],one=counts[1],two=counts[2],open=u))
    bar=np.arange(len(hist));high=np.zeros_like(bar,dtype=float);handles=[]
    for k,t,co,hatch in [('closed','None',TEAL,None),('one','One',GOLD,'//'),('two','Two',PLUM,'..')]:
        v=col(hist,k)
        d.bar(bar,v,.66,bottom=high,color=co,linewidth=.48,edgecolor=WHITE)
        markings(d,bar,high,v,0.66,hatch,2.38)
        high+=v
        handles.append(swatch(t,co,WHITE))
    assert np.all(high==36)
    for i,z in enumerate(hist):label(d,i,38.45,str(z['open']),INK,8.6,'center',b=True)
    axes(d,'Allocation of 32 readings','Initially affected paths',bar,[0,9,18,27,36],(-.57,4.57),(0,41))
    d.set_xticks(bar,[t for n,t in strategies])
    above(d,handles)
    p.data('d',hist);p.data('d_paths',links);p.data('d_budget',witness);p.data('d_inputs',plan)

    view=bounds[33:51]
    x=col(view,'budget')
    curve(e,x,col(view,'hull'),GREY,None,'-',lw=1.15)
    curve(e,x,col(view,'optimal_gain'),TEAL,'o',None,True,size=5.2,markeredgewidth=.89)
    curve(e,x,col(view,'gain'),PLUM,'D',None,size=2.65)
    axes(e,'Query budget','Newly resolved components',[33,36,39,42,45,48,50],
         [42,44,46,48,50,52,54],(32.4,50.6),(40.7,54.65))
    above(e,[key('Relaxation',GREY),sample('Optimum',TEAL,'o',True),sample('Blocks',PLUM,'D')],
          columnspacing=.94,handlelength=1.15)
    p.data('e',view);p.data('e_sequence',policy)
    intro=bounds[:72]
    x=col(intro,'budget');y=col(intro,'extra')
    z=col(intro,'open_paths')-col(intro,'min_paths')
    assert max(y)==1 and min(z)>=0
    curve(f,x,z,GOLD,None,'-',drawstyle='steps-mid',lw=1.06)
    f.vlines(x[y>0],0,y[y>0],color=PLUM,lw=.62,ls=':')
    curve(f,x[y>0],y[y>0],PLUM,'o',None,size=3.85,markeredgewidth=.45)
    axes(f,'Query budget','Excess over each minimum',[0,10,20,30,40,50,60,71],[0,1,2,3,4],
         (-1,72),(-.22,4.29))
    above(f,[sample('Components',PLUM,'o'),key('Paths',GOLD,None,'-')])
    p.data('f',[dict(r,excess_paths=int(r['open_paths'])-int(r['min_paths']))for r in bounds])
    endplate(p)



if __name__=='__main__':
    ap=argparse.ArgumentParser(description='Matched modal peaks, recovery of path flags and finite query budgets.')
    ap.add_argument('--tables',type=Path,default=BASE)
    ap.add_argument('--only',nargs='*',type=int)
    cmd=ap.parse_args();BASE=cmd.tables
    available=sorted(int(k[5:])for k in globals()if k.startswith('panel')and k[5:].isdigit())
    for num in cmd.only or available:globals()['panel'+str(num)]()



