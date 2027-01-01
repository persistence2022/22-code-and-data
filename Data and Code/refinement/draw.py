import argparse,sys
from pathlib import Path
from fractions import Fraction
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'figures'))
from style import *
BASE=HERE/'tables'
MTH=(('spectrum','Spectral',BLUE,'o','-'),('finite','Finite memory',RED,'^','--'))
SETS=(('D1N1','5 / 1',GREY,'s','--'),('D2N2','2.5 / 2',TEAL,'o','-.'),('D4N2','1.25 / 2',GOLD,'^','--'),('D4N4','1.25 / 4',PLUM,'D','-'))
def supply(p,path):
    f=BASE/path
    location='refinement/tables/'+path
    p.sources[location]=dict(location=location,sha256=digest(f))
    return readrows(f)
def readboth(p,name):
    return [z for phase in ['design','evaluation']for z in supply(p,'stability/'+phase+'_'+name+'.csv')]
def endplate(p):
    p.finish()
    row=json.loads((CHECK/(p.num+'.json')).read_text('utf-8-sig'))
    if row['outside']or row['text_overlap']or any(z['possible']for z in row['legends']):
        raise ValueError('Inspect layout for '+p.num)
def labels0(a,data,axis='x'):
    labels=[t['tag'][2:]for t in data]
    if axis=='x':a.set_xticks(np.arange(len(data)),labels)
    else:a.set_yticks(np.arange(len(data)),labels)
def hits(a,z,mk,xs,y1,y2):
    a.vlines(xs,y1,y2,lw=1.4,color=z)
    for yy in [y1,y2]:curve(a,xs,yy,z,mk,None,True,size=3.9,markeredgewidth=.85)
def panel75():
    p=Plate('S75',505)
    a,b,c,d,e,f=p.layout(3,2,pad=(42,23,11,30),gaps=(1.5,1.5))
    raw=supply(p,'grid/targeted_cases.csv')
    cells=supply(p,'grid/targeted_cell_actions.csv')
    delta=supply(p,'grid/targeted_contrasts.csv')
    trace=supply(p,'grid/targeted_traces.csv')
    pk=supply(p,'grid/targeted_peaks.csv')
    check=supply(p,'grid/mini_contrasts.csv')
    for ax,tag,subjects,lim,steps in [(a,'a',[2,16,22,64],(-202,518),np.arange(-150,501,150)),
                                       (b,'b',[27,35,77,79],(-331,1550),np.arange(-300,1501,300))]:
        val=[];part=[]
        for num in subjects:
            name='yt%03d'%num;z=single(raw,tag=name)
            q=select(cells,tag=name);assert len(q)==7
            m=(241500000 if num in (2,16)else 218500000)if ax is a else 230000000
            vv=[int(t['native_Nm'])for t in q]
            v=[int(z['initial_L_Nm']),int(z['initial_H_Nm']),min(vv),max(vv),int(z['D4N4_Nm'])]
            val.append(dict(tag=name,ell=z['ell'],threshold_Nm=m,**dict(zip(('old_low','old_high','new_low','new_high','fine'),[(x-m)/1000 for x in v]))))
            part.extend(q)
        ref(ax,0,INK,lw=.85)
        x=np.arange(4)
        for offset,prefix,co,mk in [(-.233,'old',TEAL,'o'),(0.,'new',BLUE,'s')]:
            hits(ax,co,mk,x+offset,col(val,prefix+'_low'),col(val,prefix+'_high'))
        curve(ax,x+.233,col(val,'fine'),PLUM,'D',None,size=3.7,zorder=4)
        labels0(ax,val)
        axes(ax,'Path identifier','Peak minus boundary (kN m)',yt=steps,xr=(-.53,3.55),yr=lim)
        above(ax,[key('Original',TEAL,'o',open=True),key('Seven native',BLUE,'s',open=True),
                  sample('Finest',PLUM,'D')],handlelength=1.05,columnspacing=1.,x=.48)
        p.data(tag,val);p.data(tag+'_records',part)
    elements=[('time_Nm','Step',BLUE,'o'),('space_Nm','Mesh',TEAL,'s'),
              ('interaction_Nm','Mixed',PLUM,'D'),('sampling_change_Nm','Sampling',GOLD,'^')]
    for j,(ax,tag)in enumerate([(c,'c'),(d,'d')],1):
        part=select(delta,level=j,common_ms=50)
        assert len(part)==8
        ref(ax,0,INK,lw=.75,ls='-');labels0(ax,part)
        for l,(name,tt,co,mk)in enumerate(elements):
            x=np.arange(8)+(l-1.5)*.19;y=col(part,name)/1000
            ax.vlines(x,0,y,lw=1.24,color=co)
            curve(ax,x,y,co,mk,None,open=l%2==1,size=3.45,markeredgewidth=.8)
        yt,yr=(np.arange(-200,401,100),(-290,470))if j==1 else(np.arange(-40,121,40),(-61,139))
        axes(ax,'Path identifier','Peak contribution (kN m)',yt=yt,xr=(-.63,7.63),yr=yr)
        above(ax,[sample(tt,co,mk,l%2==1)for l,(_,tt,co,mk)in enumerate(elements)],handlelength=.68,handletextpad=.38,columnspacing=1.,x=.485)
        p.data(tag,part);p.data(tag+'_5ms',select(delta,level=j,common_ms=5))
    for ax,letter,name,origin,c0,lo,hi,levels,xt,yt,yr in [
      (e,'e','yt027',281.15,230000000,0,20,(2,3),[0,5,10,15,20,25],range(-120,41,40),(-154,46)),
      (f,'f','yt064',301.3,218500000,-40,0,(0,1,3),range(-50,1,10),range(-500,501,250),(-630,550))]:
        start=round(origin*800)
        ref(ax,0,INK,lw=.85)
        for t in range(lo,hi+1):
            if t%40==0:ref(ax,t*1.25,BORDER,True,':',.8)
        records=[];handles=[]
        for j in levels:
            g,title,co,mk,ls=SETS[j]
            rows=select(trace,tag=name,grid=g)
            pairs={}
            for r in rows:
                offset_tick=int(r['tick'])-start
                if lo<=offset_tick<=hi:
                    assert pairs.setdefault(offset_tick,r['signed_Nm'])==r['signed_Nm']
            ticks=sorted(pairs)
            xx=np.array(ticks)*1.25;yy=np.array([(abs(float(pairs[t]))-c0)/1000 for t in ticks])
            row=single(pk,tag=name,grid=g)
            assert int(row['native_tick'])-start in ticks
            assert yy.max()==(int(row['native_Nm'])-c0)/1000
            curve(ax,xx,yy,co,mk,ls,open=j!=3,size=3.1,lw=1.03,markevery=(0,4)if j==3 and letter=='f'else (0,2)if j==3 else (0,2)if j==2 else 1)
            handles.append(keylegend(title,co,mk,ls,j!=3))
            for t,yv in zip(ticks,yy):
                records.append(dict(path=name,support_m=row['ell'],reference_Nm=c0,origin_s=origin,
                  grid=g,tick=t+start,offset_ms=t*1.25,signed_Nm=pairs[t],relative_kNm=yv,on_50ms=int(t%40==0)))
        axes(ax,'Time from %.2f s (ms)'%origin,'Moment minus boundary (kN m)',xt=xt,yt=yt,xr=(lo*1.25-1.1,hi*1.25+1.1),yr=yr)
        above(ax,handles,x=.49,columnspacing=1.1)
        p.data(letter,records)
    p.data('a_reference',raw);p.data('b_sources',pk);p.data('d_pilot',check)
    endplate(p)
def keylegend(title,co,mk,ls,hollow):
    return key(title,co,mk,ls,open=hollow)

def model_key(limit=None):
    handles=[key(n,c,m,s,open=i==1)for i,(_,n,c,m,s)in enumerate(MTH)]
    if limit:handles.append(key(limit,INK,None,':',lw=1.))
    return handles
def panel76():
    p=Plate('S76',492)
    a,b,c,d,e,f=p.layout(3,2,pad=(41,23,12,30),gaps=(1,1.25))
    sweep=readboth(p,'sweep');changes=readboth(p,'critical');bud=readboth(p,'budgets')
    cols=[('design',a,c,e,'a','c','e'),('evaluation',b,d,f,'b','d','f')]
    for name,ax,gp,bd,i1,i2,i3 in cols:
        rows=select(sweep,phase=name);cross=select(changes,phase=name)
        top=[];bottom=[];threshold=[]
        ax.set_yscale('log')
        ref(ax,.025,INK,ls=':',lw=1.1)
        ref(gp,0,INK,ls=':',lw=1.1)
        for j,(m,caption,co,mk,ls)in enumerate(MTH):
            part=select(rows,method=m)
            for pane,end,v,xmax,store in [(ax,'tail','p',4.5,top),(gp,'gap','minimum_gap',11.5,bottom)]:
                pts=[q for q in part if int(q['radius_Nm'])<=round(xmax*1e6)]
                vals=col(pts,v)
                x=np.r_[col(pts,'radius_Nm')/1e6,xmax]
                y=np.r_[vals,vals[-1]]
                curve(pane,x,y,co,None,ls,drawstyle='steps-post',lw=1.15)
                first=int(single(cross,method=m,endpoint=end)['first_Nm'])
                cp=single(pts,radius_Nm=first)
                curve(pane,[first/1e6],[float(cp[v])],co,mk,None,j==1,lw=1.2,size=4.9,zorder=4)
                store.extend(dict(**q,threshold=int(int(q['radius_Nm'])==first),right_end_MNm=x[k+1])for k,q in enumerate(pts))
            for cat,sym in [('tail',mk),('gap','s')]:
                valid=select(bud,phase=name,endpoint=cat,method=m,attainable=1)
                r=[int(t['least_Nm'])/1e6 for t in valid]
                h=[int(t['cap'])for t in valid]
                assert r[-1]==int(single(cross,method=m,endpoint=cat)['first_Nm'])/1e6
                assert h[-1]==int(single(cross,method=m,endpoint=cat)['minimum_paths_at_first'])
                xx=np.arange(min(h),25)
                yy=[r[min(i,len(r)-1)]for i in range(len(xx))]
                for ii,(x,y)in enumerate(zip(xx,yy)):
                    threshold.append(dict(phase=name,method=m,criterion=cat,budget=x,minimum_MNm=y,
                                         changed=int(ii<len(r)),witness_paths=h[min(ii,len(h)-1)]))
                curve(bd,xx,yy,co,None,ls if cat=='tail' else ':',drawstyle='steps-post',lw=1.12)
                curve(bd,h,r,co,sym,None,cat=='gap',size=4.65)
        axes(ax,'Reference radius (MN m)','Largest paired tail',xt=np.arange(0,4.6,1),
             yt=[1e-6,1e-5,1e-4,.001,.01,.1,1.],xr=(-.06,4.5),yr=(.73e-6,1.62))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda q,k:'10'+str(int(round(math.log10(q)))).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))if q<.1 else '%g'%q))
        axes(gp,'Reference radius (MN m)','Smallest gap (paths)',xt=[0,2,4,6,8,10,11.5],
             yt=range(-24,25,8),xr=(-.15,11.6),yr=(-28,26))
        axes(bd,'Budget of changed paths','First radius (MN m)',xt=range(0,25,4),yt=range(7),xr=(0,24.5),yr=(0,6.12))
        above(ax,model_key('0.025'),x=.47,columnspacing=.91,handlelength=1.48)
        above(gp,model_key('Zero'),x=.47,columnspacing=.91,handlelength=1.48)
        above(bd,[key('Spectral',BLUE,'o'),key('Finite memory',RED,'^','--'),key('Count tie',INK,'s',':',open=True)],
              x=.458,columnspacing=.83,handlelength=1.27)
        p.data(i1,top);p.data(i2,bottom);p.data(i3,threshold)
        p.data(i1+'_critical',select(cross,endpoint='tail'));p.data(i2+'_critical',select(cross,endpoint='gap'))
        p.data(i3+'_budgets',select(bud,phase=name))
    endplate(p)

def panel77():
    p=Plate('S77',499)
    w=(W-2)/2
    a,b,c,d,e,f=[p.at(chr(97+i),w*(i%2)+2*(i%2),167*(i//2),w,165,
                pad=(42,23,12,30)if i<4 else (62,23,12,30),grid=None if i<2 else 'y'if i<4 else 'x')for i in range(6)]
    front=supply(p,'stability/evaluation_front.csv')
    surface=supply(p,'stability/evaluation_surface.csv')
    critical=supply(p,'stability/evaluation_critical.csv')
    witnesses=supply(p,'stability/evaluation_witnesses.csv')
    cells=supply(p,'stability/evaluation_cells.csv')
    solver=supply(p,'stability/evaluation_integer.csv')
    colors=['#DEEFF6','#90C6D7','#337DA1','#ECB963','#B53D0F']
    labels=['≤0.1%','≤1%','≤2.5%','≤10%','>10%']
    edges=[Fraction(1,1000),Fraction(1,100),Fraction(1,40),Fraction(1,10)]
    for j,(m,tt,co,mk,ls) in enumerate(MTH):
        xax,pax,tax=((a,c,e),(b,d,f))[j]
        cr=single(critical,method=m,endpoint='tail')
        threshold=int(cr['first_Nm'])
        k=int(cr['minimum_paths_at_first'])
        rows=select(surface,method=m)
        by_level=defaultdict(dict)
        for z in rows:by_level[int(z['radius_Nm'])][int(z['budget'])]=z
        bound=4500000
        cuts=sorted(r for r in by_level if r<bound)+[bound]
        data=[]
        for budget in range(11):
            blocks=[]
            for l,h in zip(cuts,cuts[1:]):
                z=by_level[l][min(budget,max(by_level[l]))]
                q=Fraction(int(z['p_num']),int(z['p_den']))
                bucket=sum(q>lim for lim in edges)
                if not blocks or blocks[-1][0]!=bucket:blocks.append([bucket,l,h])
                else:blocks[-1][2]=h
                data.append(dict(method=m,left_Nm=l,right_Nm=h,budget=budget,eligible=z['eligible'],probability=str(q),
                                 paired_percent=float(q*100),color_group=bucket,spent=z['tail_spent']))
            for h,lo,hi in blocks:
                xax.add_patch(Rectangle((lo/1e6,budget-.46),(hi-lo)/1e6,.92,facecolor=colors[h],edgecolor='none',lw=0))
        axes(xax,'Reference radius (MN m)','Path budget',xt=np.arange(0,4.1,1),yt=np.arange(0,11,2),
             xr=(0,4.5),yr=(-.5,10.5),grid=None)
        above(xax,[swatch(t,color)for t,color in zip(labels,colors)],x=.475,columnspacing=.76,handlelength=.82,handletextpad=.36)


        records=[]
        for prev,pos in enumerate(['below','at']):
            block=select(front,method=m,endpoint='tail',cap=k,position=pos)
            pct=[float(Fraction(t['tail'])*100)for t in block]
            val=GREY if not prev else co
            x=col(block,'b')+(.095 if prev else -.095)
            pax.vlines(x,0,pct,color=val,lw=.94)
            curve(pax,x,pct,val,mk if prev else 's',None,not prev,size=4.15,zorder=3)
            records.extend(dict(**t,paired_percent=y)for t,y in zip(block,pct))
        ref(pax,2.5,INK,ls=':',lw=1)
        axes(pax,'Paths failed by waveform rule alone','Paired tail (%)',range(9),np.arange(0,3.6,.5),(-.5,8.48),(-.14,3.59))
        above(pax,[sample('Previous',GREY,'s',True),sample('At crossing',co,mk),key('2.5%',INK,None,':')],
              x=.46,columnspacing=.95,handlelength=1.12)
        chosen=select(witnesses,method=m,endpoint='tail_'+str(k))
        able=sorted([t for t in chosen if t['added_Nm']],key=lambda q:int(q['distance_Nm']))
        assert len(able)==k and max(int(t['distance_Nm'])for t in able)==threshold
        labels2=[];data2=[]
        for index,t in enumerate(able):
            s=single(cells,method=m,tag=t['tag'],support_m=t['support_m'])
            l,h=[(int(s[q])-230000000)/1e6 for q in ['L_Nm','H_Nm']]
            assert t['added_Nm']=='230000000' and (l>0 or h<0)
            off=h if h<0 else l
            assert abs(off)*1e6-1e-6<=int(t['distance_Nm'])<=abs(off)*1e6+1e-6
            joint=int(t['g0'])
            tone,sign=(TEAL,'s')if joint else(co,mk)
            tax.hlines(index,0,off,color=tone,lw=.92,linestyle='--')
            tax.hlines(index,l,h,color=tone,lw=2.35)
            curve(tax,[off],[index],tone,sign,None,bool(joint),size=4.5)
            labels2.append(t['tag'][2:]+'   '+('%g'%float(t['support_m'])))
            data2.append(dict(**t,interval_low_Nm=s['L_Nm'],interval_high_Nm=s['H_Nm'],nearest_MNm=off,final_shared=joint))
        tax.set_yticks(np.arange(k),labels2)
        ref(tax,0,INK,True,'-',.7)
        axes(tax,'Peak minus 230 MN m (MN m)','Path and length (m)',
             xt=[-1.,-.5,0,.5,1] if j==0 else [-2,-1.5,-1,-.5,0],
             xr=(-1.22,1.08)if not j else(-2.34,.16),yr=(k-.46,-.59),grid='x')
        above(tax,[key(tt+' only',co,mk),key('Shared',TEAL,'s',open=True)],x=.42,columnspacing=1.,handlelength=1.18)
        s1,s2,s3=('a','c','e')if not j else('b','d','f')
        p.data(s1,data);p.data(s2,records);p.data(s3,data2);p.data(s3+'_rule',chosen)
        p.data(s1+'_radii',select(critical,method=m));p.data(s2+'_integer',select(solver,method=m))
    endplate(p)


def bounded(ax,n=5,axis='y',integer=False):
    cur=ax.xaxis if axis=='x'else ax.yaxis
    lo,hi=sorted(cur.get_view_interval())
    ticks=MaxNLocator(n,integer=integer,min_n_ticks=3).tick_values(lo,hi)
    cur.set_ticks([float(u)for u in ticks if lo<=u<=hi])


GRID_PAIR=(SETS[1],SETS[3])
LENGTHS=[7.5,10.,22.5,30.]

def fields(t,keys):
    return [{k:v[k] for k in keys.split()}for v in t]

def panel78(phase='uniform'):
    p=Plate('S78',499)
    a,b,c,d,e,f=p.layout(3,2,pad=(41,22,12,31),gaps=(1.,2.))
    data=supply(p,'comparison/'+phase+'_differences.csv')
    x=col(data,'delta12_50_Nm')/1e6
    y=col(data,'delta24_50_Nm')/1e6
    xr=max(abs(x).max(),.001)*1.065
    yr=max(abs(y).max(),.001)*1.11
    u=min(xr,yr)
    for sign in [1,-1]:
        curve(a,[-u,u],[-sign*u,sign*u],GREY,None,'--',lw=.72)
    ha=[]
    for flag,lab,co,m in [(1,'Smaller',BLUE,'o'),(0,'Other',GOLD,'^')]:
        ok=col(data,'contracts')==flag
        curve(a,x[ok],y[ok],co,m,None,flag==1,size=2.8,markeredgewidth=.66)
        ha.append(sample(lab,co,m,flag==1))
    axes(a,'First change (MN m)','Second change (MN m)',xr=(-xr,xr),yr=(-yr,yr))
    bounded(a,5,'x');bounded(a,5)
    above(a,ha+[key('Equal size',GREY,None,'--')],columnspacing=1.)
    p.data('a',fields(data,'tag ell delta12_50_Nm delta24_50_Nm contracts equal_abs'))
    qout=[]
    hb=[]
    for j,(lab,name,co,m)in enumerate([('First','delta12_50_Nm',TEAL,'o'),('Second','delta24_50_Nm',PLUM,'D')]):
        for i,length in enumerate(LENGTHS):
            part=select(data,ell=length)
            vals=np.quantile(abs(col(part,name))/1e6,[0,.1,.5,.9,1])
            x0=i+(j-.5)*.33
            b.vlines(x0,vals[0],vals[4],color=co,lw=.85)
            b.hlines([vals[0],vals[4]],x0-.062,x0+.062,color=co,lw=.9)
            b.vlines(x0,vals[1],vals[3],color=co,lw=3.3)
            curve(b,[x0],[vals[2]],co,m,None,True,size=4.5)
            qout.append(dict(length=length,key=name,n=len(part),**dict(zip(['min','q10','median','q90','max'],vals))))
        hb.append(key(lab,co,m,'-',open=True))
    axes(b,'Flexibility length (m)','Absolute change (MN m)',np.arange(4),None,(-.48,3.48),(-.022*xr,1.03*max(t['max']for t in qout)))
    b.set_xticks(range(4),[f'{v:g}'for v in LENGTHS]);bounded(b,5)
    above(b,hb)
    p.data('b',qout);p.data('b_changes',fields(data,'tag ell delta12_50_Nm delta24_50_Nm'))
    u=col(data,'delta24_50_Nm')/1e6
    v=(col(data,'gain4_50_Nm')-col(data,'gain2_50_Nm'))/1e6
    w=col(data,'delta24_native_Nm')/1e6
    assert np.allclose(u+v,w,rtol=0,atol=1e-14)
    c.grid(False,axis='y')

    changes=[t for t,flag in zip(data,u*w<0) if flag]
    if phase=='uniform':assert 0<len(changes)<=12 and len(data)==320, 'Reflow the individual rows for the available space'
    ynames=[t['tag'][2:]+' / '+f"{float(t['ell']):g}" for t in changes]
    xx=col(changes,'delta24_50_Nm')/1000;yy=col(changes,'delta24_native_Nm')/1000
    ids=np.arange(len(changes))[::-1]
    ref(c,0,INK,True,ls=':',lw=.78)
    c.hlines(ids,np.minimum(xx,yy),np.maximum(xx,yy),lw=.85,color=BORDER,zorder=1.5)
    curve(c,xx,ids,GREY,'s',None,True,size=3.65)
    curve(c,yy,ids,PLUM,'D',None,False,size=3.86)
    assert min(xx.min(),yy.min())>-15 and max(xx.max(),yy.max())<31, 'Adjust signed interval to cover all rows'
    axes(c,'Second change (kN m)',None,[-10,0,10,20,30],np.arange(len(ids)),(-15,31),(-.65,len(ids)-.35),'x')
    c.set_yticks(np.arange(len(ids)),ynames[::-1])
    c.tick_params(axis='y',length=0,pad=2)
    above(c,[sample('50 ms',GREY,'s',True),sample('Native',PLUM,'D',False)])
    p.data('c',fields(changes,'tag ell delta24_50_Nm gain4_50_Nm gain2_50_Nm delta24_native_Nm'))
    p.data('c_all',fields(data,'tag ell delta24_50_Nm gain4_50_Nm gain2_50_Nm delta24_native_Nm'))
    hd=[];ds=[]
    for j,(name,lab,co,m,ls)in enumerate([
            ('shift24_50_ticks','50 ms',GREY,'s',':'),('shift24_2p5_ticks','2.5 ms',TEAL,'o','--'),
            ('shift24_native_ticks','Native',PLUM,'D','-')]):
        q=abs(col(data,name))*1.25
        thresholds=[0,1.25,2.5,5,10,50,1000]
        vals=[sum(q>t)for t in thresholds]
        curve(d,np.arange(7)+(j-1)*.084,vals,co,m,ls,j!=2,size=3.7)
        ds.extend(dict(source=name,threshold_ms=t,count=n)for t,n in zip(thresholds,vals))
        hd.append(key(lab,co,m,ls,open=j!=2))
    axes(d,'Time threshold (ms)','Shifts above threshold',np.arange(7),None,(-.33,6.33),(-.056*len(data),max(r['count'] for r in ds)*1.075+1))
    d.set_xticks(np.arange(7),['0','1.25','2.5','5','10','50','1000'])
    bounded(d,5,integer=True)
    above(d,hd)
    p.data('d',ds);p.data('d_times',fields(data,'tag ell refined_tick native_tick fine50_tick fine2p5_tick fine_tick shift24_50_ticks shift24_2p5_ticks shift24_native_ticks'))
    he=[];ed=[]
    e.set_yscale('log')
    for j,(k,t,co,m,ls)in enumerate([
         ('gain2_50_Nm','2.5 / 50',TEAL,'o','-.'),('gain4_50_Nm','1.25 / 50',PLUM,'D','-'),
         ('gain4_2p5_Nm','1.25 / 2.5',GOLD,'^','--')]):
        vals=col(data,k)/1e3
        tvals=np.unique(np.r_[.01,vals[vals>0]])
        greater=np.array([np.sum(vals>=q)for q in tvals])
        curve(e,tvals,greater,co,m,ls,j!=1,size=3.15,lw=.95,markevery=max(1,len(tvals)//8),drawstyle='steps-pre')
        he.append(key(t,co,m,ls,open=j!=1,ms=3.4))
        ed.extend(dict(key=k,loss_kNm=v,at_least=n)for v,n in zip(tvals,greater))
    e.set_xscale('log')
    axes(e,'Sampling loss (kN m)','Requests at or above loss',xr=(.0075,1.22*max(r['loss_kNm']for r in ed)),yr=(.72,1.48*len(data)))
    e.set_xticks([v for v in [.01,.1,1,10,100,1000]if v<=e.get_xlim()[1]])
    e.set_xticklabels([f'{v:g}'for v in e.get_xticks()])
    e.set_yticks([v for v in [1,3,10,30,100,300]if v<=e.get_ylim()[1]])
    e.set_yticklabels([str(int(v))for v in e.get_yticks()])
    e.minorticks_off();above(e,he,columnspacing=.84,handlelength=1.35)
    p.data('e',ed);p.data('e_readings',fields(data,'tag ell gain2_50_Nm gain4_50_Nm gain4_2p5_Nm'))
    x=(col(data,'initial_H_Nm')-col(data,'initial_L_Nm'))/2e6
    y=(2*col(data,'fine_Nm')-col(data,'initial_L_Nm')-col(data,'initial_H_Nm'))/2e6
    xmax=x.max()*1.045
    ymax=max(xmax,abs(y).max()*1.08)
    f.fill_between([0,xmax],[0,-xmax],[0,xmax],color=LIGHT,zorder=.21)
    for sign in [1,-1]:curve(f,[0,xmax],[0,sign*xmax],GREY,None,':',lw=.7)
    hf=[]
    for val,t,co,m in [('inside','Inside',GREY,'s'),('below','Below',TEAL,'v'),('above','Above',RED,'^')]:
        ok=np.array([r['fine_side']==val for r in data])
        curve(f,x[ok],y[ok],co,m,None,val=='inside',size=2.95,markeredgewidth=.68)
        hf.append(sample(t,co,m,val=='inside'))
    axes(f,'Original half range (MN m)','Fine peak from midpoint (MN m)',xr=(-.025*xmax,xmax),yr=(-ymax,ymax))
    bounded(f,5);bounded(f,5,'x');above(f,hf)
    p.data('f',fields(data,'tag ell initial_L_Nm initial_H_Nm fine_Nm fine_side four_Nm six_Nm'))
    endplate(p)


def panel79():
    p=Plate('S79',502)
    a,b,c,d,e,f=p.layout(3,2,pad=(42,22,12,31),gaps=(1.,2.))
    diff=supply(p,'comparison/uniform_differences.csv')
    summary=supply(p,'comparison/uniform_summary.csv')
    moves=supply(p,'comparison/uniform_changes.csv')
    bounds=supply(p,'comparison/uniform_bounds.csv')

    rows=[];ranges=[]
    for t in diff:
        l=int(t['initial_L_Nm']);u=int(t['initial_H_Nm'])
        v=[int(t[k+'_Nm'])for k in ['fine50','fine2p5','fine']]
        dist=lambda b:min(abs(b-l),abs(b-u),*(abs(a-b)for a in v))

        edge=min([218500000,230000000,241500000],key=dist)
        mark=int(t['six']!=t['original'])
        rows.append(dict(tag=t['tag'],ell=t['ell'],original=t['original'],six=t['six'],changed=mark,edge=edge,
                       before_lo=(l-edge)/1e3,before_hi=(u-edge)/1e3,
                       added_lo=(min(v)-edge)/1e3,added_hi=(max(v)-edge)/1e3,nearest=dist(edge)))
        ranges.append(dict(tag=t['tag'],ell=t['ell'],four_Nm=int(t['four_Nm']),six_Nm=int(t['six_Nm'])))
    rows.sort(key=lambda r:(-r['changed'],r['nearest'],r['tag'],float(r['ell'])))
    assert sum(t['changed']for t in rows)<=10
    near=rows[:max(7,sum(q['changed']for q in rows))]
    pos=np.arange(len(near))
    ref(a,0,INK,ls=':',lw=.8)
    for of,pre,co,m in [(-.16,'before',TEAL,'o'),(.16,'added',PLUM,'D')]:
        hits(a,co,m,pos+of,col(near,pre+'_lo'),col(near,pre+'_hi'))
    axes(a,'Path and flexibility length (m)','Peak from boundary (kN m)',pos,None,(-.46,len(near)-.54))
    a.set_xticks(pos,[r['tag'][2:]+'\n'+f"{float(r['ell']):g}"for r in near])
    a.xaxis.labelpad=.8
    bounded(a,5)
    above(a,[key('Original',TEAL,'o','-',open=True),key('Added',PLUM,'D','-',open=True),key('Boundary',INK,None,':')],columnspacing=.9,handlelength=1.25)
    p.data('a',near);p.data('a_all',rows)
    p.data('a_input',fields(diff,'tag ell initial_L_Nm initial_H_Nm fine50_Nm fine2p5_Nm fine_Nm original four six'))
    hb=[];rank=[]
    for j,(nm,t,co,m,ls)in enumerate([('four_Nm','One added',TEAL,'o','--'),('six_Nm','Three added',PLUM,'D','-')]):
        u=np.sort(col(ranges,nm))[::-1]/1e6
        q=np.arange(1,len(u)+1)
        curve(b,q,u,co,m,ls,j==0,size=3.65,markevery=([0,2,4,8,15,30,59,118,235] if not j else [1,3,5,11,22,43,86,172,311]))
        hb.append(key(t,co,m,ls,open=j==0))
        rank.extend(dict(reading=nm,rank=i,distance_MNm=v)for i,v in zip(q,u))
    b.set_xscale('log');b.minorticks_off()
    axes(b,'Rank by decreasing distance','Distance outside range (MN m)',
         [1,3,10,30,100,320],None,(.87,374))
    b.set_xticks([1,3,10,30,100,320],['1','3','10','30','100','320'])
    bounded(b,5);above(b,hb)
    p.data('b',rank);p.data('b_extrema',ranges)
    variants=['standard','refined','native','fine50','fine2p5','fine','joint','four','six']
    labels=['1C','2C','2N','4C','4M','4N','J3','J4','J6']
    i0=np.arange(9)
    cc=select(moves,method='spectrum')
    items=[single(cc,reference=z)for z in variants]
    assert all(int(single(moves,method='finite',reference=k)['changed'])==int(items[j]['changed'])for j,k in enumerate(variants))
    ht=[]
    for j,(key0,lab,co,m) in enumerate([('changed','Action set',GREY,'s'),('lost','New breach',RED,'^'),('recovered','Removed',TEAL,'v')]):
        if j==0:values=col(items,key0)
        else:values=np.array([sum(int(v[key0])for v in select(moves,reference=r))for r in variants])
        u=i0+(j-1)*.227
        c.vlines(u,0,values,lw=1.02,color=co)
        curve(c,u,values,co,m,None,j!=1,size=3.55)
        ht.append(sample(lab,co,m,j!=1))
    axes(c,'Peak reference','Changed decisions or sets',i0,None,(-.54,8.56))
    c.set_xticks(i0,labels);bounded(c,5,integer=True);above(c,ht,columnspacing=.86,handlelength=1.29)
    p.data('c',moves)
    hd=[]
    for i,(name,tag,co,m,ls) in enumerate([('ordered','Ordered',GREY,'s',':'),*MTH]):
        seq=[single(summary,method='spectrum'if not i else name,reference=r) for r in variants]
        vals=col(seq,'g_min'if not i else 'f_bad')
        u=i0+(i-1)*.12
        curve(d,u,vals,co,m,None,i==1,size=3.88)
        hd.append(sample(tag,co,m,i==1))
    d.axvspan(5.57,8.55,color=LIGHT,zorder=.05)
    axes(d,'Peak reference','Failed paths',i0,None,(-.54,8.56),(0.,max(col(summary,'g_min'))+1.7))
    d.set_xticks(i0,labels);bounded(d,5,integer=True);above(d,hd,columnspacing=1.)
    p.data('d',summary)
    xpos=np.arange(4)
    per=[single(bounds,method=meth,reference=z)for meth,*_ in MTH for z in ['four','six']]
    for ax,keys,yname in [(e,['p_observed','p_bound_k','p_bound_all'],'Largest paired tail'),(f,['gap_observed','gap_bound_k','gap_bound_all'],'Smallest gap (paths)')]:
        hd=[]
        for j,(t,co,m) in enumerate([('Observed',INK,'s'),('Count cap',TEAL,'o'),('Free',GOLD,'^')]):
            vals=np.array([float(Fraction(str(r[keys[j]])))if r[keys[j]]else np.nan for r in per])
            curve(ax,xpos+(j-1)*.208,vals,co,m,None,j==1,size=4.65)
            hd.append(sample(t,co,m,j==1))
        ax.axvspan(1.5,3.55,color=LIGHT,zorder=.05)
        axes(ax,'Method and joint reference',yname,xpos,None,(-.52,3.55))
        ax.set_xticks(xpos,['S J4','S J6','F J4','F J6'])
        above(ax,hd,columnspacing=.92,handlelength=1.3)
    ref(e,.025,RED,ls='--',lw=.8)
    e.set_yscale('log');e.set_ylim(.00002,.12)
    e.set_yticks([.0001,.001,.01,.025,.1],['10⁻⁴','10⁻³','10⁻²','0.025','0.1']);e.minorticks_off()
    bounded(f,5,integer=True)
    p.data('e',per);p.data('f',per)
    endplate(p)


def gridmarks(seq):
    return [(grid,dt,co,m,ls)for grid,dt,co,m,ls in GRID_PAIR if any(t['grid']==grid for t in seq)]

def tick10(ax,axis):
    obj=ax.xaxis if axis=='x'else ax.yaxis
    l,h=sorted(obj.get_view_interval())
    vals=[10.**k for k in range(-5,6)if l<=10.**k<=h]
    if len(vals)<3:vals=[a*10.**k for k in range(-5,6)for a in (1,2,5)if l<=a*10.**k<=h]
    obj.set_ticks(vals)
    obj.set_ticklabels([f'{x:g}'for x in vals])

def panel80(phase='uniform'):
    p=Plate('S80',505)
    a,b,c,d,e,f=p.layout(3,2,pad=(46,22,11,31),gaps=(1.,2.))
    source=supply(p,'cadence/'+phase+'_cells.csv')
    phases=supply(p,'cadence/'+phase+'_slots.csv')
    paired=[]
    for grid,_,co,m,ls in GRID_PAIR:
        gr=select(source,grid=grid)
        keys=[r for r in gr if int(r['variable'])]
        assert keys
        paired.append((gr,keys))
    xp=[0,10,20,30,40,50]
    for j,(grid,_,co,m,ls)in enumerate(GRID_PAIR):
        im,trace,xy=[(a,c,e),(b,d,f)][j]
        tg,tm,tx=[('a','c','e'),('b','d','f')][j]
        gr,keys=paired[j]
        keys.sort(key=lambda r:(float(r['recovery_count']),r['tag'],float(r['ell'])))
        dt=float(gr[0]['step_ticks'])*1.25

        n=len(keys)
        assert n<=13,'Split the mask if more than 13 cases need individual labels'
        phase0=select(phases,grid=grid)
        tiles=[];names=[]
        im.grid(False)
        for h,r in enumerate(keys):
            u=select(phase0,tag=r['tag'],ell=r['ell'])
            y0=n-1-h
            names.append(r['tag'][2:]+' / '+f"{float(r['ell']):g}")
            for v in u:
                x=1.25*int(v['offset_ticks'])
                ok=int(v['recovers'])
                im.barh(y0,dt,left=x,height=.70,color=co if ok else LIGHT,edgecolor=WHITE,linewidth=.29)
                if not ok:
                    im.plot(x+dt*.54,y0,marker='.',color=GREY,ms=1.35,linestyle='none')
                tiles.append(v)
        axes(im,'Phase in 50 ms period (ms)',None,xp,np.arange(n),(0,50),(-.55,n-.45),None)
        im.set_yticks(np.arange(n),names[::-1])
        im.tick_params(axis='y',length=0)
        above(im,[swatch(f'Match at {dt:g} ms',co),swatch('Changed',LIGHT,BORDER)])
        p.data(tg,tiles)
        p.data(tg+'_masks',keys)
        ref(trace,0,INK,ls=':',lw=.8)
        ht=[];out=[]
        for tag,bound,c0,mm,sty in [('yt022',218500000,TEAL,'v','--'),
                                    ('yt027',230000000,PLUM,'D','-'),('yt016',241500000,RED,'^','-.')]:
            v=sorted(select(phase0,tag=tag,ell={'yt016':10,'yt022':22.5,'yt027':30}[tag]),key=lambda r:int(r['offset_ticks']))
            assert len(v)==int(gr[0]['period_slots'])
            xx=col(v,'offset_ticks')*1.25;yy=(col(v,'peak_Nm')-bound)/1000
            curve(trace,xx,yy,c0,mm,sty,tag!='yt027',lw=1.,size=3.0,markevery=1+j)
            ht.append(key(tag[2:],c0,mm,sty,open=tag!='yt027'))
            out.extend(dict(**r,bound_Nm=bound)for r in v)
        axes(trace,'Phase in 50 ms period (ms)','Peak from boundary (kN m)',xp,None,(-.9,50),(-465,157))
        trace.set_yticks([-400,-300,-200,-100,0,100]);above(trace,ht)
        p.data(tm,out)

        group=[];hp=[]
        for r in gr:
            if r['criterion']=='all':continue
            group.append(dict(**r,margin_Nm=int(r['native_Nm'])-int(r['boundary_Nm'])))
        assert min(int(t[k])for t in group for k in ('margin_Nm','max_loss_Nm'))>0
        xx=col(group,'margin_Nm')/1.e6;yy=col(group,'max_loss_Nm')/1.e6
        margins=[(int(r['native_Nm'])-int(r['boundary_Nm']))/1e6 for r in source if r['criterion']!='all']
        maxima=[int(r['max_loss_Nm'])/1.e6 for r in source if r['criterion']!='all']
        lower=.66*min(margins+maxima)
        upper=1.24*max(margins+maxima)
        yend=1.4*max(maxima)
        xy.set_xscale('log');xy.set_yscale('log')
        for val,term,c0,mk in [(0,'All match',co,m),(1,'Changed',GOLD,'X')]:
            test=(col(group,'variable')==val)&(col(group,'native_tick')!=312000)
            curve(xy,xx[test],yy[test],c0,mk,None,not val,size=3.3 if val else 2.98,markeredgewidth=.74)
            hp.append(sample(term,c0,mk,not val))
        end=col(group,'native_tick')==312000
        if np.any(end):
            assert not col(group,'variable')[end].any()
            curve(xy,xx[end],yy[end],INK,'^',None,True,size=3.9)
            hp.append(sample('End',INK,'^',True))
        curve(xy,[lower,yend],[lower,yend],GREY,None,':',lw=.83,zorder=1.65)
        axes(xy,'Downward margin (MN m)','Largest sampling loss (MN m)',
             xr=(lower,upper),yr=(lower,yend))
        tick10(xy,'x');tick10(xy,'y');xy.minorticks_off()
        above(xy,hp+[key('Equal',GREY,None,':')],columnspacing=.71,handlelength=1.13)
        p.data(tx,group);p.data(tx+'_complete',gr)
    endplate(p)


def panel81(phase='uniform'):
    p=Plate('S81',493)
    a,b,c,d,e,f=p.layout(3,2,pad=(44,22,10,31),gaps=(1.,2.))
    budget=supply(p,'cadence/'+phase+'_budgets.csv')
    equal=supply(p,'cadence/'+phase+'_equal.csv')
    coarse=supply(p,'cadence/'+phase+'_coarse.csv')
    scores=supply(p,'cadence/'+phase+'_scores.csv')
    lo=col(scores,'sample_gap').min();hi=col(scores,'sample_gap').max()
    maxloss=max(1,col(equal,'max_changes').max())
    for index,(grid,_,co,m,ls)in enumerate(GRID_PAIR):
        clock,track,test=[(a,c,e),(b,d,f)][index];ac,at,au=[('a','c','e'),('b','d','f')][index]
        dt=2.5/(index+1)
        plans=select(budget,grid=grid)
        witness=[]
        for i,(j,t)in enumerate(zip(['free','keep','any'],['Free','Keep 0','Any'])):
            row=single(plans,mode=j)
            points=[float(h)*dt for h in row['offsets'].split('|')]
            assert len(points)==int(row['count'])
            y=2-i
            clock.hlines(y,0,50,lw=.72,color=BORDER)
            for v in points:
                clock.vlines(v,y-.21,y+.21,lw=1.15,color=co)
                curve(clock,[v],[y],co,m,None,index==0,size=4.45)
                witness.append(dict(grid=grid,condition=j,offset_ms=v,minimum=len(points)))
            label(clock,54,y,str(len(points)),co,b=True,ha='center')
        axes(clock,'Phase in 50 ms period (ms)',None,[0,10,20,30,40,50],[0,1,2],(-1.35,56.5),(-.57,2.57),'x')
        clock.grid(False,axis='y')
        clock.set_yticks([0,1,2],['Any','Keep 0','Free'])
        clock.axvspan(51.5,56.5,color=LIGHT,zorder=.1)
        above(clock,[sample(f'Phase at {dt:g} ms',co,m,index==0),swatch('Minimum count',LIGHT,BORDER)])
        p.data(ac,witness);p.data(ac+'_optimization',plans)
        trials=select(coarse,grid=grid)
        choices=sorted(select(equal,grid=grid),key=lambda r:float(r['interval_ms']))
        xr=np.arange(len(choices))
        top=col(choices,'max_changes');base=col(choices,'min_changes')
        track.vlines(xr,base,top,lw=1.24,color=co,zorder=2)
        track.hlines(base,xr-.13,xr+.13,lw=1.24,color=co,zorder=2)
        track.hlines(top,xr-.13,xr+.13,lw=1.24,color=co,zorder=2)
        med=[]
        for j,r in enumerate(choices):
            part=select(trials,interval_ticks=r['interval_ticks'])
            med.append(np.mean(col(part,'changes')))
        curve(track,xr-.095,col(choices,'zero_changes'),GREY,'s',None,True,size=3.95)
        curve(track,xr+.095,med,co,m,None,index==0,size=4.12)
        axes(track,'Output interval (ms)','Changed requests',xr,None,(-.4,len(xr)-.6),(-.12*maxloss,1.14*maxloss))
        track.set_xticks(xr,[f"{float(r['interval_ms']):g}"for r in choices])
        bounded(track,5,integer=True)
        above(track,[key('Range',co,None,'-'),sample('Phase 0',GREY,'s',True),sample('Mean',co,m,index==0)])
        p.data(at,choices);p.data(at+'_counts',trials)
        p.data(at+'_mean',[dict(interval_ms=r['interval_ms'],average=v)for r,v in zip(choices,med)])
        ht=[];summary=select(scores,grid=grid)
        for j,(method,t,cv,mk,sty) in enumerate(MTH):
            q0=select(summary,method=method)
            item=sorted(select(q0,view='offset'),key=lambda r:int(r['offset']))
            u=col(item,'offset_ticks')*1.25
            v=col(item,'sample_gap')
            curve(test,u,v,cv,mk,sty,j==0,size=3.1,lw=.98,markevery=index+1)
            z=[float(single(q0,view=view)['sample_gap'])for view in ['native','all']]
            curve(test,np.array([55.,62.])+(j-.5)*1.58,z,cv,mk,None,j==0,size=4.35)
            ht.append(key(t,cv,mk,sty,open=j==0))
        test.axvspan(51,66,color=LIGHT,zorder=.1)
        axes(test,'Output phase (ms) and joint tests','Ordered minus forecast (paths)',
             xr=(-1.5,66),yr=(lo-.59,hi+.59))
        test.set_xticks([0,10,20,30,40,55,62],['0','10','20','30','40','N','A'])
        bounded(test,6,integer=True);above(test,ht)
        p.data(au,summary)
    endplate(p)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description='Quantitative panels for numerical refinement and paired decision stability.\nRecompute the tables with run.py for an independent local replay.\n')
    ap.add_argument('--tables',type=Path,default=BASE)
    ap.add_argument('--only',nargs='*',type=int)
    cmd=ap.parse_args();BASE=cmd.tables
    available=sorted(int(k[5:])for k in globals()if k.startswith('panel')and k[5:].isdigit())
    for num in cmd.only or available:globals()['panel'+str(num)]()

