from group import *


def allocation_check(source, strata, lengths, cells, complete):

    from collections import Counter, defaultdict
    lengths = {float(e) for e in lengths}
    cells = set(cells)
    frames, present = {}, defaultdict(set)
    sampling, available = Counter(), Counter()
    for r in source:
        tag, e = r['tag'], float(r['ell'])
        env = int(r['U']), int(r['H'])
        assert e in lengths and env in cells
        assert frames.setdefault(tag, env) == env and e not in present[tag]
        present[tag].add(e)
        k = (*env, e)
        available[k] += 1
        sampling[k] += int(r['batch'] == 'first')
    if complete:
        assert len(frames) == 128 and all(s == lengths for s in present.values())
    assert sum(sampling.values()) == 128
    checked = set()
    for r in strata:
        k = int(r['u']), int(r['h']), float(r['ell'])
        assert k in available and k not in checked
        checked.add(k)
        assert available[k] == int(r['population']) and sampling[k] == int(r['budget'])
    assert checked == set(available) == {(*pair, e) for pair in cells for e in lengths}
    return available, sampling


def graph():

    w = Work('S144', 524)
    a,b,c,d,e,f = w.layout(3,2,pad=(43,24,11,32))
    term = 'census/allocation_trial/' if PROOF else 'census/screening/'
    subset = 'census/rehearsal/' if PROOF else 'census/result/'
    note0 = w.obj(term+'design')
    n = note0['requests']
    assert n == (136 if PROOF else 512)
    get = lambda k: select(w.csv(term+k),clock='joint')
    margins = get('margins')
    source = select(w.csv(subset+'cases'),clock='joint')
    grid = select(w.csv(subset+'distance'),clock='joint')
    controls, trials = get('controls'), get('distribution')
    strata = select(get('strata'),policy='allocated',comparator='matched')
    assert len(margins)==len(source)==n and len(strata)==16
    ids = lambda row:(row['tag'],float(row['ell']))
    assert list(map(ids,margins))==list(map(ids,source))
    for m, s in zip(margins, source):
        assert int(s['excursion_Nm'])==max(int(m['up_Nm']),int(m['down_Nm']))
        assert m['lost']==s['removed']

    survival=[]
    handles=[]
    for i,(length,(co,mk,ls)) in enumerate(zip(LENGTHS,SUP)):
        rr=select(source,ell=length)
        raw=col(rr,'excursion_Nm',int)
        assert PROOF or len(raw)==128
        vals=np.unique(np.r_[0,raw])
        count=np.array([(raw>=v).sum() for v in vals])
        pct=100*count/len(raw)
        x=vals/1e6
        a.step(x,pct,color=co,ls=ls,where='pre',lw=1.03,zorder=2+i*.1)
        k=np.unique(np.rint(np.linspace(len(x)*.16,len(x)-1,6)).astype(int))
        dots(a,x[k],pct[k],co,mk,i%2==0,3.45,mew=.79,zorder=3+i*.1)
        for q,v,n0,t in zip(range(len(x)),vals,count,pct):
            survival.append(dict(ell_m=length,requests=len(rr),excursion_Nm=v,at_least=n0,
                                 percent=t,marked=int(q in k)))
        handles.append(key('%g m'%length,co,mk,ls,open=i%2==0,ms=3.45))
    a.set_yscale('log')
    standard(a,yt=[1,2,5,10,20,50,100])
    axes(a,'Outward excursion (MN m)','At or above (%)',
         xr=(-.07,max(col(source,'excursion_Nm'))*1.045e-6),yr=(.62,125))
    nice(a,5,'x');fix_ticks(a,'x')
    above(a,handles,columnspacing=.72,handlelength=1.34,handletextpad=.32)
    w.data('a',survival)
    w.data('a_cases',source)

    at=[]
    for v in margins:
        if v['radial']=='0':continue
        excess=max(int(v['up_Nm']),int(v['down_Nm']))-int(v['distance_Nm'])
        assert excess>=0 and int(v['excess_Nm'])<=excess
        assert (int(v['excess_Nm'])>=0)==bool(int(v['changed']))
        at.append(dict(**v,nearest_excess_Nm=excess))
    joint=single(get('directions'),batch='all')
    assert len(at)==int(joint['radial'])
    xmax=max(col(at,'nearest_excess_Nm'))/1e6
    ymin=min(0.,min(col(at,'excess_Nm'))/1e6)
    ref(b,0,INK,False,'--',.79)
    solid(b,[0,xmax],[0,xmax],GREY,':',.83)
    handles=[]
    for k,name,co,mk in [(0,'Retained',GREY,'o'),(1,'Changed',PLUM,'^')]:
        rr=select(at,changed=k)
        dots(b,col(rr,'nearest_excess_Nm')/1e6,col(rr,'excess_Nm')/1e6,co,mk,k==0,4.15,mew=.91,zorder=3)
        handles.append(sample(name+'   '+str(len(rr)),co,mk,k==0))
    axes(b,'Excess over nearest distance (MN m)','Directional excess (MN m)',
         xr=(-.055*xmax,1.08*xmax),yr=(ymin-.08*(xmax-ymin),xmax+.08*(xmax-ymin)))
    nice(b);fix_ticks(b);nice(b,5,'x');fix_ticks(b,'x')
    above(b,handles)
    w.data('b',at)

    grid=by(grid,'radius_Nm')
    path=[]
    for r in grid:
        radius=int(r['radius_Nm'])
        seen=[u for u in margins if u['distance_Nm']!='' and int(u['distance_Nm'])<=radius]
        pos=sum(int(v['radial']) for v in seen)
        chg=sum(int(v['changed']) for v in seen)
        assert chg==int(r['found']) and len(seen)==int(r['used'])
        if len(seen):
            path.append(dict(**r,alerts=pos,retained=pos-chg))
    assert path[-1]['alerts']==len(at)
    ref(c,120,INK,True,':',.89)
    x=col(path,'used')
    handles=[]
    for j,(kn,tt,co,mk,style) in enumerate([('alerts','Distance reached',GREY,'o','--'),('found','Action loss',PLUM,'^','-')]):
        y=col(path,kn)
        c.step(x,y,where='post',color=co,lw=1.18,ls=style)
        ix=np.unique([int(np.argmin(abs(x-k)))for k in (1,5,15,38,80,120,n)])
        dots(c,x[ix],y[ix],co,mk,j==0,3.80,mew=.86)
        handles.append(key(tt,co,mk,style,open=j==0))
    c.set_xscale('log')
    standard(c,[1,4,16,64,120]if PROOF else[1,4,16,64,120,512])
    axes(c,'Requests in distance order','Cumulative count',xr=(.82,n*1.16),yr=(-.65,len(at)*1.1))
    nice(c,5,integer=True);fix_ticks(c)
    above(c,handles+[key('3 MN m',INK,None,':')],handlelength=1.28,handletextpad=.39,columnspacing=.80,fontsize=8.05)
    w.data('c',path)


    cells=[(20,4),(20,5),(22,4),(22,5)]
    allocation_check(source, strata, LENGTHS, cells, not PROOF)
    handles=[]
    block=[]
    for i,(length,(co,mk,ls)) in enumerate(zip(LENGTHS,SUP)):
        rr=[single(strata,u=u,h=h,ell=length)for u,h in cells]
        population=col(rr,'population',int)
        counts0=col(rr,'budget',int)
        assert (population>0).all() and (counts0<=population).all()
        share=100*counts0/population
        offx=np.arange(4)+off(i,4,.177)
        d.vlines(offx,0,share,colors=co,lw=1,zorder=2.1)
        dots(d,offx,share,co,mk,i%2==0,4.40,mew=.98,zorder=3)
        handles.append(sample('%g m'%length,co,mk,i%2==0))
        block.extend(dict(**r,percent=p)for r,p in zip(rr,share))
    assert sum(int(v['budget']) for v in block)==128
    cats(d,['%g, %g'%p for p in cells])
    axes(d,'Wind speed (m/s), wave height (m)','Selected at 128 (%)',
         yr=(-2,107 if PROOF else max(col(block,'percent'))*1.12))
    nice(d,5,integer=True);fix_ticks(d)
    above(d,handles,columnspacing=.73,handlelength=.77,handletextpad=.29)
    w.data('d',block)

    chosen=['boundary','inside','allocated','extended']
    alloc=[('simple','Uniform',BLUE,'o','--'),('matched','Matched',TEAL,'s','-')]
    rows,handles=[],[]
    means=[]
    budgets=[112,120,128,136]
    for i,(comp,title,co,mk,ls) in enumerate(alloc):
        rr=[single(controls,policy=pol,comparator=comp)for pol in chosen]
        assert list(col(rr,'budget',int))==budgets
        rows+=rr
        exp=col(rr,'mean')
        means.extend(exp.tolist())
        x=np.arange(4)+off(i,3,.20)
        e.vlines(x,0,exp,color=co,lw=1.03)
        dots(e,x,exp,co,mk,i==0,4.35,mew=.93)
        handles.append(sample(title,co,mk,i==0))
    actual=col(rows[:4],'missed',int)
    assert np.array_equal(actual,col(rows[4:],'missed',int))
    xx=np.arange(4)+off(2,3,.20)
    e.vlines(xx,0,actual,color=PLUM,lw=1.03)
    dots(e,xx,actual,PLUM,'^',False,4.6)
    handles.append(sample('Observed',PLUM,'^'))
    cats(e,[str(x)for x in budgets])
    top=max(max(means),max(actual),1)
    axes(e,'Additional integrations','Missed requests',yr=(-.061*top,top*1.12))
    nice(e,5,integer=top>6);fix_ticks(e)
    above(e,handles,columnspacing=1,handlelength=.87,handletextpad=.31)
    w.data('e',rows)

    mass=select(trials,policy='allocated')
    handles=[]
    for i,(comp,title,co,mk,ls) in enumerate(alloc):
        rr=by(select(mass,comparator=comp),'missed')
        assert abs(sum(col(rr,'probability'))-1)<1.e-13
        assert abs(col(rr,'probability')@col(rr,'missed')-means[4*i+2])<1.e-12
        raw=[r for r in rr if int(r['num'])>0]
        x,p=col(raw,'missed'),col(raw,'probability')
        assert list(x)==list(range(int(min(x)),int(max(x))+1))
        curve(f,x,p,co,mk,ls,open=i==0,size=(5.5 if i==0 else 3.3),mew=.9)
        handles.append(key(title,co,mk,ls,open=i==0,ms=(5 if i==0 else 3.4)))
    low=int(np.floor(np.log10(min(float(v['probability']) for v in mass if int(v['num'])))))
    hi=max(col(mass,'missed',int))
    f.set_yscale('log')
    ticks=list(range(0,low-1,-max(1,int(np.ceil(abs(low)/5)))))
    if ticks[-1]>low+1: ticks.append(low)
    f.set_yticks([10.**v for v in ticks],['1' if v==0 else '1e−%d'%abs(v) for v in ticks])
    f.yaxis.set_minor_locator(NullLocator())
    ref(f,actual[2],PLUM,True,':',.91)
    axes(f,'Missed requests at 128','Probability',
         xr=(-.43,hi+.41),yr=(10**(low-.10),1.5))
    nice(f,6,'x',True);fix_ticks(f,'x')
    above(f,handles+[key('Observed',PLUM,None,':')],handlelength=1.27,handletextpad=.38,columnspacing=1,fontsize=8.14)
    w.data('f',mass)
    w.finish()


if __name__=='__main__':
    main({'S144':graph})
