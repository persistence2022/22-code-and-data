from group import *
def inline(ax,items,**kw):
    options=dict(columnspacing=.9,handlelength=1.49,handletextpad=.4,fontsize=8.15)
    options.update(kw);above(ax,items,**options)
def pairs():
    p=Work('S132',505.)
    a,b=[p.at(k,(W/2)*i,0,W/2,166,(39,22,10,32))for i,k in enumerate('ab')]
    c=p.at('c',0,167,W,170,pad=(39,23,10,38))
    d,e=[p.at(k,(W/2)*i,338,W/2,167,(39,22,10,32))for i,k in enumerate('de')]
    errors=p.csv('peak_audit/Z/errors')
    totals=p.csv('peak_audit/Z/mechanism')
    assert len(totals)==2 and {t['method'] for t in totals}=={'spectrum','finite'}
    for key0,ax,(var,name,cl,m,ls)in zip('ab',(a,b),MODES):
        rr=select(errors,clock='refined',method=var)
        assert len(rr)==512
        x=col(rr,'local_error');y=col(rr,'loss')
        np.testing.assert_allclose(x-y,col(rr,'signed_error'),atol=1e-10)
        assert min(y)>=0
        band(ax,-.8,0.,LIGHT)
        ref(ax,0,INK,ls=':',lw=.72);ref(ax,0,INK,True,':',.72)
        solid(ax,[0.,10.],[0.,10.],INK,':',.86)
        v=col(rr,'bad',int)==0
        dots(ax,x[v],y[v],hue(cl,.66),m,True,size=2.95,mew=.68)
        labs=[sample(name,cl,m,True)]
        for action,txt,clr,mk in [(-1,'False low',LOW,'v'),(1,'False high',HIGH,'^')]:
            ok=~v&(col(rr,'action',int)==action)
            if not any(ok):continue
            dots(ax,x[ok],y[ok],clr,mk,False,size=4.46,mew=.86)
            labs.append(sample(txt,clr,mk))
        inline(ax,labs)
        summary=single(totals,method=var)
        nr=int(summary['requests']);count=int(summary['bad']);failed=int(summary['failed'])
        assert len({(r['tag'],r['ell']) for r in rr})==nr==len(rr)
        assert len({r['tag'] for r in rr})==int(summary['paths'])
        assert int(np.sum(~v))==count and int(summary['pass'])==nr-count
        assert len({r['tag'] for r in rr if int(r['bad'])})==failed
        assert sum(int(summary[t])for t in ('at_forecast','other_time','native_only','false_high','omission'))==count
        assert int(summary['omission'])==0
        assert int(summary['false_high'])==int(sum((~v)&(col(rr,'action',int)==1)))
        p.data(key0+'_totals',[summary])
        note(ax,.025,.905,'Zero loss    '+str(int(sum(y==0)))+' / '+str(len(y)),INK,8.3)
        note(ax,.025,.808,f'{count} wrong answers on {failed} paths',INK,8.3)
        axes(ax,'Error at the predicted peak time (MN m)','Loss from peak timing (MN m)',
             xt=[-15,-10,-5,0,5,10],yt=[0,3,6,9,12],xr=(-15.7,10.55),yr=(-.8,12.5))
        p.data(key0,rr)
    cases=p.csv('peak_audit/Z/requests')
    block=select(cases,method='spectrum',bad=1)
    assert len(block)==19
    rows=[];offset=0
    for j,(reason,title,cl)in enumerate([('at_forecast','At rank 1',MINT),('other_time','After rank 1',PALE),
                           ('native_only','Native',FAWN),('false_high','False high',LILAC)]):
        cc=sorted(select(block,reason=reason),key=lambda r:float(r['native']))
        assert len(cc)==int(single(totals,method='spectrum')[reason])
        start=offset
        for row in cc:
            pos=offset;offset+=1
            rows.append(dict(**row,index=pos,at_time=max(float(row[k])for k in ('at_standard','at_refined')),
                    on_grid=max(float(row[k])for k in ('standard','refined')),
                    highest=max(float(row[k])for k in ('standard','native'))))
        band(c,start-.5,offset-.5,cl,True)
        label(c,(start+offset-1)*.5,9.79,title,INK,8.2,'center',b=True)
        offset+=.4
    x=col(rows,'index')
    ref(c,0.,INK,False,':',.96)
    items=[]
    for j,(name,text,cl,m)in enumerate([('forecast','Spectral peak',BLUE,'o'),('at_time','At predicted time',GREY,'s'),
                                   ('on_grid','Best on grid',TEAL,'D'),('highest','Upper reference',PLUM,'^')]):
        t=col(rows,name)-230.
        offs=off(j,4,.212)
        for x0,y0 in zip(x,t):solid(c,[x0+offs]*2,[0.,y0],cl,lw=.85)
        dots(c,x+offs,t,cl,m,open=(j in (1,2)),size=3.74)
        items.append(sample(text,cl,m,j in (1,2)))
    inline(c,items,columnspacing=1.75)
    fit_ticks(c,x,[r['tag'][2:]+('a'if float(r['ell'])==10 else'b')if r['tag']=='zt106'else r['tag'][2:]for r in rows])
    axes(c,'Path number in Z','Excess over 230 MN m (MN m)',xr=(-.60,x[-1]+.6),yr=(-5.96,10.95),yt=[-5,-2.5,0,2.5,5,7.5])
    p.data('c',rows)
    detail=p.csv('peak_audit/Z/windows')
    for key0,ax,tag in zip('de',(d,e),['zt009','zt123']):
        local=select(detail,method='finite',tag=tag)
        center=single(local,center=1)
        local=[r for r in local if abs(int(r['tick'])-int(center['tick']))<=4]
        t=col(local,'time')
        assert len(local)==9
        ref(ax,230,INK,ls=':',lw=.9)
        ref(ax,t[4],BORDER,True,':',.77)
        items=[]
        for k,st,cl,m,ls in [('standard','Standard',GREY,'s','-.'),('refined','Refined',TEAL,'o','-'),
                            ('forecast','Finite memory',RED,'^','--')]:
            vals=abs(col(local,k))
            assert np.argmax(vals)==4
            curve(ax,t,vals,cl,m,ls,open=k!='refined',size=3.58 if k!='refined'else 2.6)
            items.append(key(st,cl,m,ls,open=k!='refined'))
        inline(ax,items)
        fit_ticks(ax,t[::2],['%.1f'%v for v in t[::2]])
        axes(ax,'Time (s)','Absolute moment (MN m)',xr=(t[0]-.012,t[-1]+.012),yr=(214.45,232.3),yt=[215,220,225,230])
        p.data(key0,local)
    assert {t['tag']for t in cases if t['method']=='finite' and int(t['bad'])}=={'zt009','zt123'}
    assert all(r['cause']=='at_forecast' for r in detail if r['method']=='finite' and int(r['bad']))
    p.finish()


RANK=[('old','Section',GREY,'s',':'),('reaction','Reaction',PLUM,'D','-.'),*MODES]
def ranks():
    p=Work('S133',492)
    a,b,c,d,e,f=p.layout(3,2,pad=(41,22,10,32))
    master={g:p.csv('localization/'+g+'/prefix')for g in 'CJYZ'}
    for name,ax,cut in [('a',a,230),('b',b,241.5)]:
        r=select(master['Z'],timing='fixed',clock='standard',threshold_Nm=cut*1.e6)
        triples=[];labels=[]
        for j,(key0,text,cl,m,sty)in enumerate(RANK):
            part=select(r,method=key0)
            ranks=col(part,'required',int)
            assert min(ranks)>=1
            t=np.unique(np.r_[1,2,3,4,5,10,20,50,100,200,500,750,ranks])
            n=len(part)-np.searchsorted(np.sort(ranks),t,side='right')
            triples.extend(dict(cohort='Z',method=key0,cut_MNm=cut,attained=len(part),budget=k,missed=h)for k,h in zip(t,n))
            xx=np.log10(t);yy=np.log10(n+1.)
            ax.step(xx,yy,where='post',color=cl,ls=sty,lw=1.)
            jx=[1,2,5,10,20,50,100,200,500] if j<2 else [k for k in range(1,min(max(ranks)+1,6))]
            ids=np.searchsorted(t,jx)
            dots(ax,xx[ids],yy[ids],cl,m,open=j in(1,3),size=3.68)
            labels.append(key(text,cl,m,sty,open=j in(1,3),ms=3.72))
        inline(ax,labels,columnspacing=.7,handlelength=1.31)
        x=[1,2,5,10,25,100,500];y=[0,1,3,10,30,100]
        fit_ticks(ax,np.log10(x),list(map(str,x)));ax.set_yticks(np.log10(np.asarray(y)+1.),list(map(str,y)))
        ref(ax,np.log10(5.),BORDER,True,':',.9)
        note(ax,.969,.90,('%g'%cut)+' MN m',INK,ha='right',b=True)
        axes(ax,'Number of readings','Unresolved requests',xr=(-.08,2.975),yr=(-.090,2.385))
        p.data(name,triples);p.data(name+'_ranks',r)
    for name,ax,modes in [('c',c,RANK[:2]),('d',d,RANK[2:])]:
        records=[];legs=[];tick=[]
        for i,g in enumerate('CJYZ'):
            for j,cut in enumerate((230,241.5)):
                x=i*2.35+j
                tick.append(x)
                if i%2==0:band(ax,x-.5,x+.5,PALE,True)
                for k,(key0,text,cl,m,sty)in enumerate(modes):
                    rr=select(master[g],method=key0,timing='fixed',threshold_Nm=cut*1.e6,clock='standard')
                    val=max(col(rr,'required',int))
                    records.append(dict(cohort=g,threshold_MNm=cut,method=key0,maximum=val,attained=len(rr)))
                    xp=x+off(k,2,.33)
                    if val>1:solid(ax,[xp,xp],[50 if ax==c else 0,val],cl,sty)
                    point(ax,xp,val,cl,m,size=4.25,open=k)
                    if i==j==0:legs.append(key(text,cl,m,sty,open=k))
        fit_ticks(ax,tick,[g+str(j)for g in 'CJYZ'for j in (1,2)])
        axes(ax,'Group and attained level','Largest required rank',xr=(-.59,tick[-1]+.59))
        if ax==c:
            logy(ax,[50,100,200,500,1000,2000]);ax.set_ylim(45,2400)
        else:ax.set_ylim(0.,10.);ax.set_yticks([0,2,4,6,8,10]);ref(ax,5,INK,ls=':')
        inline(ax,legs);p.data(name,records)
    for name,ax,tag,ell,method in [('e',e,'jc031',22.5,'finite'),('f',f,'jt030',30,'spectrum')]:
        g='C'if ax==e else 'J'
        r=select(p.csv('localization/'+g+'/first_ten'),tag=tag,ell=ell,method=method,threshold_Nm=241500000)
        labels=[];ticks=np.arange(1,11)
        ref(ax,241.5,INK,False,':',.88)
        band(ax,.5,5.5,FAINT,True)
        for k,(key0,text,cl,m,ls)in enumerate([('standard','Standard',GREY,'s','-.'),('refined','Refined',TEAL,'o','-')]):
            rr=by(select(r,clock=key0),'place')
            assert np.array_equal(col(rr,'place'),ticks)
            x=ticks+off(k,2,.295);y=abs(col(rr,'target_Nm'))/1.e6
            for u,v in zip(x,y):solid(ax,[u,u],[241.5,v],cl,lw=.88)
            dots(ax,x,y,cl,m,open=not k,size=3.76)
            labels.append(sample(text,cl,m,not k))
        inline(ax,labels)
        axes(ax,('Finite memory'if g=='C'else'Spectral')+' rank','Absolute moment (MN m)',
            xr=(.5,10.5),yr=(232.,245.65),xt=ticks,yt=[233,236,239,241.5,244])
        ax.set_yticklabels(['233','236','239','241.5','244'])
        note(ax,.027,.895,g+' '+tag[2:]+'    '+('%g'%ell)+' m',INK,b=True)
        if ax==e:
            v=[abs(float(single(r,clock=c,place=7)['target_Nm']))/1e6 for c in ('standard','refined')]
            assert v[0]<241.5<=v[1]
            note(ax,.528,.936,'Rank 7',INK,b=True)
            note(ax,.528,.848,format(v[0],'.4f'),GREY)
            note(ax,.747,.848,format(v[1],'.4f'),TEAL)
            solid(ax,[7,7],[241.92,243.03],GREY,lw=.57)
        p.data(name,r)
    p.finish()


TEMPO=[('fixed','Exact',TEAL,'o','-'),('common','Common',PLUM,'s','--'),('separate','Separate',GOLD,'^',':')]
def timing():
    p=Work('S134',505.)
    a,b,c,d=[p.at(k,(W/2)*(i%2),165*(i//2),W/2,164,(40,22,11,32))for i,k in enumerate('abcd')]
    e,f=[p.at(k,(W/2)*i,330,W/2,175,(40,21,11,43))for i,k in enumerate('ef')]
    paths=select(p.csv('localization/Z/paths'),clock='standard')
    tol=select(p.csv('localization/Z/first_ten'),clock='standard',tag='zt030',ell=30,
               threshold_Nm=230000000)
    extra=select(p.csv('peak_audit/Z/windows'),tag='zt030',ell=30,method='spectrum')
    v={int(r['tick']):abs(float(r['standard']))for r in extra}
    for u in tol:
        i0=int(u['tick'])
        x=abs(float(u['target_Nm']))/1.e6
        assert v.setdefault(i0,x)==x
    for k,(x,y,t),(name,title,cc,_,_)in zip(('ace','bdf'),[(a,c,e),(b,d,f)],MODES):
        series=[];values=[];items=[];rows=select(paths,method=name)
        for j,(rule,lbl,cl,m,sty)in enumerate(TEMPO):
            sel=select(rows,timing=rule)
            assert len(sel)==85
            required=[int(u['required']or 5402)for u in sel]
            grid=np.arange(1,8)
            n=np.array([sum(h>i for h in required)for i in grid])
            series.extend(dict(method=name,timing=rule,budget=i,missed=r,eligible=len(sel))for i,r in zip(grid,n))
            assert all(int(u['unbounded'])==0 for u in sel)

            h=np.sort(col(sel,'radius_MNm'))
            z=np.unique(np.r_[0.,h,40.])
            w=np.searchsorted(h,z,side='right')
            values.extend(dict(method=name,timing=rule,infimum_MNm=m0,cumulative=h0,eligible=len(sel))for m0,h0 in zip(z,w))
            x.step(grid,n,where='post',color=cl,lw=1.17,ls=sty)
            dots(x,grid,n,cl,m,open=j==1,size=3.85)
            y.step(np.log10(z+1.),w,where='post',color=cl,lw=.99,ls=sty)
            ids=np.searchsorted(w,[24+2*j,39+2*j,54+2*j,69+2*j,81+j])
            dots(y,np.log10(z[ids]+1.),w[ids],cl,m,open=j==1,size=3.55)
            items.append(key(lbl,cl,m,sty,open=j==1))
        inline(x,items);inline(y,items)
        axes(x,'Number of readings per request','Paths without a guarantee',xt=grid,yt=np.arange(0,31,5),xr=(.8,7.2),yr=(-1.5,34.6))
        ref(x,5,BORDER,True,':',.76)
        note(x,.97,.887,title,cc,8.35,'right',b=True)
        marks=np.array([0.,.5,1,2,4,8,15,25,40]);fit_ticks(y,np.log10(marks+1),['%g'%v for v in marks])
        axes(y,'Critical ranking radius (MN m)','Cumulative paths',yt=[0,20,40,60,80],xr=(-.03,1.652),yr=(-2.,89))
        note(y,.041,.901,title,cc,b=True)
        p.data(k[0],series);p.data(k[1],values);p.data(k[1]+'_endpoints',rows)
        rr=by(select(tol,method=name),'place')[:6];ticks=np.arange(1,7)
        band(t,5.5,6.5,FAINT,True);ref(t,230,INK,ls=':',lw=.96)
        items=[];data=[]
        for q,item in enumerate(rr,1):
            i=int(item['tick'])
            hits=[v[i+j]for j in range(-1,2)]
            assert list(map(int,[item[u]for u in ('early','nominal','late')]))==[u>=230 for u in hits]
            data.append(dict(**item,early_MNm=hits[0],on_time_MNm=hits[1],late_MNm=hits[2]))
            solid(t,[q-.205,q,q+.205],hits,BORDER,lw=.86)
        for j,(id0,text,cl,m)in enumerate([('early','−50 ms',PLUM,'<'),('on_time','On time',TEAL,'o'),('late','+50 ms',GOLD,'>')]):
            dots(t,ticks+off(j,3,.205),col(data,id0+'_MNm'),cl,m,open=j!=1,size=4.16)
            items.append(sample(text,cl,m,j!=1))
        inline(t,items)
        fit_ticks(t,ticks,[str(u['place'])+'\n'+('%.2f'%float(u['time_s']))for u in rr])
        axes(t,title+' rank and time (s)','Absolute moment (MN m)',xr=(.50,6.50),yr=(221.1,231.6),yt=[222,224,226,228,230])
        assert all(221.1<v[int(row['tick'])+j0]<231.6 for row in rr for j0 in (-1,0,1))
        if name=='finite':
            excess=data[4]['early_MNm']-230.
            assert 0.<excess<.01
            t.plot([4.795,4.795,4.34],[229.72,228.13,228.13],color=PLUM,lw=.63)
            note(t,.61,.673,'+'+format(excess*1000,'.2f')+' kN m',PLUM,8.25,'right',b=True)
        p.data(k[2],data)
    p.finish()
if __name__=='__main__':main({'S132':pairs,'S133':ranks,'S134':timing})

