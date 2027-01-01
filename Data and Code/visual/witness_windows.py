from group import *
def pairs():
    p=Work('S142',345)
    a,b,c,d=p.layout(2,2,pad=(44,23,10,33))
    summary=p.csv('held/summary');wav=p.csv('held/waveforms');windows=p.csv('held/windows')
    colors=[(RED,'^','-'),(PLUM,'s','--')]
    export=[]
    for j,(u,tag)in enumerate(zip((a,b),('yt044','yt024'))):
        r=single(summary,tag=tag)
        rows=[v for v in select(wav,tag=tag)if -62500<=int(v['offset_us'])<=131250]
        x=col(rows,'offset_us')/1000
        m=col(rows,'zero_abs_Nm')/1.e6;n=col(rows,'four_abs_Nm')/1.e6
        ell=float(r['ell_m']);shift=int(r['peak_radius_us'])//1000
        assert len(rows)==156 and np.all(np.diff(x)==1.25)
        for z,sym,k in [(m,'zero',0),(n,'four',shift)]:
            assert x[np.argmax(z)]==k
            assert np.array_equal(abs(col(rows,sym+'_Nm'))/1.e6,z)
        assert max(m)==float(r['original_Nm'])/1.e6 and max(n)==float(r['new_Nm'])/1.e6
        assert float(r['held_Nm'])==float(single(rows,offset_us=0)['four_abs_Nm'])

        ref(u,0,GREY,True,':',.67)
        ref(u,shift,TEAL,True,':',.67)
        if not j:ref(u,230.,GOLD,False,'-.',.89)
        for z,color,mk,sty in ((m,GREY,'o','--'),(n,TEAL,'^','-')):
            solid(u,x,z,color,sty,lw=1.15)
            i=np.argmax(z);point(u,x[i],z[i],color,mk,4.50,open=mk=='o',mew=.94)
        point(u,0,n[x==0][0],PLUM,'D',4.45,open=True,mew=1.)
        v=max(m.max(),n.max());lo=min(m.min(),n.min());pad=(v-lo)*.09
        axes(u,'Time from original peak (ms)','Magnitude (MN m)',xt=[-50,0,50,100],xr=(-64,134),yr=(lo-pad,v+1.2*pad))
        nice(u);fix_ticks(u)
        above(u,[key('0 modes',GREY,'o','--',open=True),key('4 modes',TEAL,'^','-'),sample('Held',PLUM,'D',True)],
              columnspacing=1.02,handlelength=1.48,handletextpad=.47)
        p.data('ab'[j],rows);p.data('ab'[j]+'_max',[r])
        if not j:
            samples=[v for v in rows if 0<=float(v['offset_us'])<=20000]
            t=col(samples,'offset_us')/1000;y=col(samples,'four_abs_Nm')/1e6
            assert t[y>=230][0]==10 and y[t==8.75]==229.9891 and y[t==10]==230.05293
            ref(c,230,GOLD,False,'-.',.99)
            band(c,8.75,10,LILAC,True)
            dots(c,t[y<230],y[y<230],GREY,'o',True,4.0,mew=.92)
            dots(c,t[y>=230],y[y>=230],TEAL,'^',False,4.1)
            axes(c,'Time from original peak (ms)','Four modes (MN m)',xt=[0,5,10,15,20],
                 xr=(-1,21),yr=(229.41,230.64))
            c.set_yticks(np.arange(229.5,230.51,.25),['229.50','229.75','230.00','230.25','230.50'])
            above(c,[sample('Below',GREY,'o',True),sample('Reached',TEAL,'^'),key('230 MN m',GOLD,None,'-.')],columnspacing=.95,handletextpad=.43)
            p.data('c',[dict(**z,level_Nm=230000000,hit=int(val>=230))for z,val in zip(samples,y)])
        t0=select(windows,tag=tag);width=col(t0,'half_window_us')/1000.
        diff=(col(t0,'best_Nm')-float(r['original_Nm']))/1e6
        assert diff[0]<0<diff[-1]and np.all(np.diff(diff)>=0)and width[np.argmax(diff)]==shift
        first=width[diff>0][0];co,mk,ls=colors[j]
        d.step(width,diff,where='post',color=co,lw=1.1,ls=ls)
        marks=np.logical_or.reduce([width==0,width==first,width==shift])
        dots(d,width[marks],diff[marks],co,mk,bool(j),4.25,mew=.94)
        export.extend(dict(**v,old_peak_Nm=float(r['original_Nm']),difference_MNm=y0,
             first_gain_ms=first,peak_ms=shift,marker=int(mark))for v,y0,mark in zip(t0,diff,marks))
    ref(d,0.,GREY,False,':',.84)
    axes(d,'Search half width (ms)','Peak change (MN m)',xt=range(0,101,20),xr=(-3,102),yr=(-1.43,2.28),yt=[-1,0,1,2])
    above(d,[key(t,*colr,open=i==1) for i,(t,colr) in enumerate(zip(('Y044   22.5 m','Y024   30 m'),colors))],columnspacing=1.1)
    p.data('d',export)
    p.finish()

def contact():
    p=Work('S143',525)
    a,b,c,d,e,f=p.layout(3,2,pad=(42,23,10,33))
    h='connected/Z/'
    peaks=p.csv(h+'examples'); raw=p.csv(h+'signals')
    records=p.csv(h+'requests');paths=p.csv(h+'path');summ=p.csv(h+'summary')
    pair=[('free','Global',BLUE,'o','-'),('local','Connected',PLUM,'^','--')]
    def both(u):
        above(u,[key(name,co,mk,sty,open=i==1)for i,(m,name,co,mk,sty) in enumerate(pair)])
    base=dict(clock='standard',threshold_Nm=230000000,method='old')
    for i,(winner,u)in enumerate(zip(('free','local'),(a,b))):
        r=single(peaks,winner=winner);row=single(records,tag=r['tag'],ell=float(r['ell']),**base)
        assert all(row[k]==r[k] for k in row)
        cases=select(raw,tag=r['tag']);assert len(cases)==5401
        top=float(r['peak_MNm'])
        dump=[]
        for j,(m,title,co,mk,ls)in enumerate(pair):
            field=['score_Nm','capacity_Nm'][j]
            t=col(cases,field)/1.e6
            x,count=np.unique(t,return_counts=True)
            y=np.cumsum(count[::-1])[::-1]
            contact=float(r['AB'[j]+'_MNm'])
            assert np.isclose(t.max(),top,rtol=0,atol=1e-10)
            idx=np.searchsorted(x,contact)
            assert abs(x[idx]-contact)<=1e-10 and y[idx]==int(r['closed_'+m])
            assert y[idx]==int(np.sum(t>=contact))

            u.step(np.r_[0,x/top*100],np.r_[y[0],y],where='pre',color=co,ls=ls,lw=1.07)
            point(u,100*contact/top,y[idx],co,mk,4.8,bool(j),mew=.91,zorder=5)
            dump.extend(dict(group='Z',tag=r['tag'],length_m=r['ell'],plan=m,level_MNm=xx,relative=100*xx/top,
                size=int(yy),at_boundary=int(xx==x[idx]),first_rank=r[m])for xx,yy in zip(x,y))
        p.data('ab'[i],dump);p.data('ab'[i]+'_cases',[r])
        logy(u,[1,10,100,1000,5401]);axes(u,'Retained level (% of peak)','Times included',xt=[0,20,40,60,80,100],
            xr=(-3,103),yr=(.67,8700))
        both(u)
    rd=select(records,**base);assert len(rd)==271
    sub=[r for r in rd if not int(r['hit_first'])]
    assert len(sub)==118 and Counter(int(r['direction_fixed'])for r in sub)=={1:66,-1:21,0:31}
    report=[]
    for r in sub:
        v=int(r['local'])-int(r['free'])
        z=int(r['extra_inside'])-int(r['extra_outside'])
        rem=int(r['closed_local'])-int(r['local'])
        shift=int(r['closed_free'])-int(r['free'])
        assert rem>=0 and shift==0 and v==z-rem+shift
        assert int(r['direction_fixed'])==np.sign(v)
        report.append(dict(**r,closed_difference=z,first_difference=v,remaining_local=rem,remaining_global=shift,
            realized_ratio=int(r['local'])/int(r['free']),relative_percent=100*float(r['separation'])))
    assert sum(t['closed_difference']*t['first_difference']<0 for t in report)==6
    assert sum(t['closed_difference']!=0==t['first_difference']for t in report)==1
    ref(c,1,GREY,False,':',.78)
    for flag,title,co,mk in ((1,'Global',BLUE,'o'),(-1,'Connected',PLUM,'^'),(0,'Tie',GREY,'D')):
        rows=select(report,direction_fixed=flag)
        dots(c,col(rows,'relative_percent'),col(rows,'realized_ratio'),co,mk,flag!=1,3.47,mew=.78)
    logy(c,[.25,1,5,25,125,625,3125])
    axes(c,'Level separation (% of peak)','Connected rank / global rank',xr=(-3,103),xt=[0,20,40,60,80,100],yr=(.158,4550.))
    above(c,[sample('Global   66',BLUE),sample('Connected   21',PLUM,'^',True),sample('Tie   31',GREY,'D',True)],columnspacing=.84,handletextpad=.33,handlelength=1.0,fontsize=8.0)
    p.data('c',report)
    switches=[r for r in report if r['closed_difference']*r['first_difference']<0 or
              (r['closed_difference']!=0 and r['first_difference']==0)]
    assert len(switches)==7
    labels=[t['tag'][-3:]+('a'if float(t['ell'])==22.5 else'b'if float(t['ell'])==30 else'') for t in switches]
    ref(d,0,GREY,False,':',.9)
    high=col(switches,'closed_difference');low=col(switches,'first_difference')
    xs=np.arange(len(high));extend(d,xs,low,high,lw=1.32)
    dots(d,xs,high,GOLD,'s',True,4.43,mew=.93)
    dots(d,xs,low,PLUM,'^',False,4.13)
    axes(d,'Path and support','Connected minus global (times)',yr=(-34,25),yt=[-30,-20,-10,0,10,20])
    cats(d,labels)
    above(d,[sample('Full levels',GOLD,'s',True),sample('First hits',PLUM,'^')])
    p.data('d',[dict(label=t,**v)for t,v in zip(labels,switches)])
    pt=select(paths,**base)
    assert len(pt)==85 and max(col(pt,'free',int))<=5401
    limits=np.arange(1,5402)
    free,local=[np.cumsum(np.bincount(col(pt,k,int),minlength=5402))[1:] for k in ('free','local')]
    assert (free>=local).all()and free[4]==43 and local[4]==39 and np.max(free-local)==22
    ref(e,5,GREY,True,':',.9)
    for i,((_,title,co,mk,ls),y)in enumerate(zip(pair,[free,local])):
        e.step(limits,y,where='post',color=co,ls=ls,lw=1.1)
        indexes=np.array([1,5,20,100,500,2400,5401])
        dots(e,indexes,y[indexes-1],co,mk,bool(i),3.7,mew=.83)
    e.set_xscale('log');standard(e,[1,5,25,125,625,3125]);axes(e,'Readings per request','Complete paths out of 85',
                xr=(.83,6810),yr=(25,88),yt=[30,40,50,60,70,80])
    both(e)
    p.data('e',[dict(rank=k,global_paths=u,connected_paths=w,excess=u-w)for k,u,w in zip(limits,free,local)])
    p.data('e_paths',pt)
    bars=[]
    ref(f,0,GREY,False,':',.94)
    for i,(lev,co,mk)in enumerate([(230000000,TEAL,'s'),(241500000,GOLD,'D')]):
        for j,m in enumerate(('old','reaction','spectrum','finite')):
            t=single(summ,clock='standard',threshold_Nm=lev,method=m,unit='path')
            n=int(t['eligible']);x=j+off(i,2,.248)
            assert n==[85,55][i]and sum(int(t[q+'_5'])for q in ('both','neither','free_only','local_only'))==n
            lower=-int(t['local_only_5']);upper=int(t['free_only_5'])
            if lower!=upper:solid(f,[x,x],[lower,upper],co,'-'if i==0 else'--',lw=1.1)
            for y in {lower,upper}:point(f,x,y,co,mk,4.12,bool(i),mew=.86)
            bars.append(dict(**t,lower=lower,upper=upper))
    cats(f,['Section','Reaction','Spectral','Finite'])
    axes(f,'Ranking used for five readings','Exclusive paths (signed)',yr=(-3.25,10.),yt=[-2,0,2,4,6,8,10])
    above(f,[key('230 MN m',TEAL,'s','-'),key('241.5 MN m',GOLD,'D','--',open=True)])
    p.data('f',bars);p.finish()

if __name__=='__main__':main({'S142':pairs,'S143':contact})
