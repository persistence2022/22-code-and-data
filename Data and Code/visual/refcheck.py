from group import *
import math
FSET=['direct','linear_peaks','linear_traces']
FKEY=['Direct','Peaks','Histories']
TARGET=22.5 if PROOF else 16.25
def triple(fig,k,ref=None):
    rows=select(precalc('interior/'+k,fig),target_m=TARGET)
    return rows if ref is None else select(rows,reference=ref)
def middle():
    p=Work(37,489)
    a,b,c,d,e,f=p.layout(3,2,pad=(41,22,10,32))
    v=triple(p,'decomposition','native')
    assert len(v)==N[EVAL]
    def mn(k):return col(v,k+'_Nm')/1e6
    mix=mn('peak_mix')
    lag=mn('alignment_loss');sgn=mn('sign_loss');recovery=mn('held');shift=mn('gain')
    z=mn('discrepancy')
    np.testing.assert_allclose(z,-lag-sgn+recovery+shift,atol=3e-10,rtol=1e-12)
    mask=col(v,'outside',int)>0

    x=mn('right')-mn('left')
    y=mn('target')-mn('left')
    assert np.array_equal(mask,(y<np.minimum(x,0))|(y>np.maximum(x,0)))
    for lo,hi in [(min(x)*1.08,0.),(0.,max(x)*1.08)]:
        t=[lo,hi]
        a.fill_between(t,t,[0,0],color=LIGHT)
        abline(a,t,t)
    ref(a,0,INK,ls=':')
    x1=lag+sgn;y1=recovery+shift
    h=min(0.,min(y1));r=max(max(x1),max(y1))*1.07
    abline(b,[0.,r],[0.,r])
    ref(b,0,INK,ls=':');ref(b,0,INK,True,':')
    for u,xx,yy,h0,y0 in ((a,x,y,'Right minus left (MN m)','Interior minus left (MN m)'),
                           (b,x1,y1,'Mixing loss (MN m)','Excess over mixture (MN m)')):
        for who,cl,mk in ((~mask,GREY,'o'),(mask,PLUM,'^')):
            dots(u,xx[who],yy[who],cl,mk,open=cl==GREY,size=3.42,mew=.74)
        axes(u,h0,y0);above(u,[sample('Inside',GREY,'o',True),sample('Outside',PLUM,'^'),key('Equal',INK,None,':')])
        nice(u,5);nice(u,5,'x');fix_ticks(u,'x');fix_ticks(u)
    p.data('a',[{k:r[k]for k in ('tag','left_m','target_m','right_m','left_Nm','target_Nm','right_Nm','outside','outside_Nm')}for r in v])
    p.data('b',v)
    components=[]
    for j,(t,r,co,mk)in enumerate([('standard','Standard',GREY,'D'),('refined','Refined',BLUE,'o'),('native','Dense',TEAL,'^')]):
        w=triple(p,'decomposition',t)
        for k,(key0,direction)in enumerate(zip(['alignment_loss','sign_loss','held','gain','discrepancy'],[-1,-1,1,1,1])):
            a0=col(w,key0+'_Nm')*direction/1e6
            lo,mid,hi=np.quantile(a0,[.05,.50,.95]);position=k+off(j,3,.221)
            solid(c,[position]*2,[lo,hi],co,lw=1.03);point(c,position,mid,co,mk,size=3.8,open=not j)
            components.append(dict(reference=t,part=key0,sign=direction,mean=np.mean(a0),p05=lo,median=mid,p95=hi))
    ref(c,0,GREY,ls=':')
    cats(c,['Time','Sign','Held','Switch','Net']);axes(c,'Peak difference terms','Contribution (MN m)');nice(c);fix_ticks(c)
    above(c,[sample('Standard',GREY,'D',True),sample('Refined',BLUE),sample('Dense',TEAL,'^')])
    p.data('c',components)
    contrasts=[]
    for g,request in [('Y',10.),('Y',22.5)]+([] if PROOF else [('Z',16.25)]):
        source=select(p.csv(g+'/interior/intersections'),target_m=request)
        for kind in ['standard','refined','native','three']:
            r=single(source,reference=kind)
            contrasts.append(r)
    j=0
    for j,((g,t),c0,mk) in enumerate(zip([('Y',10.),('Y',22.5)]+([]if PROOF else [('Z',16.25)]),[BLUE,RED,TEAL],['o','^','s'])):
        u=single(contrasts,target_m=t,cohort=g,reference='three')
        n=int(u['n'])-int(u['empty_endpoints'])
        xx=np.arange(3)+off(j,2 if PROOF else 3,.217)
        yy=100*np.array([float(u[s])for s in ('lost_direction','lost_defer','conflict')])/n
        dots(d,xx,yy,c0,mk,open=g!='Z',size=4.47)
    cats(d,['Direction','Deferral','All']);axes(d,'Lost common actions','Endpoint sets affected (%)')
    nice(d);d.set_ylim(-.05*max(1,d.get_ylim()[1]),max(1.08,d.get_ylim()[1]));fix_ticks(d)
    above(d,[sample('10 m',BLUE,'o',True),sample('22.5 m',RED,'^',True)]+([]if PROOF else[sample('16.25 m',TEAL,'s')]))
    p.data('d',contrasts)
    records=triple(p,'scores')
    for i,(method,nm,cl,mk,ls)in enumerate(MODES):
        t=[single(records,method=method,source=v)for v in FSET]
        xp=np.arange(3)+off(i,2,.304)
        for x0,rr in zip(xp,t):
            solid(e,[x0]*2,[float(rr['median']),float(rr['q95'])],cl,ls)
            point(e,x0,float(rr['median']),cl,mk,4.4,open=i==1)
            point(e,x0,float(rr['q95']),cl,'_',8.)
        f.bar(xp,col(t,'added'),.285,color=cl,lw=.81,ec=cl)
        f.bar(xp,col(t,'failed')-col(t,'added'),.285,bottom=col(t,'added'),color=WHITE,lw=.83,ec=cl)
    for j,ax,ylab in [('e',e,'Absolute error (MN m)'),('f',f,'Failed interior requests')]:
        cats(ax,FKEY);axes(ax,'Interior prediction',ylab);ax.set_ylim(bottom=0);nice(ax,5,integer=j=='f');fix_ticks(ax)
        p.data(j,records)
    above(e,[*method_handles(False),sample('95th pct.',INK,'_',ms=7.)])
    f.set_ylim(0.,max(1.05,1.15*max(col(records,'failed'))));fix_ticks(f)
    above(f,[swatch('Spectral',BLUE),swatch('Finite',RED)]+([swatch('Already failed',WHITE,INK)] if np.any(col(records,'failed')>col(records,'added')) else []),
          handlelength=1.18,columnspacing=.81,handletextpad=.42)
    p.finish()
def finer():
    p=Work(38,486)
    a,b,c,d,e,f=p.layout(3,2,pad=(43,23,10,32))
    allocation=precalc('finer/allocation',p)
    sites=select(precalc('finer/measured',p),queried=1)
    assert len(allocation)==4*N[EVAL]and len(sites)==len([t for t in allocation if t['purpose']!='unqueried'])
    points=[]
    for t in allocation:
        if t['distance_Nm']:
            points.append(dict(**t,x=float(t['distance_Nm'])/1e6))

    for g,cl,mk,sty in [('All',GREY,'D','--'),('Boundary',BLUE,'o','-'),('Sentinel',TEAL,'^','-.')]:
        z=[t for t in points if g=='All'or t['purpose']==g.lower()]
        if not z:continue
        v0=np.sort(col(z,'x'))
        xx=np.unique(np.r_[v0,0,max(col(points,'x'))])
        count=np.searchsorted(v0,xx,'right')
        a.step(np.log10(xx+.1),count,color=cl,where='post',ls=sty,lw=1.15)
        t=np.searchsorted(xx,np.array([.1,.5,1.,3.,10.,30.]))
        t=np.unique(np.minimum(t,len(xx)-1))
        dots(a,np.log10(xx[t]+.1),count[t],cl,mk,open=g!='Boundary',size=3.8)
    ticks=[0,.2,1,3,10,30,100];ticks=[t for t in ticks if t<max(col(points,'x'))]
    fit_ticks(a,np.log10(.1+np.array(ticks)),[str(k)for k in ticks])
    ref(a,np.log10(3.1),PLUM,True,':')
    axes(a,'Change radius (MN m)','Cumulative requests')
    nice(a);fix_ticks(a)
    above(a,[key('All',GREY,'D','--',open=True,ms=3.4),key('Boundary',BLUE,'o',ms=3.4),
              key('Sentinel',TEAL,'^','-.',open=True,ms=3.4)],columnspacing=.63,handlelength=1.45,handletextpad=.3)
    p.data('a',allocation)
    focus=select(sites,purpose='boundary')

    for t in focus:assert not int(t['changed'])or int(t['excursion_Nm'])>=int(t['first_Nm'])
    x=col(focus,'first_Nm')/1e6;y=col(focus,'excursion_Nm')/1e6
    change=col(focus,'changed',int)>0
    up=1.08*max(3.,max(x),max(y))
    v=[0,up];b.fill_between(v,[0,0],v,color=LIGHT)
    abline(b,v,v)
    for ax,xx,yy in [(b,x,y)]:
        dots(ax,xx[~change],yy[~change],GREY,'o',open=True,size=3.58)
        dots(ax,xx[change],yy[change],PLUM,'^',size=4.1)
    axes(b,'Change radius (MN m)','Observed excursion (MN m)',xr=(-.04*up,up),yr=(-.04*up,up))
    nice(b);nice(b,5,'x');fix_ticks(b);fix_ticks(b,'x')
    above(b,[sample('Retained',GREY,'o',True),sample('Changed',PLUM,'^'),key('Equal',INK,None,':')])
    p.data('b',focus)
    for j,m in enumerate(['boundary','sentinel']):
        r=select(sites,purpose=m)
        if not r:continue
        v0=col(r,'extra_sampling_Nm')/1.e6
        y=col(r,'excursion_Nm')/1.e6
        dots(c,v0,y,TEAL if j else BLUE,'^'if j else'o',open=j==0,size=3.77)
    ref(c,3.,PLUM,ls='--')
    axes(c,'Dense minus common (MN m)','Observed excursion (MN m)')
    nice(c);nice(c,5,'x');fix_ticks(c);fix_ticks(c,'x')
    above(c,[sample('Boundary',BLUE,'o',True),sample('Sentinel',TEAL,'^'),key('3 MN m',PLUM,None,'--')],columnspacing=.81,handlelength=1.26)
    p.data('c',sites)

    comp=p.csv('Y/finer/measured')
    u=[t for t in comp if t['first_Nm']]
    for j in (2,0,1):
        tg=['boundary','sentinel','unqueried'][j]
        z=select(u,purpose=tg)
        dots(d,np.log10(col(z,'first_Nm')/1e6+.05),col(z,'excursion_Nm')/1e6,
             [BLUE,TEAL,GREY][j],['o','^','s'][j],open=j==2,size=3.24,mew=.75)
    ref(d,np.log10(3.05),PLUM,True,':');ref(d,3.,PLUM,ls='--');d.set_ylim(-.15,3.25)
    ticks=[0,.1,.5,1.5,3,10,30]
    fit_ticks(d,np.log10(.05+np.array(ticks)),[str(t)for t in ticks])
    axes(d,'Change radius in Y (MN m)','Observed excursion (MN m)');nice(d);fix_ticks(d)
    above(d,[sample('Boundary',BLUE),sample('Sentinel',TEAL,'^'),sample('Omitted',GREY,'s',True)],handlelength=.98,columnspacing=.76)
    p.data('d',comp)
    t=precalc('finer/scores',p)
    order=['primary','allocated_common','allocated_native','allocated_joint','unqueried_envelope']
    for i,(code,nm,cl,mk,ls)in enumerate(MODES):
        v=[single(t,method=code,scope=k)for k in order]
        xx=np.arange(len(v))+off(i,2,.324)
        e.bar(xx,col(v,'originally'),.302,color=cl,lw=.8,ec=cl)
        e.bar(xx,col(v,'extra'),.302,bottom=col(v,'originally'),color=WHITE,ec=cl,lw=1.)
        assert np.array_equal(col(v,'failed'),col(v,'originally')+col(v,'extra'))
    cats(e,['Prior','50 ms','1.25 ms','Both','Band'])
    axes(e,'Additional references','Failed paths');counts(e)
    above(e,[swatch('Spectral',BLUE),swatch('Finite',RED),swatch('Added',WHITE,INK)])
    e.set_ylim(0.,max(1.,1.16*max(col(t,'failed'))));fix_ticks(e)
    p.data('e',t)
    tt=precalc('finer/orders',p)
    for j,(name,cl,mk)in enumerate([('primary',GREY,'D'),('allocated_joint',PLUM,'o'),('unqueried_envelope',TEAL,'^')]):
        z=as_sorted(select(tt,scope=name,method='spectrum'))
        assert np.array_equal(col(z,'floor'),col(as_sorted(select(tt,scope=name,method='finite')),'floor'))
        dots(f,np.arange(4)+off(j,3,.201),col(z,'floor'),cl,mk,open=j!=1,size=4.48)
    inputs(f);axes(f,None,'Minimum failures');nice(f,5,integer=True);fix_ticks(f)
    above(f,[sample('Prior',GREY,'D',True),sample('Both',PLUM),sample('Band',TEAL,'^',True)])
    p.data('f',tt)
    p.finish()
if __name__=='__main__':main({'37':middle,'38':finer})
