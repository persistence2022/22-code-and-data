from panel import *
from itertools import product
SC=[('eleven',TEAL,'o','25 ms'),('twelve',PLUM,'s','50 ms')]
def clocks(a):
    return [sample(t,c,m,j>0)for j,(k,c,m,t)in enumerate(SC)]
def numbers(x,y='time'):
    return np.array([float(i)for i in x.split()])
def yesno(a,c,r,v,h=-.4):
    for i,t in enumerate(v):
        a.plot(i,t,marker='o'if t else 'x',ms=4.6,color=c if t else r,ls='None')
def feasibility():
    p=Work(41,360);a,b,c,d=p.layout(pad=(43,23,10,32))
    vals=p.csv('angles/complete')
    plot=[]
    for i,(scope,(name,cc,marker,s))in enumerate(FAM.items()):
        r=select(vals,scope=scope)
        q=single(r,eta_MNm=.005)
        H=(50.-1000.*float(q['xi_limit_low']))/5.
        xx=np.linspace(3.76,5.87,425);yy=50-xx*H
        solid(a,xx,yy,cc,s)
        x0=float(q['shared_limit_low'])*1000
        point(a,x0,x0,cc,marker,4.3,True,zorder=5)
        plot.extend(dict(family=scope,reaction_kNm=v,section_kNm=w,equal_limit_kNm=x0)for v,w in zip(xx,yy))
    solid(a,xx,xx,GREY,':',.8)
    point(a,5,5,INK,'D',4.6,zorder=6)
    axes(a,'Reaction error (kN m)','Section error (kN m)',[4,4.5,5,5.5],[0,4,8,12,16],(3.86,5.82),(0,17.2))
    above(a,[key(t,c,m,s,open=True)for t,c,m,s in FAM.values()]+[key('Equal',GREY,None,':'),sample('5, 5',INK,'D')],
            columnspacing=.55,handlelength=1.06)
    r=[t for t in p.csv('reduction/comparison')if float(t['eta_MNm'])==.005 and t['raw_any_min']]

    for j,(name,co,m,txt)in enumerate(SC):
        field='raw_any_min'if j==0 else'raw_50ms_min'
        dots(b,col(r,'xi_MNm')*1000+(j-.5)*.18,col(r,field),co,m,j>0,4.9)
    axes(b,'Section error (kN m)','Minimum reaction readings',[0,2,3.2,4,4.5,5],[6,7,8,9,10,11,12],(-.33,5.36),(5.55,12.45))
    standard(b,xt=[0,2,3.2,4,4.5,5])
    above(b,clocks(b))
    design=p.csv('angles/designs')
    rows=[]
    extra=p.csv('taps/envelope')
    for name,y,j,xi in [('9',9,1,4.),('10',10,1,4.5),('eleven',11,0,5.),('twelve',12,1,5.)]:
        _,co,m,t=SC[j]
        q=single(extra if y<=10 else design,name=name);ts=numbers(q['times_s']);n=len(ts)
        assert n==y and (y>10 or int(q['n'])==n)
        solid(c,[0,26],[y,y],EDGE,lw=.77)
        c.vlines(ts,y-.26,y+.26,color=co,lw=.8)
        dots(c,ts,np.zeros(n)+y,co,m,j>0,2.55,zorder=3)
        rows.extend(dict(scheme=name,n=n,step_ms=q['step_ms'],tick=k,time_s=u,section_error_kNm=xi,
                         reaction_error_kNm=5)for k,u in zip(q['ticks'].split(),ts))
    axes(c,'Time from start (s)','Readings per 26 s',[0,5,10,15,20,25],[9,10,11,12],(-.65,26.55),(8.39,12.61),grid=None)
    c.yaxis.grid(False);c.xaxis.grid(True)
    above(c,clocks(c))
    x=p.csv('angles/obstructions')
    y=np.sort(col(x,'gain_lower'));idx=np.arange(1,len(x)+1)
    band(d,9,9.025,FAWN)
    ref(d,9,INK,False,':',.91)
    solid(d,idx,y,RED,'-',1.4)
    for n,cc,mm,t in SC:
        v=float(single(design,name=n)['gain_upper'])
        ref(d,v,cc,ls='--'if n=='twelve'else'-.',lw=1.)
        point(d,174,v,cc,mm,4.2,n=='twelve',clip_on=False,zorder=3)
    axes(d,'Oriented candidate rank','Reaction gain',[1,40,80,120,160],[8.97,8.98,8.99,9,9.01,9.02],
         (-3,178),(8.967,9.022))
    above(d,[key('Obstruction',RED),key('11 reads',TEAL,None,'-.'),key('12 reads',PLUM,None,'--')],
          handlelength=1.4,columnspacing=.79)
    p.data('a',plot);p.data('a_sources',vals);p.data('b',r);p.data('c',rows)
    p.data('d',[dict(r,rank=i+1)for i,r in enumerate(by(x,'gain_lower'))]);p.data('d_designs',design)
    p.finish()

def regular():
    p=Work(43,391)
    a=p.at('a',0,0,W/2,212,(39,22,8,32),grid=None)
    b=p.at('b',W/2+1,0,W/2-1,212,(42,22,10,32))
    c=p.at('c',0,214,W/2,177,(41,23,10,32))
    d=p.at('d',W/2+1,214,W/2-1,177,(44,23,10,32))
    q=select(p.csv('radii/plans'),family='regular')
    ns=seq(q,'section_n',int)
    z=[]
    for j,y in enumerate(ns):
        for i,x in enumerate(ns):
            t=single(q,section_n=y,reaction_n=x)
            grid=int(t['clock_n']);cnt=int(t['continuous_n']);n=int(t['offset_classes'])
            assert cnt in (0,n)and grid in (0,n)
            fc=MINT if cnt else(FAWN if grid else LIGHT)
            a.add_patch(Rectangle((i-.5,j-.5),1,1,facecolor=fc,edgecolor=WHITE,lw=.5))
            if grid>0:point(a,i,j,TEAL if cnt else RED,'o'if cnt else'D',2.78 if cnt else 4.45,False,zorder=3)
            if x+y==36:a.add_patch(Rectangle((i-.46,j-.46),.92,.92,facecolor='none',edgecolor=INK,lw=.95,zorder=4))
            z.append(dict(**t,marker=int(x+y==36)))
    axes(a,'Reaction readings','Section readings',xr=(-.5,len(ns)-.5),yr=(-.5,len(ns)-.5),grid=None)
    a.set_xticks(range(len(ns)),[str(t)for t in ns],fontsize=7.9)
    a.set_yticks(range(len(ns)),[str(t)for t in ns])
    above(a,[sample('Both',TEAL),sample('Clock only',RED,'D'),swatch('36 total',WHITE,INK)],
          x=.48,handlelength=1.,columnspacing=1.)
    r=[]
    for j,(title,co,m,s)in enumerate([('Equal rates',PLUM,'s','--'),('Free allocation',TEAL,'o','-')]):
        budgets=np.arange(20,71)
        best=[]
        for cap in budgets:
            allowed=[x for x in q if int(x['count'])<=cap and (j==1 or x['section_n']==x['reaction_n'])]
            t=min(allowed,key=lambda x:int(x['best_high']))
            best.append(int(t['best_high'])/2.e8)
            r.append(dict(restriction=title,budget=cap,**t))
        i=np.r_[0,np.flatnonzero(np.diff(best)!=0)+1]
        b.step(budgets,best,where='post',color=co,ls=s,lw=1.27,zorder=2+j)
        dots(b,budgets[i],np.array(best)[i],co,m,j==1,size=4.1 if j else 5,zorder=4+j)
    ref(b,50,INK,ls=':')
    band(b,36,52,PALE,True)
    axes(b,'Total reading budget','Smallest radius (kN m)',[20,30,36,45,52,60,70],
         [49,49.5,50,50.5,51,51.5],(18.5,71),(48.57,51.68))
    above(b,[key('Equal rates',PLUM,'s','--'),key('Free allocation',TEAL,'o','-',open=True),key('Limit',INK,None,':')],
          columnspacing=.8,handlelength=1.36)
    f=p.csv('radii/offsets')
    picks=[]
    for j,(m,n)in enumerate([(10,26),(26,10),(26,26),(520,13),(520,20)]):
        t=select(f,section_n=m,reaction_n=n)
        picks.extend(t)
        heights=5*col(t,'clock_high')/1e9
        assert max(heights)-min(heights)<.1
        h=max(heights)
        colr=TEAL if h<50 else RED
        solid(c,[j,j],[50,h],colr,lw=1.33)
        point(c,j,h,colr,'o'if h<50 else'X',4.85,zorder=4)
    ref(c,50,INK,ls=':')
    axes(c,'Section and reaction readings','Worst radius (kN m)',yr=(min(48.1,c.get_ylim()[0]-.1),max(51.2,c.get_ylim()[1]+.1)))
    cats(c,['10 + 26','26 + 10','26 + 26','520 + 13','520 + 20'])
    c.set_ylim(48.68,51.13);c.set_yticks([49,49.5,50,50.5,51])
    above(c,[sample('Admit',TEAL),sample('Conflict',RED,'X'),key('Limit',INK,None,':')])
    s=select(f,section_n=52,reaction_design='eleven')
    x=col(s,'section_offset');v=(col(s,'clock_high')/1e9-10)*5000
    top=(col(s,'separate_lower')/1e9-10)*5000
    ref(d,0,INK,ls=':')
    for x0,q0,q1 in zip(x,v,top):solid(d,[x0]*2,[q0,q1],EDGE,lw=.65)
    dots(d,x,top,PLUM,'s',True,5.35,zorder=3)
    dots(d,x,v,BLUE,'o',True,3.5,zorder=4)
    j=v<0
    dots(d,x[j],v[j],TEAL,'o',False,4.4,zorder=5)
    axes(d,'Section offset (ms)','Excess radius (N m)',xr=(-.43,9.43),yr=(-7.35,max(top)*1.13))
    xlabels(d,[str(50*j)for j in range(10)])
    nice(d,6)
    above(d,[sample('Same phase',BLUE,'o',True),sample('Admit',TEAL,'o'),sample('Separate maxima',PLUM,'s',True)],columnspacing=.87,handlelength=.95)
    p.data('a',z);p.data('b',r);p.data('c',picks);p.data('d',s);p.finish()

def rank_panel(ax,r,field):
    for j,x in enumerate(r):
        for h,(lo,hi,co,m)in enumerate([('rank_lower','rank_upper',TEAL,'s'),
                                           ('grouped_exact','grouped_exact',GOLD,'D'),
                                           ('raw_any_min','raw_any_min',BLUE,'o'),('raw_50ms_min','raw_50ms_min',PLUM,'^')]):
            if not x[lo]:lo,hi='raw_lower_if_open','raw_upper_if_open'
            l=int(x[lo]);u=int(x[hi]);w=j+(h-1.5)*.201
            if l==u:point(ax,w,l,co,m,4.2,h==3,zorder=4)
            else:
                solid(ax,[w,w],[l,u],co,lw=1.)
                ax.hlines([l,u],w-.065,w+.065,color=co,lw=1.05)
    axes(ax,field,'Values retained',yr=(3.55,8.5)if field.startswith('Reac')else(5.4,12.6))
    x='eta_MNm'if field.startswith('Reac')else'xi_MNm'
    cats(ax,['%g'%(float(t[x])*1000)for t in r])
    ax.set_yticks([4,5,6,7,8]if x=='eta_MNm'else range(6,13))
    above(ax,[sample('Linear',TEAL,'s'),sample('Grouped',GOLD,'D'),sample('Free',BLUE),sample('50 ms',PLUM,'^',True)],
          handlelength=1.,columnspacing=.9)
def dimension():
    p=Work(44,366)
    a,b,c,d=p.layout(pad=(41,23,10,32))
    sizes=p.csv('reduction/comparison')
    aux=p.csv('grouping/costs')
    for v in sizes:
        t=[r for r in aux if abs(float(r['section_kNm'])-1000*float(v['xi_MNm']))<1.e-12 and
                          abs(float(r['reaction_kNm'])-1000*float(v['eta_MNm']))<1.e-12]
        assert len(t)==1 and v['rank_upper']==t[0]['general_high']
        v['grouped_exact']=t[0]['grouped_exact']
    s=select(sizes,xi_MNm=0);f=select(sizes,eta_MNm=.005)
    rank_panel(a,s,'Reaction error (kN m)')
    rank_panel(b,f,'Section error (kN m)')
    samples=p.csv('decision/compression_reports')
    for j,(mul,co,m)in enumerate([(-1,TEAL,'s'),(1,PLUM,'o')]):
        v=select(samples,world=mul)
        x=col(v,'second');y=1000*col(v,'reported')
        assert max(abs(col(v,'least_squares')))<1.e-12
        x=x+(j-.5)*.23
        c.vlines(x,0,y,lw=.64,color=co)
        dots(c,x,y,co,m,j==1,3.25,zorder=3)
    ref(c,0,INK,ls='--',lw=1.)
    axes(c,'Reading time (s)','Reported reaction (kN m)',np.arange(0,26,5),[-4,-2,0,2,4],(-.65,25.7),(-4.88,4.88))
    above(c,[sample('Negative',TEAL,'s'),sample('Positive',PLUM,'o',True),key('Both fits',INK,None,'--')],handlelength=1.25)
    tests=[r for r in p.csv('decision/decisions')if int(r['index'])<2 and r['target']=='clock']
    ref(d,1,INK,ls=':');ref(d,1.10,RED,ls='--')
    band(d,1,1.1,LIGHT)
    for j,(mul,co,m)in enumerate([(-1,TEAL,'s'),(1,PLUM,'o')]):
        u=select(tests,world=mul)
        assert tuple(col(u,'ell_m'))==LENGTHS
        x0=np.arange(4)+(j-.5)*.27
        for i,v in enumerate(x0):
            lo=float(u[i]['lower_MNm']);hi=float(u[i]['upper_MNm'])
            d.vlines(v,lo,hi,color=co,lw=1.1)
            d.hlines([lo,hi],v-.058,v+.058,color=co,lw=.99)
            point(d,v,float(u[i]['peak']),co,m,4.35,j==1,zorder=4)
    axes(d,'Equivalent length (m)','Peak interval (MN m)',yt=[1,1.03,1.06,1.09,1.12],yr=(.982,1.125))
    cats(d,['7.5','10','22.5','30'])
    above(d,[sample('Negative',TEAL,'s'),sample('Positive',PLUM,'o',True),key('High required',RED,None,'--')],
        columnspacing=.8,handlelength=1.)
    p.data('a',s);p.data('a_grouped',aux);p.data('b',f);p.data('c',samples);p.data('d',tests);p.finish()
def alias():
    p=Work(46,387);a,b,c,d=p.layout(pad=(42,24,10,31))
    signal=[r for r in p.csv('alias/signal')if float(r['second'])<=8.]
    for j,(mul,co,m,s)in enumerate([(-1,TEAL,'s','--'),(1,PLUM,'o','-')]):
        z=select(signal,side=mul)
        t=col(z,'second')
        solid(a,t,1000*col(z,'R_MNm'),co,s)
        v=[w for w in z if int(w['staggered']) and not int(w['uniform'])]
        dots(a,col(v,'second'),col(v,'R_MNm')*1000,co,m,j==1,4.0,zorder=3)
        solid(b,t,abs(col(z,'new_MNm')),co,s)
    z=select(signal,side=1,uniform=1)
    dots(a,col(z,'second'),col(z,'R_MNm')*1000,INK,'D',True,4.25,zorder=4)
    above(a,[key('Negative',TEAL,'s','--'),key('Positive',PLUM,'o','-',open=True),sample('1 Hz',INK,'D',True)],
          handlelength=1.23,columnspacing=.77)
    axes(a,'Time (s)','Reaction (kN m)',range(9),[-12,-6,0,6,12],(-.16,8.16),(-14.1,14.1))
    zone(b)
    ref(b,1.1,RED,ls='--')
    axes(b,'Time (s)','Absolute moment (MN m)',range(9),[0,.3,.6,.9,1.1],(-.06,8.06),(-.04,1.2))
    above(b,[key('Negative',TEAL,None,'--'),key('Positive',PLUM),key('High required',RED,None,'--')],
          columnspacing=.7,handlelength=1.25)
    q=select(p.csv('alias/spacing'),ell_m=22.5)

    d0=single(p.csv('alias/conflicts'),tick=20)
    band(c,.981,1.019,FAWN,True)
    ref(c,9,INK,ls=':')
    for g in (q[:19],q[19:]):
        assert len(g)==19
        x=col(g,'gap_s');y=col(g,'gain_high')/1.e9
        yes=y<9
        solid(c,x,y,GREY,'-',.8)
        dots(c,x[~yes],y[~yes],GREY,'o',True,3.35,zorder=3)
        dots(c,x[yes],y[yes],TEAL,'s',False,3.82,zorder=4)
    axes(c,'Second reading in cycle (s)','Reaction gain',[0,.5,1,1.5,2],xr=(-.008,2.008),yr=(7.,66))
    logy(c,[9,14,20,30,45,60])
    above(c,[sample('Admit',TEAL,'s'),sample('Conflict',GREY,'o',True),swatch('Rank loss',FAWN,RED)],
          columnspacing=.75,handlelength=1.19)
    z=[w for w in q if 7<=int(w['tick'])<=13]
    x=col(z,'gap_s');y=col(z,'noise_equal_low')
    ref(d,5,INK,ls=':')
    for j in range(len(z)):
        cc=TEAL if y[j]>5 else RED
        solid(d,[x[j],x[j]],[5,y[j]],cc,lw=1.14)
        point(d,x[j],y[j],cc,'s'if y[j]>5 else'o',4.9,True,zorder=3)
    axes(d,'Short spacing (s)','Critical common error (kN m)',x,[4.5,4.6,4.7,4.8,4.9,5],(.329,.67),(4.43,5.089))
    above(d,[sample('Above 5',TEAL,'s',True),sample('Below 5',RED,'o',True),key('Test error',INK,None,':')],
          columnspacing=.75,handlelength=1.23)
    p.data('a',[{k:r[k]for k in ('side','second','R_MNm','uniform','staggered')}for r in signal])
    p.data('b',[{k:r[k]for k in ('side','second','M_MNm','new_MNm')}for r in signal])
    p.data('c',q);p.data('c_uniform',[d0]);p.data('d',z);p.finish()
if __name__=='__main__':main({'41':feasibility,'43':regular,'44':dimension,'46':alias})

