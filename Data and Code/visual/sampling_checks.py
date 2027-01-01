from panel import *
PAL=[('eleven',TEAL,'o','25 ms'),('twelve',PLUM,'s','50 ms')]
def hand():
    return [sample(s,c,m,k>0)for k,(_,c,m,s)in enumerate(PAL)]
def logscale(a,vals):
    a.set_yscale('log');standard(a,yt=vals)
def meshes():
    p=Work('S118',365)
    a,b,c,d=p.layout(pad=(42,22,10,31))
    lines=p.csv('angles/coverage')
    z=[]
    for j,(n,co,m)in enumerate([(10,BLUE,'o'),(11,PLUM,'s')]):
        u=single(lines,n=n);y=[int(u['patterns'])]
        for k in range(5):y.append(y[-1]-int(u['excluded_'+str(k)]))
        assert y[-1]==int(u['residual_patterns'])
        valid=np.arange(3 if not j else 6)
        curve(a,valid,np.array(y)[valid]+1,co,m,'-'if j==0 else'--',open=j==1,size=4.)
        for k,v in enumerate(y):
            z.append(dict(n=n,phase=k,patterns=v,initial=int(u['words'])))
    axes(a,'Screening step','Surviving patterns',list(range(6)),xr=(-.21,5.25),yr=(.67,115000.))
    a.set_yscale('log')
    a.set_yticks([1,3,11,101,1001,10001,100001],['0','2','10','100','1000','10⁴','10⁵'])
    a.yaxis.set_minor_locator(NullLocator())
    above(a,[key('10, free',BLUE,'o'),key('11, 50 ms',PLUM,'s','--',open=True)])
    loads=select(p.csv('angles/load_check'),side=1)
    assert len(loads)==174
    comp=[]
    for r in select(loads,orientation=1):
        q=single(loads,index=r['index'],orientation=-1)
        comp.append(dict(index=r['index'],true_peak_kNm=1.e3*float(r['R_peak_MNm']),
                        forward_MNm=r['true_peak_clock_MNm'],reflected_MNm=q['true_peak_clock_MNm'],
                        excess_Nm=(float(r['true_peak_clock_MNm'])-float(q['true_peak_clock_MNm']))*1.e6))
    v=col(comp,'excess_Nm')
    assert len(comp)==87 and max(abs(v))>10
    for i,co,m in [(v>.01,BLUE,'o'),(v<-.01,PLUM,'s'),(abs(v)<=.01,GREY,'D')]:
        dots(b,col(comp,'true_peak_kNm')[i],v[i],co,m,co==PLUM,4.1,zorder=3)
    ref(b,0,INK,ls=':')
    axes(b,'True reaction peak (kN m)','Peak difference (N m)',[6,6.2,6.4,6.6,6.8],[-10,-5,0,5,10],
         (5.88,6.91),(-12,12))
    above(b,[sample('Forward',BLUE),sample('Reflected',PLUM,'s',True),sample('Near tie',GREY,'D')])
    p.data('b_difference',comp)
    mat=p.csv('matlab/channels')
    n=28*col(mat,'mesh')
    for name,co,m,s in [('section',GOLD,'D',':'),('reaction',BLUE,'o','-.'),('paired_peak',RED,'^','-'),('test_peak',PLUM,'s','--')]:
        curve(c,n,col(mat,name+'_error_MNm')*1.e6,co,m,s,open=(name!='paired_peak'),size=4.45)
    axes(c,'Beam elements','Maximum error (N m)',n,xr=(24,116),yr=(.011,39))
    logscale(c,[.02,.05,.1,.3,1,3,10,30])
    above(c,[key('Section',GOLD,'D',':',open=True),key('Reaction',BLUE,'o','-.',open=True),
             key('Pair',RED,'^'),key('Trial',PLUM,'s','--',open=True)],handlelength=1.04,columnspacing=.54)
    clear=(col(mat,'min_high_MNm')-1.1)*1.e6
    limit=(min(col(loads,'true_peak_clock_MNm'))-1.1)*1.e6
    ref(d,0,INK,ls=':');ref(d,limit,TEAL,ls='--')
    band(d,-15.,0.,FAWN)
    curve(d,n,clear,BLUE,'o','-',size=4.44)
    point(d,n[0],clear[0],RED,'X',5.2,zorder=5)
    axes(d,'Beam elements','Smallest excess (N m)',n,[-10,-5,0,5,10,15],(24,116),(-13,16))
    above(d,[key('FE',BLUE,'o'),key('Beam solution',TEAL,None,'--'),sample('Reversal',RED,'X')],
          columnspacing=.68,handlelength=1.03)
    p.data('a',z);p.data('a_classes',lines);p.data('b',loads);p.data('c',mat)
    p.data('d',[dict(elements=round(h),excess_Nm=v,reference_Nm=limit)for h,v in zip(n,clear)])
    p.finish()

def joint():
    p=Work('S119',379)
    a,b,c,d=p.layout(pad=(42,22,10,31))
    u=p.csv('angles/decisions')
    e=p.obj('angles/operation')['bounds']
    for r in u:
        lo,hi,truth=(float(r[x])for x in ('lower_MNm','upper_MNm','actual_MNm'))
        assert lo<=truth<=hi
        r.update(span_kNm=(hi-lo)*1.e3,distance_Nm=min(hi-truth,truth-lo)*1.e6,
                 unused_Nm=(.1-hi+lo)*1.e6)
    for k,(tag,co,m,s)in enumerate(PAL):
        q=select(u,design=tag)
        for i,l in enumerate(LENGTHS):
            w=select(q,ell_m=l)
            x=i+.2*(k-.5)
            v=col(w,'span_kNm')
            point(a,x,np.max(v),co,m,4.9,k>0)
    ref(a,100,INK,ls=':')
    axes(a,'Equivalent length (m)','Largest interval width (kN m)',yr=(0,107))
    cats(a,['7.5','10','22.5','30'])
    above(a,hand()+[key('Limit',INK,None,':')])
    use=select(u,ell_m=22.5)
    for k,(tag,co,m,t) in enumerate(PAL):
        for j,z in enumerate(['clock','continuous']):
            vals=np.sort(col(select(use,design=tag,target=z),'unused_Nm'))
            b.hlines(j+k*2,vals[0],vals[-1],lw=1.5,color=co)
            point(b,vals[0],j+k*2,co,m,4.9,k>0)
            b.plot([vals[-1]]*2,[j+k*2-.126,j+k*2+.126],color=co,lw=.94)
    ref(b,1e6*(.1-float(e['combined_width_MNm'])),INK,True,':')
    axes(b,'Unused width at 22.5 m (N m)','',xr=(8,415),yr=(3.53,-.53),grid='x')
    side(b,['Clock','Continuous']*2)
    b.set_xscale('log');standard(b,xt=[12,20,30,50,100,200,300])
    above(b,hand()+[key('Global floor',INK,None,':')],handlelength=1.1,columnspacing=.87)
    for k,(tag,co,m,t)in enumerate(PAL):
        vals=col(select(u,design=tag),'distance_Nm')
        vv=np.sort(vals);cum=np.arange(1,len(vv)+1)*100/len(vv)
        c.step(vv,cum,where='post',color=co,lw=1.1,ls='-'if not k else'--')
        j=[0,1,3,7,15,31,63,127,191,263]
        dots(c,vv[j],cum[j],co,m,k>0,3.7)
    axes(c,'Distance to nearer endpoint (N m)','Cumulative share (%)',yt=[0,20,40,60,80,100],
         xr=(.15,75000),yr=(-4,105))
    c.set_xscale('log');standard(c,xt=[.2,1,10,100,1000,10000])
    above(c,[key('25 ms',TEAL,'o'),key('50 ms',PLUM,'s','--',open=True)])
    pair=select(use,target='continuous',design='eleven')
    pair=[q.copy()for q in pair if q['world']!='0']
    assert len(pair)==6
    for i,name in enumerate(['low','defer','high']):
        minus=single(pair,action=name,world=-1);plus=single(pair,action=name,world=1)
        assert minus['lower_MNm']==plus['lower_MNm'] and minus['upper_MNm']==plus['upper_MNm']
        for j,(r,co,marker)in enumerate([(minus,TEAL,'s'),(plus,PLUM,'o')]):
            boundary=(.9 if not i else 1.)+.1*j
            edge='upper_MNm'if j else 'lower_MNm'
            shown=(float(r[edge])-boundary)*1.e6
            actual=(float(r['actual_MNm'])-boundary)*1.e6
            r.update(boundary=boundary,excess_Nm=actual,endpoint_Nm=shown)
            x=i+(j-.5)*.24
            solid(d,[x,x],[shown,actual],co,lw=1.12)
            solid(d,[x-.048,x+.048],[shown,shown],co,lw=.82)
            point(d,x,actual,co,marker,4.88,j>0,zorder=4)
    ref(d,0,INK,ls=':')
    axes(d,'Decision for the shared record','Offset from boundary (N m)',yr=(-100,785))
    d.set_yscale('symlog',linthresh=2,linscale=.85)
    standard(d,yt=[-50,-10,-2,0,2,10,50,500])
    cats(d,['Low','Defer','High'])
    above(d,[sample('Negative',TEAL,'s'),sample('Positive',PLUM,'o',True),key('Boundary',INK,None,':')],
         columnspacing=.84,handlelength=1.05)
    p.data('a',u);p.data('b',use);p.data('b_floor',[e])
    p.data('c',[{k:r[k]for k in ['case','world','ell_m','target','design','distance_Nm']}for r in u])
    p.data('d',pair);p.finish()

def phase_map():
    p=Work('S120',388);a,b,c,d=p.layout(pad=(43,22,10,31))
    u=p.csv('radii/profiles')
    mt=select(u,section_n=10,reaction_design='26',section_offset=0)

    mt=mt[:260]
    x=col(mt,'phase')
    m=5e-9*col(mt,'section')
    r=5e-9*col(mt,'reaction')
    y0=m-min(m);y1=r-min(r)
    solid(a,x,y0,TEAL)
    solid(a,x,y1,PLUM,'--',.83)
    axes(a,'Phase (ticks)','Rise above minimum (kN m)',[0,50,100,150,200,250],[0,.2,.4,.6,.8,1],
         (-1,260),(-.04,1.08))
    above(a,[key('Section, 10',TEAL),key('Reaction, 26',PLUM,None,'--')])
    solid(b,x,m+r,INK,'-',.93)
    ref(b,50,RED,ls=':')
    imax=np.flatnonzero(m+r==max(m+r))
    dots(b,x[imax],(m+r)[imax],BLUE,'D',False,4.38)
    axes(b,'Phase (ticks)','Joint radius (kN m)',[0,50,100,150,200,250],[48.5,49,49.5,50],
         (-1,260),(48.34,50.09))
    above(b,[key('10 + 26',INK),sample('Largest',BLUE,'D'),key('Limit',RED,None,':')],handlelength=1.26)
    block=select(u,section_n=52,reaction_design='eleven')
    tab=[]
    for j,(offset,cc,mr,ls)in enumerate([(0,RED,'s','--'),(9,TEAL,'o','-')]):
        v=[z for z in select(block,section_offset=offset)if 241<=int(z['phase'])<=249]
        z=5.e-6*(col(v,'total')-1.e10)
        curve(c,col(v,'phase'),z,cc,mr,ls,open=not j,size=4.2)
        tab.extend(v)
    ref(c,0,INK,ls=':')
    axes(c,'Phase (ticks)','Excess radius (N m)',range(241,250,2),xr=(240.7,249.3))
    c.set_ylim(min(5.e-6*(col(tab,'total')-1.e10))-6,17)
    above(c,[key('0 ms',RED,'s','--',open=True),key('450 ms',TEAL,'o'),key('Limit',INK,None,':')])


    q=select(p.csv('tight/diameters'),section_n=52,reaction_design='eleven')
    for target,cc,mr,ls in [('continuous',PLUM,'s','--'),('clock',BLUE,'o','-')]:
        sub=by(select(q,target=target),'offset')
        v=(col(sub,'computed_gap_MNm')-.1)*1.e6
        curve(d,col(sub,'offset')*50,v,cc,mr,ls,size=4.98 if mr=='s'else 3.5,open=(mr=='s'))
    ref(d,0,INK,ls=':')
    axes(d,'Section offset (ms)','Excess peak separation (N m)',[0,100,200,300,400,450],[-10,0,10,20,30],(-17,467),(-13.8,30.8))
    above(d,[key('Continuous',PLUM,'s','--',open=True),key('Clock',BLUE,'o'),key('Limit',INK,None,':')],columnspacing=.85,handlelength=1.1)
    p.data('a',[dict(**row,M_delta_kNm=y0[i],R_delta_kNm=y1[i])for i,row in enumerate(mt)])
    p.data('b',mt);p.data('c',tab);p.data('d',q);p.finish()

def tight():
    p=Work('S121',383)
    a,b,c,d=p.layout(pad=(43,22,10,31))
    q=p.csv('tight/peaks');assert len(q)==1842
    sub=single(q,section_n=40,reaction_design='13')
    stats=[]
    for t in q:
        stats.append(dict(section=t['section_n'],reaction=t['reaction_design'],offset=t['offset'],
                 min_Nm=max(0,(int(t['lower'])-int(t['clock_high']))*5e-6),
                 max_Nm=(int(t['upper'])-int(t['clock_low']))*5e-6,
                 band_Nm=(int(t['upper'])-int(t['lower']))*5e-6))
    order=by(stats,'max_Nm')
    e=col(order,'max_Nm')
    x=np.arange(1,len(e)+1)

    solid(a,x,e,BLUE)
    v=next(i for i,z in enumerate(order)if z['section']=='40' and z['reaction']=='13')
    point(a,x[v],e[v],RED,'D',5.1,False,zorder=5)
    axes(a,'Schedule rank','Intersample rise (N m)',[1,400,800,1200,1600,1842],[0,1,2,3,4,5],(-24,1870),(-.15,5))
    above(a,[key('Upper bound',BLUE),sample('40 + 13',RED,'D')])
    u=select(p.csv('radii/profiles'),section_n=40,reaction_design='13')
    t=[z for z in u if z['grid']=='2080'and 282<=int(z['phase'])<=288]
    vals=5.e-6*(col(t,'total')-1.e10)
    x=col(t,'phase')/4.
    curve(b,x,vals,GREY,'o','-',open=True,size=4.)
    i=np.mod(x,1.)==0
    dots(b,x[i],vals[i],BLUE,'s',False,4.35,zorder=4)
    high=520.*int(sub['phase'])/int(sub['grid'])
    point(b,high,5.e-6*(int(sub['lower'])-1.e10),RED,'D',4.9,zorder=5)
    ref(b,0,INK,ls=':')
    axes(b,'Phase (ticks)','Excess radius (N m)',[70.5,71,71.5,72],[-8,-6,-4,-2,0],(70.42,72.08),(-9.9,1.21))
    above(b,[sample('Refined',GREY,'o',True),sample('Clock',BLUE,'s'),sample('Witness',RED,'D')],columnspacing=.85)
    pair=select(p.csv('tight/loads'),target='continuous',section_n=40,reaction_design='13')
    assert len(pair)==2
    for j,(ax,side,cc,m,label0)in enumerate([(c,-1,TEAL,'s','Negative'),(d,1,PLUM,'o','Positive')]):
        v=single(pair,world=side)
        u=complex(float(v['new1r']),float(v['new1i']))
        z=complex(float(v['new2r']),float(v['new2i']))
        phase=np.sort(np.r_[np.linspace(high-.27,high+.26,401),high,71.])
        w=np.exp(2j*np.pi*phase/520.)
        y=(abs(np.real(u*w+z*w*w))-(1+.1*j))*1.e6
        exact=float(v['continuous_MNm']);sampled=float(v['sampled_MNm'])
        assert abs(max(y)-1e6*(exact-1-.1*j))<.001
        assert abs(y[phase==71.].item()-(sampled-1-.1*j)*1e6)<.001
        solid(ax,phase,y,cc,'-'if j else'--',1.25)
        point(ax,71,1e6*(sampled-1-.1*j),BLUE,'D',4.44,True,zorder=4)
        h=int(np.argmax(y))
        point(ax,phase[h],y[h],cc,m,4.5,j==1,zorder=5)
        ref(ax,0,INK,ls=':')
        axes(ax,'Phase (ticks)','Offset from '+('1.1'if j else'1')+' MN m (N m)',[71,71.1,71.2,71.3,71.4],
               [-20,-15,-10,-5,0],(70.918,71.475),(-23.5,3.4))
        ax.set_yscale('symlog',linthresh=.2,linscale=.73)
        standard(ax,yt=[-20,-5,-1,-.2,0,.2,1])
        ax.set_ylim(-25,1.15)
        above(ax,[key(label0,cc,m,'-'if j else'--',open=j==1),sample('Clock',BLUE,'D',True),
               key('Limit',INK,None,':')],columnspacing=.8,handlelength=1.2)
        tag='cd'[j]
        p.data(tag,[dict(phase_ticks=i,excess_Nm=k)for i,k in zip(phase,y)])
        p.data(tag+'_inputs',[v])
    p.data('a',[dict(rank=i+1,**r)for i,r in enumerate(order)])
    p.data('b',t);p.data('b_refined',[sub]);p.finish()

def taps(ax,rows,limit,channel,unit):
    u=[r for r in rows if int(r['phase'])<limit and r['length_m']==channel]
    order=seq(u,'chronological_index',int)
    rowshade(ax,len(order))
    x=col(u,'phase',int)
    y=np.array([order.index(int(r['chronological_index']))for r in u])
    w=col(u,'coefficient_numerator')/col(u,'denominator')
    leg=[]
    sz=3.6 if limit>26 else 6.7
    for sgn,cc,m in [(1,BLUE,'o'),(-1,RED,'v')]:
        mask=sgn*w>0
        ax.scatter(x[mask],y[mask],s=(sz**2)*np.sqrt(abs(w[mask])/unit),color=cc,marker=m,lw=.24,zorder=4)
        leg.append(sample(('+'if sgn>0 else'−')+str(unit),cc,m,ms=sz))
    above(ax,leg)
    axes(ax,'Phase (ticks)','Reading index',range(0,limit,10 if limit>26 else 3),
         xr=(-.98,limit-.02),grid=None)
    side(ax,order)
    return u

def direct():
    p=Work('S122',370)
    a,b,c,d=p.layout(pad=(42,22,10,31))
    rows=p.csv('decision/weights')
    p.data('a',taps(a,rows,52,'0',1))
    p.data('b',taps(b,rows,20,'22.5',4))
    z=select(p.csv('decision/decisions'),target='continuous',world=0)
    assert len(z)==4160
    metrics=[]
    for j,L in enumerate(LENGTHS):
        t=select(z,ell_m='%g'%L)
        assert len(t)==1040
        w=(col(t,'upper_MNm')-col(t,'lower_MNm'))*1000
        def outer(ell):
            return max(1.e3*int(v["error_numerator"])/int(v["error_denominator"])for v in rows if v["length_m"]==ell)
        baseline=2*(outer('0')+outer('%g'%L))
        assert np.all(w<100)
        metrics.append(dict(length_m=L,minimum=min(w),median=np.median(w),maximum=max(w),reference_kNm=baseline))
        w=w-baseline
        c.plot([j,j],[min(w),max(w)],color=INK,ls='-',lw=1.25)
        c.plot([j,j],[min(w),max(w)],color=INK,ls='None',marker='_',ms=8)
        point(c,j,np.median(w),BLUE,'D',4.6)
    ref(c,0,GREY,ls=':')
    axes(c,'Equivalent length (m)','Width difference (kN m)',yt=[-2.5,-2,-1.5,-1,-.5,0,.5],yr=(-2.95,.58))
    cats(c,['%g'%L for L in LENGTHS])
    above(c,[key('Range',INK,'_'),sample('Median',BLUE,'D'),key('Reference',GREY,None,':')])
    groups=[('Uniform',BLUE,'o','-'),('Signs',PLUM,'s','--'),('Zero',TEAL,'D',':'),('Cycle',GOLD,'^','-.')]
    leg=[];res=[]
    q=select(z,ell_m='22.5')
    for j,(name,cc,m,s)in enumerate(groups):
        u=[r for r in q if (int(r['index'])-2)%4==j]
        v=abs(col(u,'peak')-col(u,'projected_peak_MNm'))*1000
        assert len(u)==260 and min(v)>0
        step_cdf(d,v,cc,m,s)
        leg.append(key(name,cc,m,s,open=s!='-'))
        res.extend(dict(record=r['index'],noise=name,absolute_error_kNm=t)for r,t in zip(u,v))
    axes(d,'Absolute peak error (kN m)','Cumulative share (%)',yt=range(0,101,20),xr=(1e-7,112),yr=(-3,104))
    loglevels(d,[-7,-5,-3,-1,0,1,2],'x')
    above(d,leg,columnspacing=.65,handlelength=1.3)
    p.data('c',metrics);p.data('c_cases',z)
    p.data('d',res);p.finish()


def linear():
    p=Work('S123',377)
    a,b,c,d=p.layout(pad=(43,22,10,31))
    u=select(p.csv('reduction/kernel'),length_m=22.5)
    levels=select(p.csv('reduction/levels'),length_m=22.5)
    G=single(levels,target='grid')
    L=float(G['floating_check'])
    x=col(u,'phase')
    y=abs((col(u,'first')+col(u,'last'))*.5)
    assert abs(np.mean(y)-L)<1.e-11 and float(G['lower'])<=L<=float(G['upper'])
    a.fill_between(x,0,y,facecolor=PALE)
    solid(a,x,y,BLUE)
    ref(a,L,RED,ls='--')
    roots=select(p.csv('reduction/roots'),length_m=22.5)
    ticks=520.*col(roots,'first')/col(roots,'n')
    dots(a,ticks,np.zeros_like(ticks),INK,'D',True,3.65)
    axes(a,'Phase (ticks)','Kernel magnitude',[0,130,260,390,520],[0,4,8,12,16],(-9,529),(-.69,18.65))
    above(a,[key('Magnitude',BLUE),key('Mean',RED,None,'--'),sample('Zeros',INK,'D',True)])
    q=select(p.csv('reduction/uniform'),length_m=22.5)
    x=col(q,'n')
    dots(b,x,col(q,'upper'),TEAL,'o',True,4.8,zorder=4)
    ref(b,L,RED,ls='--')
    point(b,520,L,INK,'D',3.6,False,zorder=5)
    axes(b,'Equally spaced readings','Reaction gain',yt=[11,11.3,11.6,11.9,12.2],xr=(4.1,620),yr=(10.94,12.43))
    b.set_xscale('log')
    standard(b,xt=[5,8,13,26,52,104,260,520])
    above(b,[sample('Four terms',TEAL,'o',True),key('Minimum',RED,None,'--'),sample('All ticks',INK,'D')],columnspacing=.82)
    t=select(p.csv('reduction/averaging'),length_m=22.5)
    leg=[]
    for s,cc,m,ls in [(0,BLUE,'o','-'),(.1,PLUM,'s','--'),(2,TEAL,'^','-.')]:
        sub=select(t,scale=s)
        assert len(sub)==108
        step_cdf(c,col(sub,'clock_value'),cc,m,ls)
        leg.append(key('%g'%s,cc,m,ls,open=s!=0))
    ref(c,L,RED,True,'--')
    axes(c,'Reaction gain','Cumulative share (%)',yt=range(0,101,20),xr=(9,1060),yr=(-3.5,104.5))
    c.set_xscale('log');standard(c,xt=[10,20,50,100,200,500,1000])
    above(c,leg+[key('Grid floor',RED,None,'--')],columnspacing=.84,handlelength=1.35)
    u0=select(p.csv('reduction/lower'),target='continuous')
    s=by(p.csv('reduction/paired'),'rank')
    r=np.arange(5,10)
    lower=np.array([float(single(u0,rank=int(k))['lower'])for k in r])
    y=col(s,'upper')
    assert (lower<y).all()
    d.vlines(r,lower,y,color=BORDER,lw=1.25)
    dots(d,r-.059,lower,PLUM,'v',False,4.5,zorder=4)
    dots(d,r+.059,y,TEAL,'^',True,4.4,zorder=4)
    ref(d,10,BLUE,ls='--');ref(d,9,RED,ls=':')
    axes(d,'Stored reaction values','Reaction gain',r,[8.8,9,9.2,9.4,9.6,9.8,10,10.2],(4.63,9.37),(8.769,10.23))
    above(d,[sample('Lower',PLUM,'v'),sample('Paired',TEAL,'^',True),key('Exact',BLUE,None,'--'),key('Noisy',RED,None,':')],columnspacing=.66,handlelength=1.17)
    p.data('a',u);p.data('a_roots',roots);p.data('a_levels',levels);p.data('b',q)
    p.data('c',t);p.data('d',s);p.data('d_lower',u0);p.finish()

def extra():
    p=Work('S124',376);a,b,c,d=p.layout(pad=(45,22,10,32))
    u=p.csv('alias/conflicts')
    assert len(u)==35
    x=.05*col(u,'tick');y=1.e3*col(u,'reaction_error')
    for i in [.5,1.45]:
        band(a,i-.023,i+.073,MINT,True)
    dots(a,x,y,PLUM,'s',True,3.8)
    ref(a,5,RED,ls=':')
    point(a,1.,0.,INK,'D',4.5,zorder=4)
    axes(a,'Second reading in cycle (s)','Reaction error (kN m)',[0,.5,1,1.5,2],range(6),(-.02,2.02),(-.23,5.37))
    above(a,[sample('Conflict',PLUM,'s',True),swatch('Admit',MINT,TEAL),sample('1 Hz',INK,'D'),key('Limit',RED,None,':')],
          columnspacing=.8,handlelength=1.2)
    q=p.csv('alias/limits')
    z=select(q,target='continuous')
    x=np.arange(4)
    v=mid(z,'critical_lower_kNm','critical_upper_kNm')
    assert len(z)==4
    for i,k in enumerate(v):
        b.plot([i,i],[0,k],lw=1.7,color=EDGE)
        point(b,i,k,PLUM,'s',5,zorder=4)
        label(b,i,k+.43,'%.4f'%k,INK,ha='center',sz=8.1)
    axes(b,'Section and reaction bounds (kN m)','Critical amplitude (kN m)',yt=range(7),yr=(-.1,6.55))
    cats(b,[r['xi_kNm']+' + '+r['eta_kNm']for r in z])
    above(b,[sample('Continuous target at 1 Hz',PLUM,'s')])
    raw=select(p.csv('alias/decisions'),ell_m=22.5,target='continuous')
    r=[]
    for t in raw:
        start=int(t['first']);stop=int(t['second']);gap=stop-start
        width=(float(t['upper_MNm'])-float(t['lower_MNm']))*1000
        r.append(dict(t,origin=start if gap<20 else stop,gap_ticks=min(gap,40-gap),width_kNm=width))
    assert len(r)==240 and max(col(r,'width_kNm'))<100
    for j,(color,m)in enumerate([(TEAL,'o'),(PLUM,'s')]):
        part=select(r,gap_ticks=j+10)
        assert len(part)==120
        x=np.arange(40)
        val=np.array([col(select(part,origin=int(k)),'width_kNm')for k in x])
        assert val.shape==(40,3)
        offs=x*.05+(j-.5)*.022
        c.vlines(offs,val.min(axis=1),val.max(axis=1),lw=.8,color=color)
        dots(c,offs,np.median(val,axis=1),color,m,j>0,2.7,zorder=3)
    ref(c,100,RED,ls=':')
    axes(c,'Origin of short gap (s)','Interval width (kN m)',[0,.5,1,1.5,2],[98,98.5,99,99.5,100],
         (-.068,2.025),(97.91,100.12))
    above(c,[sample('0.50 s',TEAL),sample('0.55 s',PLUM,'s',True),key('Limit',RED,None,':')])
    w=p.csv('matlab/alias')
    x=col(w,'mesh')*28
    leg=[]
    for field,name,co,m,s,off in [('M','Section',TEAL,'o','-',-1.1),('R','Reaction',PLUM,'s','--',1.1),
                     ('paired','Pair',BLUE,'v',':',-1.1),('rule','Rule',RED,'^','-.',1.1)]:
        y=col(w,field+'_error_MNm')*1.e6
        curve(d,x+off,y,co,m,s,open=s in ('--','-.'),size=3.8)
        leg.append(key(name,co,m,s,open=s in ('--','-.')))
    axes(d,'Beam elements','Maximum difference (N m)',x,xr=(20,120),yr=(.012,53))
    logscale(d,[.02,.1,.5,2,10,40])
    above(d,leg,columnspacing=.6,handlelength=1.07)
    p.data('a',u);p.data('b',q);p.data('c',r);p.data('d',w);p.finish()
if __name__=='__main__':main({'S118':meshes,'S119':joint,'S120':phase_map,'S121':tight,'S122':direct,'S123':linear,'S124':extra})


