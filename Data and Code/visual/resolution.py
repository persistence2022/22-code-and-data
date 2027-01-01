from panel import *
def phasors():
    p=Work(28,342)
    a,b,c,d=p.layout(pad=(39,23,10,31))
    t=p.csv('phase/tone_series');z=p.csv('phase/length_scan');e=p.csv('phase/damping')
    z=select(z,family='W3');e=select(e,family='W3')
    q=[r for r in t if r['family']=='W3'and float(r['t_s'])<=6.25]
    R=[select(q,sign=k)for k in (1,-1)]
    X=col(R[0],'t_s')
    np.testing.assert_array_equal(X,col(R[1],'t_s'))
    np.testing.assert_array_equal(col(R[0],'M_MNm'),col(R[1],'M_MNm'))
    y=col(R[0],'M_MNm')
    solid(a,X,y,INK,lw=.94)
    zone(b)
    for r,(co,m,s),k in zip(R,DUAL,('positive_MNm','negative_MNm')):
        solid(a,X,col(r,'R_MNm'),co,s)
        solid(b,X,abs(col(r,'changed_MNm')),co,s)
        solid(c,col(z,'ell_m'),col(z,k),co,s)
        curve(d,col(e,'damping_factor'),col(e,'peak_'+('plus'if co==PLUM else'minus')+'_MNm'),co,m,s,open=s!='-')
    for u in a,b:axes(u,'Time (s)','Moment (MN m)'if u==a else'Absolute moment (MN m)',np.arange(7),xr=(-.05,6.31))
    a.set_ylim(-1.39,1.39);a.set_yticks([-1,-.5,0,.5,1])
    b.set_ylim(-.05,1.28);b.set_yticks([0,.3,.6,.9,1.1])
    point(a,0,.45,INK,'o',4.4,True,clip_on=False,zorder=5)
    a.set_xlim(-.12,6.31)
    handles=[key('Positive',PLUM),key('Negative',TEAL,None,'--')]
    above(a,[key('Section',INK),*handles,sample('Read',INK,'o',True)],x=.485,columnspacing=.75,handlelength=1.16)
    above(b,[key('Positive',PLUM),key('Negative',TEAL,None,'--'),swatch('Band',LIGHT,BORDER)])
    zone(c);zone(d)
    ref(c,22.5,INK,True,':')
    axes(c,'Equivalent length (m)','Peak moment (MN m)',[0,10,22.5,30,40],[0,1,2,3,4,5],(-.4,40.5),(-.13,5.15))
    above(c,[key('Positive',PLUM),key('Negative',TEAL,None,'--'),key('22.5 m',INK,None,':')])
    axes(d,'Damping multiplier','Peak moment (MN m)',[0,.5,1,1.5,2,2.5,3],[0,.3,.6,.9,1.1,1.4],(-.06,3.07),(-.04,1.50))
    above(d,[key('Positive',PLUM,'o'),key('Negative',TEAL,'s','--',open=True),swatch('Band',LIGHT,BORDER)])
    p.data('a',[dict(t_s=x,old_section_MNm=m,positive_R_MNm=a0,negative_R_MNm=b0)for x,m,a0,b0 in zip(X,y,col(R[0],'R_MNm'),col(R[1],'R_MNm'))])
    p.data('b',[dict(sign=r['sign'],t_s=r['t_s'],absolute_MNm=abs(float(r['changed_MNm'])))for r in q])
    p.data('c',z);p.data('d',e);p.finish()
def adaptive():
    p=Work(29,360)
    a,b,c,d=p.layout(pad=(40,23,10,32))

    r=select(p.csv('phase/null_series'),first_tick=104,second_tick=208)
    q=[v for v in r if float(v['t_s'])<=13]
    x=col(q,'t_s');j=col(q,'sampled',int)>0
    for ax in a,b:
        z=x[j]
        for xx in z:ref(ax,xx,BORDER,True,':')
        axes(ax,'Time (s)',None,[0,2.6,5.2,7.8,10.4,13],xr=(-.38,13.22))
    solid(a,x,1000*col(q,'R_MNm'),PLUM)
    solid(a,x,-1000*col(q,'R_MNm'),TEAL,'--')
    dots(a,x[j],1000*col(q,'R_MNm')[j],INK,'o',True,size=4.8,zorder=6)
    axes(a,None,'Base moment (kN m)',yt=[-100,-50,0,50,100],yr=(-122,122))
    zone(b)
    solid(b,x,abs(col(q,'plus_MNm')),PLUM)
    solid(b,x,abs(col(q,'minus_MNm')),TEAL,'--')
    axes(b,None,'Absolute moment (MN m)',yt=[0,.3,.6,.9,1.1],yr=(-.055,1.29))
    for u,h in [(a,sample('Read',INK,'o',True)),(b,swatch('Band',LIGHT,BORDER))]:
        above(u,[key('Original',PLUM),key('Opposite',TEAL,None,'--'),h])
    p.data('a',q);p.data('b',[dict(t_s=v['t_s'],old_MNm=v['M_MNm'],plus_MNm=abs(float(v['plus_MNm'])),minus_MNm=abs(float(v['minus_MNm'])))for v in q])
    t=p.csv('phase/three_clock')
    assert len(t)==math.comb(519,2)
    rows=[]
    for u in (c,d):
        above(u,[key('%g m'%l,co,m,sty,open=i==1) for i,(l,(co,m,sty))in enumerate(zip(LENGTHS[2:],SUP[2:]))])
    for i,(ell,(co,m,sty)) in enumerate(zip(LENGTHS[2:],SUP[2:])):
        rz=select(t,ell_m=ell)
        x=col(rz,'margin_MNm')*1.e3
        y=col(rz,'load_norm')

        for u,vals in [(c,x),(d,y)]:
            ranks=np.arange(0,1001);ii=(ranks*(len(vals)-1))//1000
            ordered=np.sort(vals)[ii]
            solid(u,ordered,ranks/10,co,sty)
            k=np.arange(42+43*i,1000,124)
            dots(u,ordered[k],ranks[k]/10,co,m,open=i==1,size=3.7)
        rows.extend([dict(ell_m=ell,total=len(rz),rank=int(k+1),percentile=r/10.,margin_kNm=t0,norm=n0)
            for r,k,t0,n0 in zip(ranks,ii,np.sort(x)[ii],np.sort(y)[ii])])
    axes(c,'Boundary clearance (kN m)','Query pairs (%)',[0,150,300,450,600],[0,25,50,75,100],(-10,675),(-3,103))
    axes(d,'Larger load norm','Query pairs (%)',[.90,.91,.92,.93,.94],[0,25,50,75,100],(.894,.942),(-3,103))
    p.data('c',[{k:t[k]for k in ('ell_m','total','rank','percentile','margin_kNm')}for t in rows])
    p.data('d',[{k:t[k]for k in ('ell_m','total','rank','percentile','norm')}for t in rows])
    p.finish()
def envelope():
    p=Work(30,454)
    a,b,c,d,e,f=[p.at(chr(97+i),256*(i%2),[0,166,332][i//2],254.,166. if i<4 else 122.,(41,23,11,32)) for i in range(6)]
    rr=p.csv('range/grid')
    ext=p.csv('range/extrema')
    T={v['quantity']:float(v['lower'])for v in ext}
    x=col(rr,'ell_m');h1=col(rr,'H1');h2=col(rr,'H2')
    l,r=[T['impossible_'+k+'_m']for k in ('left','right')]
    L=T['worst_length_m']
    axes(a,'Equivalent length (m)','Transfer magnitude',[7.5,10,15,20,22.5,25,30],xr=(6.9,30.55),yr=(.018,14))
    logy(a,[.02,.05,.1,.2,.5,1,2,5,10])
    solid(a,x,h1,BLUE,'--')
    solid(a,x,h2,PLUM)
    for v in LENGTHS:
        k=np.argmin(abs(x-v));assert abs(x[k]-v)<1.e-12
        point(a,v,h1[k],BLUE,'o',open=True);point(a,v,h2[k],PLUM,'s')
    above(a,[key('First harmonic',BLUE,'o','--',open=True),key('Second harmonic',PLUM,'s')])
    band(b,l,r,FAWN,True)
    ref(b,5,GREY,False,'--')
    y=1000*col(rr,'full_break_MNm')
    solid(b,x,y,PLUM)
    point(b,L,1000*T['critical_all_MNm'],PLUM,'s',4.)
    point(b,22.5,1000*T['critical_four_MNm'],PLUM,'o',4.4)
    axes(b,'Equivalent length (m)','Critical error (kN m)',[22.5,23,23.5,24,24.5,25],[4.9,5.1,5.3,5.5,5.7,5.9],(22.38,25.05),(4.82,5.96))
    above(b,[key('Limit',PLUM),key('5 kN m',GREY,None,'--'),swatch('Conflict',FAWN,RED)])
    r0=p.csv('range/interior')
    pos=by(select(r0,sign=1),'ell_m');neg=by(select(r0,sign=-1),'ell_m')
    assert len(pos)==5
    z=col(pos,'ell_m')
    from_order=np.array([0,1,2,4,3])
    names=['7.5','10','22.5','30','23.709']
    zone(c)
    ref(c,1.1,GREY,False,'--',.6)
    band(c,3.5,4.5,FAWN,True,.2)
    for j,k in enumerate(from_order):
        h=float(pos[k]['peak_MNm']);t=float(neg[k]['peak_MNm'])
        c.plot([j-.093,j+.093],[h,t],color=BORDER,lw=1.)
        point(c,j-.093,h,PLUM,'o',4.45)
        point(c,j+.093,t,TEAL,'s',4.1,True)
    axes(c,'Equivalent length (m)','Peak moment (MN m)',yt=[.98,1,1.02,1.04,1.06,1.08,1.10],yr=(.974,1.117))
    cats(c,names)
    above(c,[sample('Positive',PLUM),sample('Negative',TEAL,'s',True),swatch('Interior',FAWN,RED)])
    q=p.csv('range/minimum');widths=[]
    for i,(scope,(txt,color,m,s))in enumerate(FAM.items()):
        for row in select(q,scope=scope):
            n=int(row['minimum']);left=float(row['start_inclusive_MNm'])*1.e3;right=float(row['stop_exclusive_MNm'])*1.e3
            v=n+((.15 if i==0 else -.15)if n<7 else 0)
            ax=d if n<7 else (e,f)[i]
            widths.append(dict(**row,axis=v))
            solid(ax,[max(3.34,left),right],[v,v],color,'-',1.64)
            point(ax,right,v,color,'o',4.7,True)
            if left:point(ax,left,v,color,'o',4.65)
            else:ax.plot(3.385,v,'<',color=color,ms=4.,clip_on=True)
    axes(d,'Reading error (kN m)','Minimum readings',[3.5,4,4.5,5],[4,5,6],(3.32,5.22),(3.5,6.5))
    above(d,[key('Four lengths',BLUE),key('Full range',PLUM),sample('Open',INK,'o',True)])
    for i,(ax,lo,hi,txt,colr)in enumerate([(e,5.14,5.38,'Four lengths',BLUE),(f,4.40,4.60,'Full range',PLUM)]):
        axes(ax,'Reading error (kN m)','Minimum readings',np.linspace(lo,hi,5),[7,8],(lo-.006,hi+.006),(6.65,8.35))
        above(ax,[key(txt,colr),sample('Closed',colr),sample('Open',colr,'o',True)])
    p.data('a',rr);p.data('b',[t for t in rr if 22.3<=float(t['ell_m'])<=25.1]);p.data('b_limits',ext)
    p.data('c',r0);p.data('d',[q for q in widths if int(q['minimum'])<7])
    for k,scope in [('e','four'),('f','all')]:
        p.data(k,[q for q in widths if int(q['minimum'])>=7 and q['scope']==scope])
    p.finish()
def clocks():
    p=Work(31,342)
    a,b,c,d=p.layout(pad=(40,23,10,31))
    z=p.csv('range/timing_grid');lim=p.csv('range/timing')
    for i,(scope,(name,cl,m,s))in enumerate(FAM.items()):
        ax,ax2=((a,c),(b,d))[i]
        arr=select(z,scope=scope)
        choose=[('complete','Continuous',INK,'-'),('six_long','Six',TEAL,'--'),('five','Five',GOLD,'-.'),('four','Four',GREY,':')]
        sec=[]
        for k,n,col0,ls in choose:
            t=select(arr,scheme=k)
            sec+=t
            solid(ax,col(t,'delta_ms'),col(t,'eta_low_MNm')*1.e3,col0,ls)
        axes(ax,'Timing error (ms)','Reading error (kN m)',np.arange(6)*10,xr=(-.2,50.2))
        ax.set_ylim(1.57,6.1);ax.set_yticks([2,3,4,5,6])
        note(ax,.97,.946,name,cl,ha='right',b=True)
        above(ax,[key(n,c0,None,ls)for k,n,c0,ls in choose],columnspacing=.8,handlelength=1.45)
        target=(.005,.0043)[i]
        pts=select(lim,scope=scope,eta_MNm=target)
        pts=[r for r in pts if r['scheme']in ('six','six_long','seven','eight','complete')]
        for r in pts:r['axis']=['six','six_long','seven','eight','complete'].index(r['scheme'])
        for r in pts:
            j=r['axis'];x=float(r['delta_ms_low'])
            k0=TEAL if j<4 else INK
            solid(ax2,[0,x],[j,j],k0,lw=1.2)
            point(ax2,x,j,k0,'o',4.5,True)
            label(ax2,x+.61,j,'%.3f'%x,sz=8.1)
        rowshade(ax2,5)
        ax2.grid(False)
        axes(ax2,'Timing error (ms)',None,[0,5,10,15,20],xr=(-.25,26),grid=None)
        side(ax2,['Short','Long','Seven','Eight','Full'])
        above(ax2,[key('Sufficient',TEAL,'o',open=True),key('Sharp',INK,'o',open=True)])
        note(ax2,.97,.916,('%g'%(target*1e3))+' kN m',cl,ha='right',b=True)
        p.data('ab'[i],sec);p.data('cd'[i],pts)
    p.finish()
if __name__=='__main__':main({'28':phasors,'29':adaptive,'30':envelope,'31':clocks})

