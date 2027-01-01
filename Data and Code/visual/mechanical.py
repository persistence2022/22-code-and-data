from panel import *
def beam():
    p=Work('S103',354)
    a,b,c,d=p.layout(pad=(42,22,11,32))
    q=p.csv('beam/convergence');q1=p.csv('beam/order');z=p.csv('beam/transfers')
    methods=[('double_discrete','Modal',RED,'^','-.'),('double_common','Fixed',BLUE,'o','--'),('hp_common','38 digits',TEAL,'s','-')]
    for j,(ax,k)in enumerate([(a,'M')]):
        out=[]
        for solver,title,cl,m,ls in methods:
            v=select(q,solver=solver);pts=[]
            for n in seq(v,'elements',int):
                w=select(v,elements=n);assert len(w)==50
                x=max(w,key=lambda r:float(r['err_'+k]))
                pts.append(dict(solver=solver,elements=n,maximum=x['err_'+k],f_Hz=x['f_Hz'],ell_m=x['ell_m']))
            curve(ax,np.log2(col(pts,'elements')/44.),col(pts,'maximum'),cl,m,ls,open=solver!='hp_common',size=4.7)
            out.extend(pts)
        p.data('ab'[j],out)
        loglevels(ax,range(-10,-4))
        axes(ax,'Hermite elements','Maximum section error',xr=(-.18,3.2),yr=(1.7e-10,2.e-5))
        xlabels(ax,[44,88,176,352]);above(ax,[key(n,c0,m0,s0,open=i<2)for i,(_,n,c0,m0,s0)in enumerate(methods)],columnspacing=.85)
    detail=[]
    for i,(which,title,cl,m) in enumerate([('double_common','Double',BLUE,'o'),('hp_common','38 digits',TEAL,'s')]):
        vv=select(q,solver=which,elements=176)
        rows=[]
        for t in vv:
            trx=single(z,f_Hz=float(t['f_Hz']),ell_m=float(t['ell_m']))
            rows.append(dict(**t,denominator=trx['denominator']))
        detail.extend(rows)
        dots(b,col(rows,'denominator'),col(rows,'err_R'),cl,m,i==0,size=3.55)
    axes(b,'Feedback denominator magnitude','Base error at 176 elements',xr=(.075,5.68),yr=(1.e-11,3.2e-7))
    b.set_xscale('log');standard(b,xt=[.1,.2,.5,1,2,5])
    loglevels(b,[-11,-10,-9,-8,-7])
    above(b,[sample('Double',BLUE,'o',True),sample('38 digits',TEAL,'s')])
    p.data('b',detail)
    for i,(k,cl,m)in enumerate([('p124',BLUE,'o'),('p248',TEAL,'s')]):
        u=sorted(col(q1,k));y=(np.arange(len(u))+.5)
        solid(c,u,y,cl,'--'if i else'-')
        dots(c,u[5::11],y[5::11],cl,m,open=i>0)
    axes(c,'Observed convergence order','Transfer rows (%)',[3.92,3.94,3.96,3.98,4.],[0,25,50,75,100],(3.916,4.004),(-3,103))
    ref(c,4.,GREY,True,':')
    above(c,[key('44 to 176',BLUE,'o'),key('88 to 352',TEAL,'s','--',open=True),key('Order 4',GREY,None,':')])
    p.data('c',q1)
    notes=[]
    for row in z:
        notes.append(dict(frequency=float(row['f_Hz']),length=float(row['ell_m']),closure=float(row['port_relative']),
                          equilibrium=float(row['boundary_residual'])))
    for i,k in enumerate(('closure','equilibrium')):
        cl,m,s=[(PLUM,'s','-'),(GOLD,'D','--')][i]
        val=np.sort(col(notes,k))
        x=np.arange(1,51)
        solid(d,x,val,cl,s);dots(d,x[3::5],val[3::5],cl,m,open=i>0)
    loglevels(d,[-21,-19,-17,-15,-13])
    axes(d,'Rank among 50 cases','Relative error',[1,10,20,30,40,50],xr=(-.1,51))
    above(d,[key('Transfer identity',PLUM,'s'),key('Boundary solve',GOLD,'D','--',open=True)])
    p.data('d',notes);p.finish()
def choices():
    p=Work('S104',349)
    a,b,c,d=p.layout(pad=(40,23,10,31))
    base=select(p.csv('phase/cost_map'),ell_m=22.5)
    scan=p.csv('phase/single')
    for i,(family,(co,m,sty))in enumerate(BASIS.items()):
        t=select(base,family=family)
        curve(a,col(t,'f_Hz'),col(t,'maximum_norm'),co,m,sty,open=i==1)
        s=select(scan,family=family)
        for k,sgn in enumerate([1,-1]):
            v=select(s,sign=sgn)
            q=col(v,'continuous_MNm');u=np.arange(4)+(-.12 if i==0 else .12)
            for j,_ in enumerate(v):
                if not k:
                    low=float(select(s,sign=-1)[j]['continuous_MNm'])
                    solid(b,[u[j],u[j]],[q[j],low],BORDER,lw=1.05)
            dots(b,u,q,co,m,open=k==1,size=4.6)
    ref(a,1.,GREY,False,'--')
    axes(a,'Frequency (Hz)','Larger load norm',[.08,.16,.24,.32,.44,.60],[.5,1,1.5,2,2.5,3,3.5],(.06,.62),(.48,3.54))
    above(a,[key(n,*t,open=n=='W3')for n,t in BASIS.items()]+[key('Limit',GREY,None,'--')])
    zone(b);cats(b,[7.5,10,22.5,30])
    axes(b,'Equivalent length (m)','Peak moment (MN m)',yt=[0,.5,1,1.5,2],yr=(0.,2.17))
    above(b,[sample('P4',BLUE,'o'),sample('W3',RED,'^'),sample('Positive',INK),sample('Negative',INK,'o',True)],columnspacing=.6,handlelength=1.25)
    p.data('a',base);p.data('b',scan)
    lag=p.csv('phase/lag')
    best=min(float(v['factor'])for v in lag if v['factor'])
    ok=[r for r in lag if r['factor']];bad=[r for r in lag if not r['factor']]
    logy(c,[5,10,25,50,100,250])
    dots(c,col(ok,'seconds'),col(ok,'factor'),BLUE,'o',True,size=2.65)
    bestset=[t for t in lag if t['factor']and float(t['factor'])-best<1e-10]
    dots(c,col(bestset,'seconds'),col(bestset,'factor'),TEAL,'D',False,size=5.4)
    dots(c,col(bad,'seconds'),[340]*len(bad),PLUM,'x',False,size=5.)
    axes(c,'Additional delay (s)','Largest error factor',[0,5,10,15,20,25],xr=(-.5,25.6),yr=(4.18,460))
    above(c,[sample('Finite',BLUE,'o',True),sample('Minimum',TEAL,'D'),sample('Singular',PLUM,'x')])
    p.data('c',lag)
    rec=p.csv('phase/lag_details');v=select(rec,tick=20)
    for k,(ell,(co,m,sty))in enumerate(zip(LENGTHS,SUP)):
        t=select(v,ell_m=ell)
        dots(d,np.arange(8)+.16*(k-1.5),col(t,'amplification'),co,m,open=k in (0,2),size=4.3)
    axes(d,'Frequency (Hz)','Error factor at 1 s',xr=(-.55,7.52),yr=(.77,5.48))
    xlabels(d,['%.2f'%x for x in seq(v,'f_Hz')])
    above(d,[sample('%g m'%l,c0,m0,i in (0,2))for i,(l,(c0,m0,_))in enumerate(zip(LENGTHS,SUP))],columnspacing=.82,handlelength=1.2)
    p.data('d',v);p.finish()
def schedule():
    p=Work('S105',360)
    a,b,c,d=p.layout(pad=(42,23,11,32))
    names=['4','5','6 S','6 L','7','8']
    q=p.csv('sampling/upper')
    rowshade(a,6)
    for i,k in enumerate(NC):
        r=single(q,name=k)
        co=TEAL if i in (2,3)else BLUE
        z=np.array(list(map(float,r['seconds'].split())))
        solid(a,[0,z[-1]],[i,i],BORDER,lw=.6)
        dots(a,z,np.ones_like(z)*i,co,'o',open=True,size=3.9)
    side(a,names);axes(a,'Time (s)','Schedule',[0,5,10,15,20,25],xr=(-.65,25.35),grid=None)
    a.grid(False)
    above(a,[sample('Six readings',TEAL,'o',True),sample('Other designs',BLUE,'o',True)])
    p.data('a',q)
    t=p.csv('sampling/vertices_six')
    for i,(case,k,c0,m)in enumerate([('excluded','Excluded',BORDER,'x'),('retained','Retained',PLUM,'s')]):
        z=select(t,outcome=case)
        dots(b,col(z,'first_upper'),col(z,'second_upper'),c0,m,open=i==1,size=4.)
    axes(b,'First harmonic norm','Second harmonic norm',xt=[0,4,8,12,16])
    above(b,[sample('Excluded',BORDER,'x'),sample('Retained',PLUM,'s',True)])
    p.data('b',t)
    barrier=p.csv('range/obstructions')
    upper=p.csv('range/gains')
    for j,(k,(txt,co,m,sty))in enumerate(FAM.items()):
        rr=select(barrier,scope=k)
        for n in range(4,8):
            lo=max(float(t['stop_exclusive_MNm'])*1e3 for t in select(upper,scope=k,n=n))
            hi=float(single(rr,n=n)['obstruction_eta_MNm'])*1e3
            assert lo<hi
            x=n+(-.105 if j==0 else .105)
            solid(c,[x,x],[lo,hi],co)
            point(c,x,lo,co,'o',4.1,True)
            point(c,x,hi,co,'X',4.1)
    axes(c,'Number of readings','Error boundary (kN m)',[4,5,6,7],xr=(3.58,7.42),yr=(3.4,5.52))
    above(c,[key('Four lengths',BLUE),key('Full range',PLUM),sample('Fails',INK,'X')])
    p.data('c',barrier);p.data('c_upper',upper)
    obs=p.csv('sampling/pair_law')
    ref(d,5.,GREY,False,'--')
    val=col(obs,'threshold_low_MNm')*1e3
    solid(d,col(obs,'pairs'),val,PLUM)
    for j,s in enumerate(('False','True')):
        e=select(obs,grid_exact=s)
        dots(d,col(e,'pairs'),col(e,'threshold_low_MNm')*1e3,PLUM,'o',open=not j,size=4.)
    axes(d,'Antipodal pairs','Critical error (kN m)',[2,5,10,15,20,25,30],[4,4.5,5,5.5,6.],(.8,31.),(3.90,6.02))
    above(d,[sample('On grid',PLUM),sample('Off grid',PLUM,'o',True),key('5 kN m',GREY,None,'--')])
    p.data('d',obs);p.finish()
def audit():
    p=Work('S106',356)
    a,b,c,d=p.layout(pad=(43,24,10,32))
    levels=p.csv('sampling/lower')
    x=col(levels,'n')
    loglevels(a,[3,4,5])
    curve(a,x,col(levels,'leaves'),BLUE,'o','-')
    curve(a,x,col(levels,'tree_nodes'),TEAL,'s','--',True)
    axes(a,'Readings ruled out','Boxes in the proof',[4,5,6,7],xr=(3.8,7.2),yr=(600,700000))
    above(a,[key('Final boxes',BLUE,'o'),key('All nodes',TEAL,'s','--',open=True)])
    p.data('a',levels)
    headroom=(1.-col(levels,'max_endpoint'))*1e6
    b.bar(x,headroom,color=PALE,edgecolor=BLUE,width=.48,lw=.8)
    b.bar(x,col(levels,'interpolation_error')*1e6,color=BLUE,width=.48,lw=0)
    axes(b,'Readings ruled out','Slack (parts per million)',[4,5,6,7],xr=(3.48,7.52),yr=(0,238))
    above(b,[swatch('Interpolation',BLUE),swatch('Remaining',PALE,BLUE)])
    p.data('b',levels)
    ab=p.csv('range/obstructions')
    for j,(k,(txt,co,m,sty))in enumerate(FAM.items()):
        t=select(ab,scope=k)

        curve(d,x,col(t,'norm_upper'),co,m,sty,open=j==1)
    for i,(k,cl,m,title) in enumerate([('high_lower_MNm',RED,'^','High'),('other_upper_MNm',GREY,'s','Other')]):
        excess=[min( (float(t[k])-1.1 if i==0 else 1.-float(t[k]))*1e6 for t in ab if float(t['n'])==n )for n in x]
        curve(c,x,excess,cl,m,'--'if i else'-',open=i==1)
    logy(c,[2,5,10,20,50,100])
    axes(c,'Readings ruled out','Certified separation (N m)',[4,5,6,7],xr=(3.8,7.2),yr=(1.6,124))
    axes(d,'Readings ruled out','Load norm bound',[4,5,6,7],[.9475,.948,.9485,.949,.9495],xr=(3.8,7.2),yr=(.94727,.9496))
    above(c,[key('High boundary',RED,'^'),key('Threshold',GREY,'s','--',open=True)])
    above(d,[key(name,c0,m0,ls,open=k=='all')for k,(name,c0,m0,ls)in FAM.items()])
    p.data('c',ab);p.data('d',ab)
    p.finish()
if __name__=='__main__':main({'S103':beam,'S104':choices,'S105':schedule,'S106':audit})

