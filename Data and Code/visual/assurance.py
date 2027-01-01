from panel import *
def pole():
    p=Work('S109',334)
    a,b,c,d=p.layout(pad=(46,22,12,34))
    loci=p.csv('stability/nyquist')
    rx=p.csv('stability/pole_crossings')
    vx=p.csv('stability/pole_points')
    dft=p.csv('stability/spectral_bins')
    x,y=col(loci,'re'),col(loci,'im')
    solid(a,x,y,BLUE)
    ref(a,0,GREY,ls='--');ref(a,-1.,GREY,True,':')
    xx=1./(col(rx,'ell_direct_m')/15.-1.)
    dots(a,xx,[0]*len(xx),PLUM,'o',size=3.10,open=True,mew=.74)
    axes(a,'Real part','Imaginary part')
    a.set_xticks([-1.05,-1.025,-1.,-.975,-.95]);a.set_yticks([-.02,0,.02,.04,.06,.08,.10])
    a.set_xlim(min(x)-.005,max(x)+.007);a.set_ylim(min(y)-.008,max(y)+.010)
    above(a,[key('Response',BLUE),sample('Crossings',PLUM,'o',True)])
    p.data('a',loci);p.data('a_roots',rx)
    g=col(rx,'ell_direct_m');t=col(rx,'change_as_length_increases',int)
    xc=np.r_[0.,g,30.];yc=np.r_[int(vx[0]['outside']),int(vx[0]['outside'])+np.cumsum(t)]
    assert yc[-1]==0 and np.all(np.diff(g)>0)
    pp=np.log10(xc+.0005)
    for idx in range(4):
        solid(b,pp[idx:idx+2],[yc[idx]]*2,BLUE,lw=1.46)
        if idx<3:
            b.plot([pp[idx+1]]*2,[yc[idx],yc[idx+1]],color=GREY,lw=.7,ls=':')
            for val in yc[idx:idx+2]:point(b,pp[idx+1],val,BLUE,'o',size=3.50,open=True)
    xv=np.log10(col(vx,'ell_m')+.0005)
    assert np.array_equal(col(vx,'outside'),yc[np.searchsorted(g,col(vx,'ell_m'))])
    dots(b,xv,col(vx,'outside'),PLUM,'^',size=3.53,mew=.68)
    ticks=[0,.002,.01,.1,1,10,30];b.set_xticks(np.log10(np.asarray(ticks)+.0005),[str(v)for v in ticks])
    axes(b,'Equivalent length (m)','Poles outside unit disk',yt=[0,1,2,3,4],yr=(-.25,4.3))
    above(b,[key('Interval count',BLUE),sample('Polynomial roots',PLUM,'^')])
    p.data('b',vx);p.data('b_edges',rx)
    j=seq(vx,'ell_m')
    sel=[r for r in vx if float(r['ell_m'])!=15.]
    x0=np.log10(col(sel,'ell_m')+.01);y0=1000*(col(sel,'spectral_radius')-1.)
    ref(c,0,GREY,ls=':')
    for flag,colr,mk in [(True,RED,'^'),(False,TEAL,'o')]:
        mask=(y0>0)==flag
        dots(c,x0[mask],y0[mask],colr,mk,open=not flag,size=4.2)
    ticks=[0,.03,.1,1,5,15,30];c.set_xticks(np.log10(np.asarray(ticks)+.01),[str(v)for v in ticks])
    axes(c,'Equivalent length (m)','Radius excess (×10⁻³)')
    above(c,[sample('Outside',RED,'^'),sample('Inside',TEAL,'o',True)])
    p.data('c',sel)
    i=int(np.argmin(col(dft,'min_modulus')))
    solid(d,col(dft,'f_Hz'),col(dft,'min_modulus'),TEAL,lw=.89)
    point(d,float(dft[i]['f_Hz']),float(dft[i]['min_modulus']),RED,'D',4.05)
    axes(d,'Spectral frequency (Hz)','Minimum denominator',xt=range(0,11,2));d.set_ylim(0,1.1)
    above(d,[key('Frequency bins',TEAL),sample('Minimum',RED,'D')])
    p.data('d',dft);p.finish()
def design():
    p=Work('S110',331)
    a,b,c,d=p.layout(pad=(43,24,12,32))
    fix=select(p.csv('design/fixed'),n=128)
    for ax,k,probs in [(a,'a',[.5,.6,.7]),(b,'b',[.75,.85,1.])]:
        hd=[];rec=[]
        for i,g in enumerate(probs):
            r=by(select(fix,win_given_discordance=g),'discordance')
            co,m,s=[(GREY,'D',':'),(BLUE,'o','-'),(TEAL,'s','--')][i]
            assert len(r)==10
            rec.extend(r)
            curve(ax,col(r,'discordance'),col(r,'probability'),co,m,s,open=i!=1,size=3.44)
            hd.append(key(('%g'%(100*g))+'%',co,m,s,open=i!=1,ms=3.42))
        above(ax,hd)
        axes(ax,'Discordance probability','Rejection probability',xt=[.05,.15,.25,.35,.45],yr=(-.035,1.05),yt=[0,.25,.5,.75,1])
        p.data(k,rec)
    raw=p.csv('design/strata')
    labs=[('Fixed',GREY,'D',':'),('One',BLUE,'o','-'),('Four',PLUM,'s','--')]
    hd=[key(nc,co,mk,ls,open=j!=1,ms=3.6)for j,(nc,co,mk,ls)in enumerate(labs)]
    rr=select(raw,wave_risk=.025,n=128)
    t=select(raw,wave_risk=.025,minimum_risk=.1)
    for i,(nm,co,mk,ls)in enumerate(labs):
        field='fixed'if not i else 'whole_class'
        sc=1 if i<=1 else 4
        u=by(select(rr,strata=sc),'minimum_risk');v=by(select(t,strata=sc),'n')
        curve(c,col(u,'minimum_risk'),col(u,field),co,mk,ls,open=i!=1)
        curve(d,col(v,'n'),col(v,field),co,mk,ls,open=i!=1)
    for ax,x,xt,tab,k in [(c,'Minimum comparator risk',seq(rr,'minimum_risk'),rr,'c'),(d,'Independent paths',seq(t,'n'),t,'d')]:
        above(ax,hd)
        axes(ax,x,'Rejection probability',yr=(-.045,1.04),yt=[0,.25,.5,.75,1])
        standard(ax,xt=xt);p.data(k,tab)
    p.finish()
if __name__=='__main__':main({'S109':pole,'S110':design})
