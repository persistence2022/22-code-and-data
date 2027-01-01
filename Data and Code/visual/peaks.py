from group import *
def names(ax,ll=LENGTHS):
    cats(ax,['%g'%e for e in ll])
    ax.set_xlabel('Equivalent length (m)')
def keylength(ax,ll=LENGTHS):
    above(ax,[key('%g'%e+' m',*SUP[LENGTHS.index(e)],open=e in (7.5,30.),ms=3.4)for e in ll],
          handlelength=1.4,columnspacing=.71,handletextpad=.44,fontsize=8.06)
def span(ax,vx,vy):
    x=float(min(np.min(vx),np.min(vy),0.))
    y=float(max(np.max(vx),np.max(vy),1.))
    return x-.05*(y-x),y+.06*(y-x)
def show_both(ax,x,y,wins,c):
    assert len(wins)==len(x)
    h=span(ax,x,y)
    if c==PLUM:ax.fill_between(h,h,h[1],color=LIGHT)
    else:ax.fill_between(h,h[0],h,color=LIGHT)
    abline(ax,h,h)
    ref(ax,0,INK,ls=':',lw=.55);ref(ax,0,INK,vert=True,ls=':',lw=.55)
    for v,cc,mk in [(False,GREY,'o'),(True,c,'^')]:
        mask=wins==v
        dots(ax,x[mask],y[mask],cc,mk,open=not v,size=3.05 if not v else 4.2,mew=.74)
    above(ax,[sample('Other',GREY,'o',True),sample('Reversal',c,'^'),key('Equal',INK,None,':')],
          columnspacing=.84,handlelength=1.45)
    ax.set_xlim(*h);ax.set_ylim(*h)
    nice(ax,5,axis='x');nice(ax,5)
    fix_ticks(ax,'x');fix_ticks(ax)
def change():
    p=Work(35,493)
    a,b,c,d,e,f=p.layout(3,2,pad=(42,22,10,32))
    rows=precalc('exchange',p);z=select(rows,reference='refined')
    native=precalc('native',p)
    status=precalc('context',p)
    assert len(z)==len(native)==4*N[EVAL]

    upper=lambda t:col(t,'winner_gain_Nm')/1e6
    lower=lambda t:col(t,'at_old_Nm')/1e6
    x=-lower(z);y=col(z,'reselect_Nm')/1.e6
    np.testing.assert_allclose(y-x,col(z,'delta_Nm')/1.e6,atol=1.e-11)
    show_both(a,x,y,col(z,'flip',int)>0,PLUM)
    axes(a,'Loss at old peak time (MN m)','Reselection gain (MN m)')
    x=col(z,'winner_deficit_Nm')/1e6;y=upper(z)
    np.testing.assert_allclose(y-x,col(z,'delta_Nm')/1.e6,atol=1.e-11)
    show_both(b,x,y,col(z,'opposite_new',int)>0,TEAL)
    axes(b,'Prior deficit at new time (MN m)','Gain at new time (MN m)')
    for k,keys in [('a',['at_old_Nm','reselect_Nm','flip']),('b',['winner_deficit_Nm','winner_gain_Nm','opposite_new'])]:
        p.data(k,[{j:r[j]for j in ['cohort','tag','ell','delta_Nm',*keys]}for r in z])

    for j,l in enumerate(LENGTHS):
        r=select(z,ell=l)
        times=np.sort(col(r,'separation_s'))
        cl,mk,sty=SUP[j]
        tt=np.unique(np.r_[times,0.,.1,.25,.5,1.,2.,10.,30.,90.,270.])
        xx=np.log10(tt+.05)
        yy=np.searchsorted(times,tt,side='right')*100/len(times)
        c.step(xx,yy,where='post',lw=1.04,color=cl,ls=sty)
        ii=np.searchsorted(tt,[.1,.5,2.,10.,30.,90.])
        dots(c,xx[ii],yy[ii],cl,mk,open=l in (7.5,30.),size=3.23)
        for k,o in enumerate(['lower_gap_Nm','upper_gap_Nm']):
            x0=j+off(k,2,.32)
            l0,m0,h0=np.quantile(col(r,o)/1.e6,[.05,.50,.95])
            cc=PLUM if not k else TEAL
            solid(d,[x0,x0],[l0,h0],cc,lw=1.1)
            for xx0 in (l0,h0):solid(d,[x0-.067,x0+.067],[xx0,xx0],cc)
            point(d,x0,m0,cc,'s' if k else'o',4.2,open=k)
        for k,(rr,prop,clr,maker)in enumerate([(select(rows,reference='standard',ell=l),'flip',GREY,'D'),
                (r,'flip',PLUM,'o'),(select(native,ell=l),'native_flip',BLUE,'^'),(r,'opposite_new',TEAL,'s')]):
            e.plot(j+off(k,4,.172),sum(col(rr,prop)),marker=maker,ms=4.4,ls='none',color=clr,mfc=WHITE if k in (0,3)else clr)
    marks=[0,.1,.5,2,10,50,270];fit_ticks(c,np.log10(np.array(marks)+.05),[str(t)for t in marks])
    axes(c,'Peak separation (s)','Cumulative share (%)',yt=[0,25,50,75,100],yr=(-1,105))
    keylength(c);names(d);axes(d,None,'Distance to bound (MN m)')
    above(d,[sample('Lower',PLUM),sample('Upper',TEAL,'s',True)])
    names(e);axes(e,None,'Sign reversals');counts(e)
    above(e,[sample('Std',GREY,'D',True),sample('Fine',PLUM),sample('Dense',BLUE,'^'),sample('New',TEAL,'s',True)],
          columnspacing=.87,handletextpad=.35,handlelength=1.11)
    p.data('c',[{j:r[j]for j in ['tag','ell','old_time_s','new_time_s','separation_s']}for r in z])
    p.data('d',[{j:r[j]for j in ['tag','ell','lower_Nm','delta_Nm','upper_Nm','lower_gap_Nm','upper_gap_Nm']}for r in z])
    p.data('e',rows);p.data('e_dense',native)
    cross=[]
    for j,(ml,kind) in enumerate([('spectrum','at_old'),('spectrum','frozen'),('finite','at_old'),('finite','frozen')]):
        c0,m0,s0=MODES[j//2][2:]
        cut=[.5,2.,30.]
        r=select(status,method=ml,policy=kind)
        vals={(x['tag'],float(x['ell'])):int(x['bad'])for x in r}
        matches=np.array([vals[(x['tag'],float(x['ell']))]for x in z])
        cell=np.searchsorted(cut,col(z,'separation_s'),side='left')
        x=[];y=[]
        for h in range(4):
            mask=cell==h
            count=sum(mask)
            if count==0:continue
            failed=int(sum(matches[mask]))
            x.append(h+off(j,4,.157))
            y.append(100*failed/count)
            cross.append(dict(bin=h,method=ml,policy=kind,failed=failed,total=int(count)))
        dots(f,x,y,c0,m0,open=j%2,size=4.28)
    cats(f,['0–0.5','0.5–2','2–30','30–270'])
    axes(f,'Peak separation (s)','Failed requests (%)')
    nice(f);f.set_ylim(-.045*f.get_ylim()[1],f.get_ylim()[1]);fix_ticks(f)
    above(f,[sample('S old',BLUE),sample('S full',BLUE,'o',True),sample('F old',RED,'^'),sample('F full',RED,'^',True)],
          columnspacing=.85,handlelength=1.,handletextpad=.4)
    p.data('f',cross);p.data('f_source',status)
    p.finish()

MODES0=['two','M_affine','M_spectral','R_affine','R_spectral']
SPARSE=['six','six_long','uniform6','greedy6','seven','uniform7','nested7','greedy7','uniform25']
SHORT=['S6','L6','U6','G6','S7','U7','N7','G7','U25']
def splitx(ax):
    cats(ax,SHORT)
    ax.axvspan(3.5,7.5,color=LIGHT,zorder=0)
    ref(ax,7.5,GREY,True,':',.68)
    ax.set_xlabel('Reaction readings per block')
    ax.tick_params(axis='x',labelsize=8.15)
def sparse():
    p=Work(36,488)
    a,b,c,d,e,f=p.layout(3,2,pad=(40,22,10,32))
    which='compression/'+EVAL+'_'
    inp=p.csv(which+'work')
    rr=select(p.csv(which+'scores'),width='fixed')
    for m,(code,title,cl,mk,sty)in enumerate(MODES):
        z=select(rr,method=code)
        def vals(names,var):
            return np.array([float(single(z,archive=name)[var])for name in names])

        for ax,k in [(a,'MAE'),(b,'bad_paths')]:
            pos=np.arange(5)+off(m,2,.317)
            ax.bar(pos,vals(MODES0,k),.299,color=cl,lw=.42,ec=cl)
        base=single(z,archive='two')
        for ax,k in [(c,'MAE'),(d,'bad_paths')]:
            xs=np.arange(len(SPARSE))+off(m,2,.22)
            dots(ax,xs,vals(SPARSE,k),cl,mk,open=m==1,size=4.34)
            ref(ax,float(base[k]),cl,ls=sty,lw=.97)
        for j,n in enumerate(['six','six_long','uniform6']):
            v=vals([n,'harm_'+n],'bad_paths')
            xx=j+off(m,2,.32)
            solid(e,[xx,xx],v,cl,s=sty,lw=1.07)
            for idx,y0 in enumerate(v):point(e,xx,y0,cl,mk if not idx else 's',4.22,open=idx)
    for key0,ax,yy in [('a',a,'Mean worst error (MN m)'),('b',b,'Failed paths')]:
        cats(ax,['Both','M1','M2','R1','R2']);axes(ax,'Recorded channels',yy)
        counts(ax)if ax is b else nice(ax)
        fix_ticks(ax);above(ax,[swatch('Spectral',BLUE),swatch('Finite memory',RED)])
        p.data(key0,[x for x in rr if x['archive'] in MODES0])
    sparse_rec=[x for x in rr if x['archive'] in SPARSE+['two']]
    for tag,ax,yy in [('c',c,'Mean worst error (MN m)'),('d',d,'Failed paths')]:
        splitx(ax);axes(ax,None,yy)
        ax.set_ylim(bottom=0)
        nice(ax,5,integer=ax is d);fix_ticks(ax)
        above(ax,[sample('Spectral',BLUE),sample('Finite',RED,'^',True),key('S both',BLUE),key('F both',RED,None,'--')],handlelength=1.24,handletextpad=.42,columnspacing=.84)
        p.data(tag,sparse_rec)
    cats(e,['Short','Long','Uniform']);axes(e,'Six readings per block','Failed paths')
    counts(e)
    above(e,[sample('S cov.',BLUE),sample('S tones',BLUE,'s',True),sample('F cov.',RED,'^'),sample('F tones',RED,'s',True)],handlelength=1.,handletextpad=.44,columnspacing=.81)
    p.data('e',[x for x in rr if x['archive'].replace('harm_','')in SPARSE[:3]])
    vals0=[]
    for g in COHORTS:
        z=p.csv('alignment/'+g+'_span')
        assert len(z)==N[g]
        vals0+=z
        raw=np.sort(col(z,'in_span'))*100
        c0,m0,s0=CODES[g]
        xx=np.r_[0,raw,100]
        yy=np.r_[0,np.arange(1,len(raw)+1)*100/len(raw),100]
        f.step(xx,yy,where='post',color=c0,ls=s0,lw=1.09)
        q=np.searchsorted(yy,np.arange(10,100,13))
        dots(f,xx[q],yy[q],c0,m0,open=g!='Z',size=3.56)
    axes(f,'Projected residual energy (%)','Cumulative share (%)',yr=(-2,104),yt=[0,25,50,75,100])
    f.set_xlim(max(0,float(min(col(vals0,'in_span'))*100)-3),min(100,float(max(col(vals0,'in_span'))*100)+3));fix_ticks(f,'x')
    cohort_lines(f)
    p.data('f',vals0);p.data('design',p.csv('compression/design'))
    p.data('working',inp)
    p.finish()
if __name__=='__main__':main({'35':change,'36':sparse})
