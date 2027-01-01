from group import *
def archive(p,g,n):return p.csv('alignment/'+g+'_'+n)
def delays():
    p=Work(39,478)
    a,b,c,d,e,f=p.layout(3,2,pad=(42,22,12,32))
    info={g:archive(p,g,'offset')for g in COHORTS}
    for ax,k,(method,nm,cl,mk,sty)in zip([a,b],['a','b'],MODES):
        samples=[]
        for g in COHORTS:
            z=select(info[g],method=method,kind='circle')
            trials=col(z,'failed')*100/N[g]
            samples+=z
            assert len(z)==5401
            ref0=trials[2700]
            u,count=np.unique(np.delete(trials,2700),return_counts=True)
            total=np.cumsum(count)*100/count.sum()
            cl0,m0,s0=CODES[g]
            ax.step(np.r_[min(0.,ref0),u],np.r_[0.,total],where='post',lw=1.14,color=cl0,ls=s0)
            j=np.searchsorted(total,np.arange(7.,100.,16.))
            dots(ax,u[j],total[j],cl0,m0,open=g!='Z',size=3.35)

            assert ref0<u.min()
            if g==COHORTS[0]:
                ax.text(.066,.87,'Aligned failures',transform=ax.transAxes,fontsize=8.25,
                        ha='left',va='center',fontweight='bold',color=GREY)
            y0=.738-.123*COHORTS.index(g)
            ax.text(.066,y0,g,transform=ax.transAxes,ha='left',va='center',fontsize=8.3,color=cl0)
            for anchor,txt in [(.247,f'{int(z[2700]["failed"])}/{N[g]}'),(.426,f'{ref0:.2f}%')]:
                ax.text(anchor,y0,txt,transform=ax.transAxes,ha='right',va='center',fontsize=8.3,color=cl0)
        cohort_lines(ax)
        axes(ax,nm+' failures (%)','Cumulative shifts (%)',yt=[0,25,50,75,100],yr=(-3.,105.));fix_ticks(ax,'x')
        p.data(k,samples)
    r=select(info[EVAL],kind='context')
    by_length=[]
    for i,(code,nm,co,mk,ls)in enumerate(MODES):
        t=select(r,method=code)
        xx=col(t,'lag_s');yy=col(t,'failed')
        for ax,mask,step in [(c,abs(xx)<=10.,20),(d,abs(xx)<=.25,1)]:
            x=xx[mask];y=yy[mask]
            if ax is c:solid(ax,x,y,co,ls,lw=1.0)
            dots(ax,x[::step],y[::step],co,mk,open=i==1,size=3.68,mew=.89)
        origin=single(t,lag_tick=0)
        assert all(int(v['failed'])==int(origin['failed'])+int(v['lost'])-int(v['gained'])for v in t)
        for j,k in enumerate([-2,-1,1,2]):
            v=single(t,lag_tick=k)
            z=j+off(i,2,.338)
            e.bar(z,int(v['lost']),.318,color=co,lw=.76,ec=co)
            e.bar(z,-int(v['gained']),.318,color=WHITE,ec=co,lw=.96)
        data=select(archive(p,EVAL,'extremes'),method=code)
        for j,length in enumerate(LENGTHS):
            t0=select(data,ell=length)
            q=col(t0,'gap')
            assert min(q)>=0 and len(q)==N[EVAL]
            x=j+off(i,2,.276)
            y=np.quantile(q,[.05,.50,.95])
            solid(f,[x,x],[y[0],y[-1]],co,ls)
            point(f,x,y[1],co,mk,size=4.4,open=i==1)
            for k1 in y[::2]:solid(f,[x-.06,x+.06],[k1,k1],co,lw=.95)
        by_length.extend(data)
    for ax,t in [(c,[-10,-5,0,5,10]),(d,[-.2,-.1,0,.1,.2])]:
        ref(ax,0,INK,True,':',.77)
        axes(ax,'Correction offset (s)','Failed paths',xt=t);counts(ax)
        if ax is c:groups(ax)
        else:above(ax,method_handles(False))
    p.data('c',r);p.data('d',[v for v in r if abs(int(v['lag_tick']))<=5])
    cats(e,['−100','−50','50','100'])
    ref(e,0,INK,ls='-');axes(e,'Correction offset (ms)','Change in failed paths')
    nice(e,5,integer=True);fix_ticks(e)
    above(e,[swatch('Spectral',BLUE),swatch('Finite',RED),swatch('Recovered',WHITE,INK)],columnspacing=.78,handlelength=1.2)
    p.data('e',[v for v in r if abs(int(v['lag_tick']))in (1,2)])
    cats(f,['7.5','10','22.5','30'])
    axes(f,'Equivalent length (m)','Excess minimum (MN m)');nice(f);fix_ticks(f);groups(f)
    p.data('f',by_length)
    p.finish()
def sub():
    p=Work(40,452)
    arms=p.layout(3,2,pad=(38,22,10,32))
    use=['C','J','Y']if PROOF else COHORTS
    for i,g in enumerate(use):
        vals=p.csv('subtick/'+g+'_events')
        raw=p.csv('subtick/'+g+'_summary')
        t0=0
        opts=arms[2*i:2*i+2]
        high=max(col(vals,'failed'))
        for j,(method,nm,cl,mk,ls)in enumerate(MODES):
            u=opts[j]
            r=select(vals,method=method)
            orig=seq(select(raw,method=method),'original')[0]
            assert orig==float(single(r,from_ms=0.,domain='point',side=1)['failed'])
            ref(u,orig,GREY,ls=':',lw=.87)
            ref(u,0,GREY,True,':',.77)
            x=[];y=[];touch=[];singletons=[]
            for side0 in [-1,1]:
                w=select(r,side=side0)
                w=w[::-1] if side0<0 else w
                for ii,r0 in enumerate(w):
                    a0,b0=sorted([side0*float(r0[f+'_ms'])for f in ('from','to')])
                    h0=int(r0['failed'])
                    if r0['domain']=='open':
                        x.extend([a0,b0]);y.extend([h0,h0])
                    elif ii in (0,len(w)-1):
                        touch.append((a0,h0))
                    elif all(int(w[k]['failed'])!=h0 for k in (ii-1,ii+1)):
                        singletons.append((a0,h0))

            solid(u,x,y,cl,ls,lw=1.22)
            for x0,y0 in sorted(set(touch)):point(u,x0,y0,cl,mk,4.19,open=j==1)
            if singletons:
                for x0,y0 in singletons:point(u,x0,y0,PLUM,'D',3.52)
            above(u,[key(nm,cl,mk,ls,open=j==1,ms=3.5),key('Aligned',GREY,None,':')]+
                  ([sample('Point',PLUM,'D')]if singletons else []),columnspacing=.69,handlelength=1.48)
            axes(u,'Interpolated offset (ms)',g+' failed paths',xt=[-50,-25,0,25,50],xr=(-53.5,53.5),yr=(-.56,high*1.055+.26))
            nice(u,5,integer=True);fix_ticks(u)
            p.data(chr(97+2*i+j),r)
    p.finish()
if __name__=='__main__':main({'39':delays,'40':sub})
