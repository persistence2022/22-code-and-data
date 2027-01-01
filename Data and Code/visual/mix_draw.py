from group import *
def inline(ax,labs,**kw):
    opts=dict(handlelength=1.47,handletextpad=.36,columnspacing=.81,fontsize=8.13)
    opts.update(kw);above(ax,labs,**opts)
def active_case():
    p=Work('S135',515.)
    a,b,c,d,e,f=p.layout(3,2,pad=(41,23,9,32))
    lines=p.csv('common_time/J/events')
    ex=dict(method='spectrum',tag='jt030',ell=22.5)
    entry=single(p.csv('transmission/J/corners'),**ex)
    group=select(lines,**ex)
    for ax,k,point0 in zip((a,b),'ab',['OO','ON']):
        tick=int(entry[point0+'_tick'])
        r=by([v for v in group if abs(int(v['tick'])-tick)<=5],'tick')
        assert len(r)==11 and point0+'+'in r[5]['active']
        x=col(r,'time_s')
        ref(ax,x[5],BORDER,True,':',.8)
        ref(ax,230.,INK,False,':',.82)
        styles=[('NN',BLUE,'o','-'),('OO',TEAL,'s','--'),('ON',PLUM,'^','-.'),('NO',GOLD,'D',':'),('O',INK,'x','-')]
        for j,(tag,cl,m,s)in enumerate(styles):
            y=col(r,tag)if tag!='O'else col(r,'O_Nm')/1.e6
            assert min(y)>196.5 and max(y)<237
            if tag in ('OO','ON','NO','NN'):
                assert np.all(y<=float(entry[tag]))
            curve(ax,x,y,cl,m,s,j in(0,2,3),lw=.95 if j<4 else 1.14,size=3.37 if j else 4.15,mew=.75)
        ticks=x[1::2];fit_ticks(ax,ticks,['%.2f'%v for v in ticks])
        axes(ax,'Time (s)','Signed moment (MN m)',xr=(x[0]-.017,x[-1]+.017),yr=(196.5,237.),yt=[200,210,220,230])
        inline(ax,[key(t,cc,m,ls,open=j in(0,2,3),ms=3.6)for j,(t,cc,m,ls)in enumerate(styles)],columnspacing=.70,handlelength=1.29)
        p.data(k,r)
    loss=p.csv('common_time/J/losses')
    paired=p.csv('common_time/J/magnitudes')
    h=lambda x:np.log10(1+10*x)
    for ax,ax1,u,v,(method,title,cl,m,s)in zip((c,d),(e,f),'cd','ef',MODES):
        r=select(loss,method=method)
        assert len(r)==400
        x=col(r,'mixed_loss');y=col(r,'matched_loss')
        zero=(x==0)&(y==0)
        assert max(x)<9 and max(y)<1.2 and all(col(r,'common',int)==zero)
        ref(ax,0.,BORDER,True,':',.80);ref(ax,0.,BORDER,False,':',.80)
        abline(ax,[0,h(1.2)],[0,h(1.2)])
        dots(ax,h(x[~zero]),h(y[~zero]),hue(cl,.80),m,True,size=3.05,mew=.67)
        point(ax,0,0,INK,'s',4.1)
        labs=[sample(title,cl,m,True),sample('Both zero   '+str(zero.sum()),INK,'s')]
        if method=='spectrum':
            one=single(r,**ex)
            point(ax,h(float(one['mixed_loss'])),h(float(one['matched_loss'])),PLUM,'D',5.3)
            labs.append(sample('J030',PLUM,'D'))
        inline(ax,labs)
        xt=np.array([0,.1,.3,1.,3.,9.]);yt=np.array([0,.1,.3,.6,1.])
        ax.set_xticks(h(xt),['%g'%v0 for v0 in xt]);ax.set_yticks(h(yt),['%g'%v0 for v0 in yt])
        axes(ax,'Mixed loss (MN m)','Matched loss (MN m)',xr=(-.066,h(9)+.025),yr=(-.06,h(1.2)))
        p.data(u,r)
        arr=select(paired,method=method)
        pos=lambda t:(t['tag'],float(t['ell']))
        ctrl={pos(t):t for t in select(arr,rule='matched')}
        diffs=[]
        for z in select(arr,rule='separate'):
            obj=ctrl.pop(pos(z))
            x0=float(z['shift_err'])-float(obj['shift_err'])
            y0=float(z['peak_err'])-float(obj['peak_err'])
            assert np.sign(x0)==-int(z['shift_cmp'])and np.sign(y0)==-int(z['peak_cmp'])
            diffs.append(dict(**z,change_gain=x0,level_gain=y0,matched_forecast=obj['prediction'],
                         matched_shift_bias=obj['bias_shift'],matched_peak_bias=obj['bias_O']))
        assert len(diffs)==400 and not ctrl
        x=col(diffs,'change_gain');y=col(diffs,'level_gain')
        assert np.all((x==0)==zero)and np.all((y==0)==zero)
        A=lambda x:np.arcsinh(x/.25)
        ax1.add_patch(Rectangle((0,A(-9)),A(9),A(9),color=FAWN,lw=0,zorder=0))
        ref(ax1,0.,INK,True,':',.86);ref(ax1,0.,INK,False,':',.86)
        dots(ax1,A(x[~zero]),A(y[~zero]),hue(cl,.78),m,True,size=3.0,mew=.69)
        point(ax1,0,0,INK,'s',4.1)
        labs=[sample(title,cl,m,True),sample('No change   '+str(zero.sum()),INK,'s')]
        if method=='spectrum':
            one=single(diffs,**ex)
            point(ax1,A(float(one['change_gain'])),A(float(one['level_gain'])),PLUM,'D',5.3)
            labs.append(sample('J030',PLUM,'D'))
        inline(ax1,labs)
        for sx,x1 in [(-1,-2.04),(1,.57)]:
            for sy,y1 in [(-1,-3.58),(1,3.58)]:
                label(ax1,x1,y1,str(sum((x*sx>0)&(y*sy>0))),INK if sx!=1 or sy!=-1 else RED,8.6,'center',b=True)
        for u0,t in [('x',[-1,-.25,0,.25,1,3,8]),('y',[-8,-2,-.5,0,.5,2,8])]:
            getattr(ax1,'set_'+u0+'ticks')(A(np.array(t)),[('%g'%z).replace('-','−')for z in t])
        axes(ax1,'Reduction in change error (MN m)','Reduction in peak error (MN m)',xr=(-2.59,A(9)),yr=(A(-9),A(9)))
        p.data(v,diffs)
    p.finish()
if __name__=='__main__':main({'S135':active_case})

