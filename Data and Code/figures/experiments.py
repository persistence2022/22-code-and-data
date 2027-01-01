from changes import *
FST=[('repeat','Repeat',GREY,'D'),('mass','Mass',GOLD,'s'),('stiffness','Stiffness',BLUE,'o'),('gap','Gap',RED,'^'),('combined','Both',PLUM,'v')]
BST=[('reference','Repeat',GREY,'D'),('damaged','Damaged',BLUE,'o')]
MET=[('keep','Retain',GREY,'s'),('all_rebuild','Rebuild',BLUE,'o'),('all_update','Update',RED,'^')]
OBS=[('single','Single',GOLD,'s'),('all','All',BLUE,'o'),('meter','Measured',TEAL,'^')]
def keyf(S):
    return [sample(t,c,m,k in ('repeat','reference','meter','keep'),ms=4.)for k,t,c,m in S]
def delta(r,block,ref0,method):
    ans=[]
    for record in select(r,block=block,method=ref0):
        new=single(r,state=record['state'],block=block,method=method)
        row={k:record[k]for k in ('state','category','block','unit','channels','trials')}
        row.update(reference=ref0,alternative=method)
        for u in ['wave_l2','peak_l2']:
            a,b=map(float,[record[u],new[u]])
            row.update({u+'_0':a,u+'_1':b,u+'_change':(b-a)*100.})
        ans.append(row)
    return ans
def gain():
    p=Plate(15,360)
    a,b,c,d=p.layout(pad=(39,22,10,32))
    hb=p.read('bridge/states.csv');th=p.read('frame/states.csv')

    r=delta(hb,'stress','all_rebuild','all_update')
    s=delta(hb,'local','all_rebuild','all_update')
    t=delta(th,'top','keep','all_rebuild')
    v=delta(th,'top','all_rebuild','meter_rebuild')
    for ax,code,z,cat,xt,yt,xlim,ylim in [
        (a,'a',r,BST,[30,30.5,31,31.5,32,32.5],[-10,-5,0,5,10,15],(29.68,32.60),(-10.5,16.8)),
        (b,'b',s,BST,[-1.2,-.9,-.6,-.3,0],[-1,-.5,0,.5,1],(-1.44,.24),(-1.29,1.27)),
        (c,'c',t,FST,[-150,-120,-90,-60,-30,0],[-40,-30,-20,-10,0,10,20],(-155,8),(-49,22)),
        (d,'d',v,FST,[-3.5,-3,-2.5,-2,-1.5,-1,-.5,0],[-1,-.5,0,.5,1],(-3.62,.15),(-1.32,1.13))]:
        axes(ax,'Change in waveform error (pp)','Change in peak error (pp)',xt,yt,xlim,ylim)
        if xlim[0]<0:
            ax.add_patch(Rectangle((xlim[0],ylim[0]),-xlim[0],-ylim[0],lw=0,fc=hue(TEAL,.074),zorder=-10))
            ref(ax,vert=True)
        ref(ax)
        for k,txt,co,mk in cat:
            group=select(z,category=k)
            curve(ax,col(group,'wave_l2_change'),col(group,'peak_l2_change'),co,mk,None,k in ('repeat','reference'),size=4.7)
        above(ax,keyf(cat),columnspacing=.7,handletextpad=.42,handlelength=.72)
        if code=='c':
            point=next(r for r in z if r['state']=='S10')
            gap=point['peak_l2_change']
            assert 0<gap<.05
            x=point['wave_l2_change']
            ax.plot([x,x,-18.2],[-1.8,-18.,-18.],color=RED,lw=.63)
            note(ax,.81,31./71.,'S10   +'+format(gap,'.4f')+' pp',RED,8.25,'right',b=True)
        p.data(code,z)
    assert sum(float(z['peak_l2_change'])>0 for z in select(t,category='gap'))==5
    assert sum(float(z['wave_l2_change'])>=0 for z in v)==0
    p.finish()
if __name__=='__main__':gain()


def stateaxis(a,n,labelx,ylabel,yt,lim,t='bridge'):
    x=np.arange(n)
    if t=='bridge':
        labels=['R']+['%d'%k for k in range(1,n)]
        a.axvspan(-.5,.5,fc=LIGHT,lw=0,zorder=-6)
    else:
        labels=['R']+['%d'%(k+1) for k in range(1,n)]
        for k,l in [(-.5,.5),(2.5,8.5),(13.5,16.5)]:a.axvspan(k,l,fc=LIGHT,lw=0,zorder=-6)
        for i in [.5,2.5,8.5,13.5]:ref(a,i,BORDER,True,':',.65)
    a.set_xticks(x,labels)
    axes(a,labelx,ylabel,None,yt,(-.5,n-.5),lim)
    return x
def bridge():
    p=Plate('S16',355)
    a,b,c,d=p.layout(pad=(38,22,10,31))
    states=p.read('bridge/states.csv');gain=select(p.read('bridge/residual_alignment.csv'),condition='all')
    for ax,code,block in [(a,'a','stress'),(b,'b','local')]:
        x=stateaxis(ax,9,'Bridge state','Relative peak error (%)',[0,5,10,15,20,25,30],(0,30.5))
        data=[]
        for j,(m,n,colr,mark)in enumerate(MET):
            r=select(states,block=block,method=m)
            vals=100*col(r,'peak_l2')
            curve(ax,x+.21*(j-1),vals,colr,mark,None,j==0,size=4.1)
            data.extend(r)
        above(ax,keyf(MET));p.data(code,data)
    x=stateaxis(c,9,'Bridge state','Cosine',[0,.1,.2,.3,.4,.5],(-.028,.547))
    for j,(name,co,m) in enumerate([('stress',RED,'s'),('local',BLUE,'o')]):
        rows=select(gain,block=name);xn=x+(j-.5)*.37
        c.vlines(xn,col(rows,'break_even'),col(rows,'cosine'),color=hue(co,.56),lw=1.0)
        curve(c,xn,col(rows,'cosine'),co,m,None,size=4.)
        curve(c,xn,col(rows,'break_even'),INK,'_',None,size=5.8)
    above(c,[sample('Stress',RED,'s'),sample('Acceleration',BLUE),key('Break-even',INK,None,lw=.95)])
    p.data('c',gain)
    z=select(gain,block='stress')
    x=stateaxis(d,9,'Bridge state','Squared peak error gain (pp)',[-6,-4,-2,0,2,4],(-6.1,5.4))
    ref(d)
    styles=[('gain_fixed','Fixed',PLUM),('gain_reselect','Reselected',TEAL)]
    for i,(k,t,co)in enumerate(styles):
        d.bar(x+(i-.5)*.30,100*col(z,k),.265,color=co)
    curve(d,x,col(z,'peak_gain')*100,INK,'D',None,True,size=4.1)
    above(d,[swatch(n,c)for k,n,c in styles]+[sample('Net',INK,'D',True)])
    p.data('d',z)
    p.finish()
def frame():
    p=Plate('S17',357)
    a,b,c,d=p.layout(pad=(36,22,10,31))
    states=p.read('frame/states.csv');inp=p.read('frame/input.csv')
    names=[r['state'] for r in select(states,method='keep')]
    x=stateaxis(a,17,'Frame state','Relative force error (%)',[4,5,6,7,8,9],(3.6,9.45),'frame')
    rows=[]
    for j,(keyn,name,co,marker)in enumerate(OBS[:2]):
        for i,s in enumerate(names):
            r=select(inp,state=s)
            assert len(r)==5
            v=100*col(r,'Urel_'+keyn)
            val=np.quantile(v,[0,.5,1]);ix=i+.28*(j-.5)
            a.vlines(ix,val[0],val[-1],color=co,lw=.93)
            curve(a,[ix],[val[1]],co,marker,None,False,size=3.45)
            rows.append(dict(state=s,method=keyn,lo=val[0],med=val[1],hi=val[2],
                             **{f'trial_{q["trial"]}':f for q,f in zip(r,v)}))
    above(a,[sample('Base',GOLD,'s'),sample('Three sensors',BLUE)])
    p.data('a',rows)
    x=stateaxis(b,17,'Frame state','Relative peak error (%)',[0,10,20,30,40,50],(-1,50.5),'frame')
    ds=[]
    for j,(m,n,co,mk)in enumerate([MET[0],MET[1],('meter_rebuild','Force',TEAL,'^')]):
        r=select(states,method=m)
        curve(b,x+.298*(j-1),col(r,'peak_l2')*100,co,mk,None,j!=1,size=3.45)
        ds+=r
    above(b,[sample('Retain',GREY,'s',True),sample('Three sensors',BLUE),sample('Force',TEAL,'^',True)])
    p.data('b',ds)
    trial=select(p.read('frame/trials.csv'),method='meter_rebuild')
    rows=[]
    for z in trial:
        rows.append(dict(z,relative=float(z['peak_bias'])/float(z['max_peak'])*100))
    low,high=np.min(col(rows,'relative')),np.max(col(rows,'relative'))
    x=stateaxis(c,17,'Frame state','Signed peak error (%)',None,(low-4,high+4),'frame')
    nice(c);ref(c)
    for j,s in enumerate(names):
        v=select(rows,state=s);r=col(v,'relative')
        c.vlines(j,min(r),max(r),color=BORDER,lw=1.1,zorder=0)
        curve(c,j+np.linspace(-.29,.29,5),r,TEAL,'^',None,open=True,size=2.95)
        curve(c,[j],[np.median(r)],INK,'_',None,size=6.5)
    above(c,[sample('Record',TEAL,'^',True),key('Median',INK,None,lw=.9)])
    p.data('c',rows)
    z=select(p.read('frame/contrasts.csv'),condition='all',endpoint='peak_l2')
    x=stateaxis(d,17,'Frame state','Peak error change (pp)',[-4,-3,-2,-1,0,1],(-4.85,1.37),'frame')
    ref(d)
    for j,(name,co,m)in enumerate([('all_minus_single',BLUE,'o'),('meter_minus_all',TEAL,'^')]):
        v=col(z,name)*100;X=x+(j-.5)*.32
        d.vlines(X,0,v,color=hue(co,.77),lw=.95)
        curve(d,X,v,co,m,None,j==1,size=3.6)
    above(d,[sample('Base to three',BLUE),sample('Three to force',TEAL,'^',True)])
    p.data('d',z)
    p.finish()
if __name__=='__main__':
    bridge()
    frame()

