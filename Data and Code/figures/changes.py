from style import *
H=[15.001,30.001]
E=[10.,22.5]
HEAD=[('15.001 m',TEAL,'o'),('30.001 m',PLUM,'s')]
def ekey():return [sample('%g m'%e,*SUPPORT[e][:2],open=j==1)for j,e in enumerate(E)]
def hkey():return [sample(n,c,s,open=j==1)for j,(n,c,s)in enumerate(HEAD)]
def dot(ax,x,y,j):
    c,m,_=SUPPORT[E[j]]
    curve(ax,x,y,c,m,None,open=j==1,size=3.55,lw=.82)
def bands(ax,n):
    for i in range(0,n,2):ax.axhspan(i-.5,i+.5,facecolor=LIGHT,lw=0,zorder=-6)
def logticks(a,loc,vals):
    k=a.xaxis if loc=='x'else a.yaxis
    k.set_major_locator(FixedLocator(vals));k.set_major_formatter(FuncFormatter(lambda y,pos:'%g'%y))
    k.set_minor_locator(FixedLocator([]))
def group_rows(ax,labels):
    ax.set_yticks(np.arange(len(labels)),labels)
    ax.tick_params(axis='y',length=0,pad=4);ax.set_ylim(len(labels)-.5,-.5)
    bands(ax,len(labels))
def interval(a,j,lo,z,hi,c,m,k=0.,o=False,ms=4.,cap=.075):
    y=j+k
    a.hlines(y,lo,hi,colors=c,lw=.8)
    a.vlines([lo,hi],y-cap,y+cap,colors=c,lw=.67)
    curve(a,[z],[y],c,m,None,open=o,size=ms)
def peaks():
    p=Plate(10,356);u=W/2.
    a=p.at('a',0,0,u,176,(39,22,9,31))
    b=p.at('b',u,0,u,176,(36,22,11,31))
    c=p.at('c',0,179,u,177,(39,22,9,31))
    d=p.at('d',u,179,u,177,(65,22,12,31),'x')
    r=select(p.read('mechanism/standard/events.csv'),group='test',h=H[0])
    k=single(r,tag='test052',ell=E[1])
    x=p.binary('mechanism/standard/components/test052.npz')
    t=x['time'];take=(t>=297.)&(t<=303.)
    v=x['h1_e2_old'];w=x['h1_e2_target']
    p.data('a',[dict(time=t[i],fixed=v[i],changed=w[i],threshold=230.,old_peak=int(i==int(k['idx0'])),
           new_peak=int(i==int(k['idx1'])))for i in np.where(take)[0]])
    axes(a,'Time (s)','Section moment (MN m)',np.arange(297,304),np.arange(100,261,40),(296.93,303.07),(94,267))
    ref(a,230.,GOLD,ls=':',lw=1.1)
    curve(a,t[take],v[take],GREY,None,'--');curve(a,t[take],w[take],RED,None,'-')
    i,j=int(k['idx0']),int(k['idx1'])
    a.vlines(t[i],w[i],v[i],lw=.9,color=BLUE,zorder=4)
    curve(a,t[[i]],v[[i]],GREY,'s',None,size=4.15,zorder=5)
    curve(a,t[[i,j]],w[[i,j]],RED,'^',None,open=True,size=4.5,zorder=5)
    label(a,t[i],258.,'299.0 s',GREY,8.,'center')
    label(a,t[j],258.,'301.5 s',RED,8.,'center')
    above(a,[key('Fixed',GREY,'s','--'),key('22.5 m',RED,'^','-',open=True),key('Threshold',GOLD,None,':')])
    axes(b,'Change at the original peak (MN m)','Peak change (MN m)',[-50,-30,-10,0,10,20],[-20,-10,0,10,20],(-58,25),(-27,30))
    b.add_patch(Rectangle((-58.,0.),58.,30.,facecolor=FAWN,edgecolor='none',zorder=-3))
    ref(b,0,vert=True);ref(b,0)
    curve(b,[-27,25],[-27,25],GREY,None,':',lw=.9)
    label(b,-54.,24.5,'35 reversals',RED,8.35,b=True)
    axes(c,'Magnitude of release term (MN m)','Interface motion term (MN m)',[50,65,80,95,110],[30,50,70,90,110],(44,117),(20,128))
    curve(c,[44,117],[44,117],GREY,None,':',lw=1.)
    for j,e in enumerate(E):
        z=select(r,ell=e)
        assert np.all(col(z,'release_at_old')<0.)
        dot(b,col(z,'at_old'),col(z,'delta'),j)
        dot(c,-col(z,'release_at_old'),col(z,'motion_at_old'),j)
    above(b,ekey()+[key('No gain',GREY,None,':')])
    above(c,ekey()+[key('Balance',GREY,None,':')])
    assert sum(col(r,'at_old')*col(r,'delta')<0)==35
    p.data('b',[{k:v[k]for k in ('tag','ell','old','new','at_old','reselection','delta','t0','t1')}for v in r])
    p.data('c',[{k:v[k]for k in ('tag','ell','release_at_old','surge_at_old','pitch_at_old','motion_at_old','water_at_old','remaining_at_old')}for v in r])
    d.set_xscale('log');d.set_xlim(.018,205);logticks(d,'x',[.03,.1,.3,1,3,10,30,100])
    group_rows(d,['Old trace','Release','Motion','Outer','Both masses','With rotation'])
    data=select(p.read('mechanism/standard/estimates.csv'),group='test')
    keys=['keep','release','interface','exterior','translations','full']
    T=[]
    for j,h in enumerate(H):
        n,colour,m=HEAD[j]
        for i,nm in enumerate(keys):
            z=select(data,h=float(h),model=nm)
            per={v['tag']:np.mean(col(select(z,tag=v['tag']),'sup'))for v in z}
            vals=list(per.values());a1,a2=np.quantile(vals,[.1,.9]);val=np.mean(vals)
            interval(d,i,a1,val,a2,colour,m,(j-.5)*.34,j==1)
            T.extend(dict(height=h,tag=x,model=nm,sup=y,p10=a1,mean=val,p90=a2)for x,y in per.items())
    p.data('d',T);d.set_xlabel('Maximum trace error (MN m)')
    above(d,hkey(),x=.44)
    p.finish()

def transfer():
    p=Plate(11,388);u=W/2
    a=p.at('a',0,0,u,180,(38,22,10,31))
    b=p.at('b',u,0,u,180,(68,22,10,31),'x')
    c=p.at('c',0,184,u,204,(68,22,11,31),'x')
    d=p.at('d',u,184,u,204,(68,22,10,36),None)
    Z=select(p.read('mesh_transfer/influence.csv'),grid='std',ell=22.5,h=H[0])
    z=col(Z,'center');r=col(Z,'projected');v=col(Z,'point')
    axes(a,'Strip centroid above mudline (m)','Moment per unit force (m)',[0,5,10,15,20,25,30],
        [-8,-6,-4,-2,0],(-.6,30.6),(-8.55,.55))
    a.axvspan(15.001,17.5,facecolor=FAWN,lw=0,zorder=-1)
    curve(a,z,v,GREY,None,'--',lw=1.3)
    curve(a,z,r,BLUE,'o',None,open=True,size=3.0)
    mask=(col(Z,'jump')==1.)
    curve(a,z[mask],r[mask],RED,'^',None,size=4.1)
    above(a,[key('At strip',GREY,None,'--'),sample('Mapped',BLUE,'o',True),sample('At cut',RED,'^')])
    p.data('a',Z)
    T=select(p.read('mesh_transfer/standard/predictions.csv'),group='test')
    models=['integral','strip','motion','loads','other_side','coupled','drag','complete']
    b.set_xscale('log');b.set_xlim(.00125,.084)
    group_rows(b,['Integral','Strips','Move only','Load only','Opposite cut','Both','Add drag','All terms'])
    logticks(b,'x',[.002,.005,.01,.02,.05]);b.set_xlabel('RMS trace error (MN m)')
    rows=[]
    for i,k in enumerate(models):
        for j,(n,t,m) in enumerate(HEAD):
            r=select(T,h=H[j],model=k)
            tags=sorted({v['tag']for v in r})
            v=np.array([col(select(r,tag=q),'rms').mean()for q in tags])
            left,right=np.quantile(v,[.1,.9])
            interval(b,i,left,v.mean(),right,t,m,(j-.5)*.37,j==1,3.7)
            rows.extend(dict(model=k,h=H[j],tag=q,rms=y,mean=v.mean(),p10=left,p90=right)for q,y in zip(tags,v))
    p.data('b',rows);above(b,hkey(),x=.44)
    raw=select(p.read('mesh_transfer/standard/contributions.csv'),group='test',model='integral')
    order=['map_loads','map_motion','map_interaction','strip','pressure_out','pressure_in','drag','residual','squared','net']
    group_rows(c,['Load map','Motion map','Interaction','Strips','Outer pressure','Inner pressure','Drag','Residual','Self term','Total'])
    axes(c,'Contribution to change in MSE (kN² m²)','',[-400,-200,0,200,400],xr=(-500,520),grid='x')
    ref(c,0.,INK,True,ls='-',lw=.7)
    for k,t in enumerate(order):
        for j,(n,f,m) in enumerate(HEAD):
            s=single(raw,h=H[j],term=t)
            lo,y,hi=[float(s[x])*1.e6 for x in ('lo','mean','hi')]
            pos=(j-.5)*.38
            c.hlines(k+pos,0,y,lw=2.4,colors=hue(f,.35),zorder=1.95)
            interval(c,k,lo,y,hi,f,m,pos,j==1,3.7,cap=.10)
    p.data('c',raw);above(c,hkey(),x=.47)
    d.set_xlim(-.5,5.5);d.set_ylim(5.5,-.5)
    for sp in d.spines.values():sp.set_visible(False)
    d.tick_params(length=0,pad=4)


    d.set_ylim(5.78,-.5);d.set_yticks(np.r_[0,1,2,3.28,4.28,5.28],['Integral','Both','All terms']*2)
    for pos,name in [(.762,'Matched'),(.238,'Shifted')]:note(d,-.272,pos,name,GREY,8.0,'center',b=True,rotation=90)
    d.set_xticks(np.r_[0,1,2,3.21,4.21,5.21],['RMS','Max','Peak']*2)
    d.set_xlim(-.5,5.71)
    R=p.read('mesh_transfer/standard/paired.csv')
    rows=[]
    for j,(n,f,m)in enumerate(HEAD):
        note(d,(1.5+j*3.21)/6.21,1.062,n,f,8.75,'center',b=True)
        for k,nm in enumerate(['integral_xy','no_rotary','planar']):
            for t,metric in enumerate(['rms','sup','error']):
                for z,g in enumerate(['test','shift']):
                    r=single(R,h=H[j],metric=metric,earlier=nm,group=g);rows.append(r)
                    x=t+j*3.21;q=int(r['more']);scale=q/int(r['n']);y=k+z*3.28
                    d.add_patch(Rectangle((x-.49,y-.492),.98,.984,facecolor=hue(f,.075+.90*scale),edgecolor=WHITE,lw=.5))
                    label(d,x,y,str(q),WHITE if scale>=.60 else INK,9.2,'center',b=True)
    d.set_xlabel('Paths with lower error after adding rotation')
    p.data('d',rows);p.finish()
if __name__=='__main__':
    selected=sys.argv[1:]
    for tag,fn in [('10',peaks),('11',transfer)]:
        if not selected or tag in selected:fn()
