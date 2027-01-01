from changes import *
RP='replication/evaluation/'
RA=RP+'analysis/'
DV='replication/development/'
SUP=[7.5,10.,22.5,30.]
MODELS=[('spectrum','Spectral',BLUE,'o'),('finite','Finite memory',RED,'^')]
MARKS=[('standard','Single',GREY,'s'),('joint','Three',TEAL,'o')]
METH=['keep','ratio','linear','gaussian','centered','matrix','matrix_scaled','spectrum','spectrum_scaled','finite','finite_scaled']
NAMES=['Unchanged','Ratio','Linear','Gaussian','Centred','Matrix','Matrix × scale','Spectral','Spectral × scale','Finite memory','Finite × scale']
CRITERIA=['none','decision','joint','centered','peak']
LABS=['No guard','Direction','Joint','Fixed centre','Peak']
def dual(ax,keys=MODELS):
    above(ax,[sample(n,c,m,j==1) for j,(_,n,c,m) in enumerate(keys)])
def dotrange(ax,x,y,c,m,off=0.,o=False):
    q=np.percentile(y,[10,25,50,75,90]);z=x+off
    ax.vlines(z,q[0],q[-1],colors=c,lw=.77)
    ax.vlines(z,q[1],q[3],colors=hue(c,.6),lw=4.4)
    ax.hlines(q[[0,4]],z-.055,z+.055,colors=c,lw=.74)
    curve(ax,[z],q[2:3],c,m,None,open=o,size=4.6,zorder=4)
def support_axis(a,lab):
    axes(a,'Equivalent length (m)',lab,range(4),xr=(-.5,3.5))
    a.set_xticklabels([('%g'%e)for e in SUP])
    nice(a,5)
def published(q):return q.get('published')=='True'
def cp(ax,j,q,c,m,k=0.,o=False,v='bad'):
    if published(q):
        interval(ax,j,*[float(q[v+'_'+field])*z for field,z in
            [('lower',100.),('paths',100./int(q['n'])),('upper',100.)]],c,m,k,o,ms=3.85)
    else:label(ax,.96,j+k,'NR',c,8.,'right',transform=ax.get_yaxis_transform())
def visible(ax):
    for get,setter,lim in [(ax.get_xticks,ax.set_xticks,ax.get_xlim),(ax.get_yticks,ax.set_yticks,ax.get_ylim)]:
        u,v=sorted(lim());setter([t for t in get()if u<=t<=v])
def xpad(a,left=None,right=None):
    a.margins(x=.07)
    if left is not None or right is not None:a.set_xlim(left=left,right=right)
    nice(a,5,'x')
    x0,x1=a.get_xlim();a.set_xticks([t for t in a.get_xticks()if x0<=t<=x1])
def transfer():
    p=Plate(13,356);u=W/2
    a=p.at('a',0,0,u,177,(40,22,12,32))
    b=p.at('b',u,0,u,177,(60,22,13,32),'x')
    c=p.at('c',0,180,u,176,(53,22,15,32),'x')
    d=p.at('d',u,180,u,176,(60,22,13,32),'x')
    xx=p.read(RP+'predictions.csv')
    y=p.read(RA+'paired.csv')
    g=p.read(DV+'calibration.csv')
    z=p.read(RA+'performance.csv')
    da=[];db=[];dc=[];dd=[]
    for j,(m,n,co,mk)in enumerate(MODELS):
        for k,e in enumerate(SUP):
            r=select(xx,ell=e,method=m)
            assert len(r)==len({l['tag']for l in r})==100
            err=abs(col(r,'forecast')-col(r,'standard'))
            da.extend(dict(l,error=v)for l,v in zip(r,err))
            dotrange(a,k,err,co,mk,(j-.5)*.32,j==1)
        for k,v in enumerate(['bad','wrong','miss','answer']):
            q=single(y,metric=v,task='support',reference_a='standard',method_a=m,rule_a='decision',calibration_a='original')
            assert q['a_issued']==q['b_issued']=='True'
            db.append(q)
            interval(b,k,*[float(q[f])*100 for f in ['lo','change','hi']],co,mk,(j-.5)*.33,j==1)
    for j,(r,n,co,mk)in enumerate(MARKS):
        for k,sup in enumerate(['base','extended','all']):
            q=single(g,method='spectrum',reference=r,support=sup,cut='230')
            dc.append(q)
            lo,hi=100*float(q['left']),100*float(q['right']);assert hi>lo
            t=k+(j-.5)*.32
            c.hlines(t,lo,hi,color=co,lw=1.12,linestyle='--'if j==0 else'-')
            for x,op in [(lo,False),(hi,True)]:curve(c,[x],[t],co,mk,None,open=op,size=4.45)
        for k,v in enumerate(CRITERIA):
            q=single(z,method='spectrum',reference='joint',calibration=r,cut='230',support='all',rule=v)
            dd.append(q)
            cp(d,k,q,co,mk,(j-.5)*.34,j==1)
    support_axis(a,'Absolute peak error (MN m)');a.set_ylim(bottom=0.)
    group_rows(b,['Either','Wrong','Miss','Answered']);ref(b,vert=True)
    b.set_xlabel('Extended minus base (pp)');xpad(b)
    group_rows(c,['Base','Extended','All four'])
    c.set_xlabel('Admissible guard width (%)');xpad(c)
    group_rows(d,LABS);d.set_xlabel('Paths with a violation (%)');xpad(d)
    dual(a);dual(b)
    above(c,[key(n,co,mk,'--'if not j else'-')for j,(_,n,co,mk) in enumerate(MARKS)])
    dual(d,MARKS)
    for k,t in zip('abcd',[da,db,dc,dd]):p.data(k,t)
    p.finish()
def resolution():
    p=Plate('S41',356);u=W/2
    a=p.at('a',0,0,u,176,(45,22,12,32))
    b=p.at('b',u,0,u,176,(45,22,12,32))
    c=p.at('c',0,179,u,177,(45,22,12,32))
    d=p.at('d',u,179,u,177,(38,22,12,43))
    raw=p.read(RA+'peak_changes.csv');assert len(raw)==400
    cross=p.read(RA+'crossings.csv')
    terms=[('combined','Solve',BLUE,'o','-'),('record','Output',RED,'^','--'),('total','Both',PLUM,'s','-.')]
    for j,(k,n,co,mk,st)in enumerate(terms[:2]):
        for i,e in enumerate(SUP):
            q=select(raw,ell=e)
            dotrange(a,i,col(q,k),co,mk,(j-.5)*.32,j==1)
    dual(a,[v[:4]for v in terms[:2]]);support_axis(a,'Signed change (MN m)');ref(a)
    p.data('a',raw)

    for j,(ls,es,co,mk)in enumerate([('Base',[10,22.5],BLUE,'o'),('Extended',[7.5,30],RED,'^')]):
        vals=[q for q in raw if float(q['ell'])in es]
        curve(b,col(vals,'combined'),col(vals,'record'),co,mk,None,open=j==1,size=2.55,markeredgewidth=.53)
    above(b,[sample('Base',BLUE),sample('Extended',RED,'^',True)])
    axes(b,'Solve change (MN m)','Output change (MN m)');nice(b,5);nice(b,5,'x')
    ref(b,vert=True);ref(b)
    p.data('b',raw)
    pts=[]
    for j,(k,n,co,mk,st) in enumerate(terms):
        v=np.sort(abs(col(raw,k)))[::-1];rank=np.arange(len(v))+1.
        curve(c,rank,v,co,None,st)
        pts.extend(dict(term=k,rank=i,absolute=z)for i,z in zip(rank,v))
    c.set_xscale('log');logticks(c,'x',[1,5,20,100,400])
    axes(c,'Rank by absolute change','Magnitude (MN m)',xr=(.93,435),yr=(0,c.get_ylim()[1]))
    above(c,[key(n,co,None,st) for k,n,co,mk,st in terms])
    p.data('c',pts)
    limits=sorted(set(col(cross,'cut')));ds=[]
    for v in limits:
        q=select(cross,cut=float(v));assert len(q)==400
        ds.append(dict(limit=v,side=int(sum(col(q,'sign'))),edge=int(sum((col(q,'low_edge')+col(q,'high_edge'))>0)),
                       conflict=int(sum(col(q,'conflict')))))
    for j,(k,co,mk) in enumerate([('side',RED,'^'),('edge',GOLD,'s')]):
        d.vlines(np.arange(len(ds))+(j-.5)*.37,0,col(ds,k),colors=hue(co,.72),lw=1.3)
        curve(d,np.arange(len(ds))+(j-.5)*.37,col(ds,k),co,mk,None,open=j==1)
    above(d,[sample('Direction',RED,'^'),sample('Obligation',GOLD,'s',True)])
    axes(d,'Threshold (MN m)','Straddling requests',np.arange(len(ds)),xr=(-.6,len(ds)-.4))
    d.set_xticklabels(['%g'%v for v in limits],rotation=55,ha='right',rotation_mode='anchor')
    d.set_ylim(-.3,d.get_ylim()[1]+.25);nice(d,6,integer=True)
    p.data('d',ds)
    for ax in (b,c,d):visible(ax)
    p.finish()
def family():
    p=Plate('S42',365);u=W/2.
    a=p.at('a',0,0,u,177,(40,22,10,43))
    b=p.at('b',u,0,u,177,(39,22,13,43))
    c=p.at('c',0,180,u,185,(62,23,11,33),'x')
    d=p.at('d',u,180,u,185,(62,23,12,33),'x')
    q=select(p.read(RA+'performance.csv'),method='spectrum',support='all',reference='joint')
    cuts=sorted(set(float(r['cut']) for r in q if r['cut'].isnumeric()))
    series=[('original','Carried',GREY,'s',':'),('joint','Recalibrated',BLUE,'o','-')]
    data=[]
    for j,(ca,n,co,mk,st) in enumerate(series):
        items=[single(q,calibration=ca,rule='decision',cut='%g'%t)for t in cuts]
        assert all(published(r) for r in items)
        for ax,vals in [(a,col(items,'wrong_paths')),(b,100.*(1.-col(items,'answer')/col(items,'requests')))]:
            curve(ax,np.arange(len(cuts))+(j-.5)*.33,vals,co,mk,st,open=j==0,size=3.9)
        data+=items
    for ax,k,y in zip([a,b],'ab',['Wrong direction (%)','Requests deferred (%)']):
        xt=np.arange(len(cuts))
        axes(ax,'Threshold (MN m)',y,xt,xr=(-.67,13.67));nice(ax,5,integer=True)
        ax.set_xticklabels(['%g'%v for v in cuts],rotation=55,ha='right',rotation_mode='anchor')
        above(ax,[key(n,co,mk,st,open=j==0)for j,(_,n,co,mk,st)in enumerate(series)])
        p.data(k,data);visible(ax)
    g=select(p.read(DV+'calibration.csv'),method='spectrum',reference='joint',support='all')
    ks=['230','grid','continuous'];labels=['230','14 values','Continuum']
    gc=[single(g,cut=t)for t in ks];group_rows(c,labels)
    for i,r in enumerate(gc):
        al,ar=100*float(r['left']),100*float(r['right'])
        c.hlines(i,min(al,ar),max(al,ar),color=TEAL if al<ar else PLUM,lw=1.15,linestyle='-'if al<ar else'--')
        curve(c,[al],[i],BLUE,'o',None,size=4.8)
        curve(c,[ar],[i],GOLD,'s',None,True,size=4.8)
    above(c,[sample('Max. lower',BLUE),sample('Min. upper',GOLD,'s',True)])
    xpad(c);ref(c,vert=True);c.set_xlabel('Scaled bound (%)')
    p.data('c',gc)
    gd=[];group_rows(d,labels)
    for j,(r,n,co,mk)in enumerate([('decision','Direction',BLUE,'o'),('peak','Peak',PLUM,'^')]):
        for i,t in enumerate(ks):
            v=single(q,calibration='joint',cut=t,rule=r)
            assert published(v);gd.append(v);cp(d,i,v,co,mk,(j-.5)*.33,j==1)
    above(d,[sample('Direction',BLUE),sample('Peak',PLUM,'^',True)])
    xpad(d);d.set_xlabel('Paths with a violation (%)')
    p.data('d',gd)
    p.finish()
def controls():
    p=Plate('S43',350)
    a=p.at('a',0,0,W/2,346,(66,22,12,32),'x')
    b=p.at('b',W/2,0,W/2,346,(66,22,12,32),'x')
    f=select(p.read(RA+'accuracy.csv'),support='all',reference='joint')
    h0=select(p.read(RA+'performance.csv'),support='all',reference='joint',cut='230',calibration='joint',rule='decision')
    group_rows(a,NAMES);group_rows(b,NAMES)
    for i,name in enumerate(METH):
        t=single(f,method=name)
        left=float(t['mae']);right=float(t['p90'])
        a.hlines(i,min(left,right),max(left,right),colors=BORDER,lw=1.)
        curve(a,[left],[i],BLUE,'o',None,size=4.2)
        curve(a,[right],[i],PLUM,'^',None,True,size=4.4)
        t=single(h0,method=name);assert published(t)
        for j,(s,co,mk)in enumerate([('wrong',RED,'o'),('miss',GOLD,'s')]):
            cp(b,i,t,co,mk,(j-.5)*.317,j==1,s)
    xpad(a);xpad(b)
    a.set_xlabel('Worst-reference error (MN m)')
    b.set_xlabel('Affected paths (%)')
    above(a,[sample('Mean',BLUE),sample('90th percentile',PLUM,'^',True)])
    above(b,[sample('Wrong',RED),sample('Required miss',GOLD,'s',True)])
    p.data('a',f);p.data('b',h0);p.finish()
if __name__=='__main__':
    transfer();resolution();family();controls()
