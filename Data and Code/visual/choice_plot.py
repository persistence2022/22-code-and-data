from group import *

def top(ax,handles,lines=False):
    above(ax,handles,columnspacing=1.2 if lines else 1.08,
          handlelength=1.66 if lines else .92,handletextpad=.38,fontsize=8.35)

def agreement():
    p=Work('S145',517)
    a,b,c,d,e,f=p.layout(3,2,pad=(42,23,11,33))
    take=lambda name:p.read('agreement/'+name+'.csv')
    z=select(take('units'),group='Z')
    assert len(z)==512 and len(set((r['tag'],r['ell']) for r in z))==512
    guards=take('calibration')
    xs,ys=[1000*float(single(guards,source=m)['lo']) for m in 'sf']
    assert all(int(r['f_action']) in (0,int(r['s_action'])) for r in z)
    small=[]
    for r in z:
        x,y=[1000*abs(float(r[k+'_z']))for k in 'sf']
        kind='both' if int(r['f_action']) else 's_only' if int(r['s_action']) else 'neither'
        if max(x,y)>16:
            assert kind=='both'
            continue
        small.append(dict(**r,x=x,y=y,category=kind))
    assert len(small)==77 and len(select(small,category='s_only'))==43
    a.axhspan(0,ys,facecolor=hue(FAWN,.48),lw=0)
    ref(a,xs,BLUE,True,'--',.85)
    ref(a,ys,RED,False,'--',.85)
    handles=[]
    for g,label0,co,mk,op in [('both','Both',TEAL,'D',True),('s_only','Spectral only',BLUE,'o',False),('neither','Neither',GREY,'s',True)]:
        part=select(small,category=g)
        dots(a,col(part,'x'),col(part,'y'),co,mk,op,3.64,mew=.82,zorder=3)
        handles.append(sample(label0,co,mk,op))
    top(a,handles)
    axes(a,'Spectral score (× 10³)','Finite memory score (× 10³)',
         xt=[0,4,8,12,16],yt=[0,4,8,12,16],xr=(-.38,16.4),yr=(-.55,16.55))
    p.data('a',small);p.data('a_calibration',guards)

    rows=select(take('curves'),group='Z',source='s',scope='calibrated')
    rows=by(rows,'answered');x=col(rows,'answered',int)
    assert np.all(np.diff(x)==1) and (x[0],x[-1])==(399,499)
    line=[]
    for k,nm,cl,mk,ls,op,offset in [('disagree','Requests',BLUE,'o','-',True,0),('parents','Paths',PLUM,'s','--',False,2)]:
        y=col(rows,k,int)
        solid(b,x,y,cl,ls,1.02)
        keep=np.where((((x-399-offset)%8==0)&(abs(x-461)>=3))|(x==461))[0]
        dots(b,x[keep],y[keep],cl,mk,op,3.45,mew=.84,zorder=3)
        line.append(key(nm,cl,mk,ls,open=op))
    top(b,line,True)
    ref(b,456,RED,True,':',.92)
    note(b,.591,.905,'456 answers',RED,8.25,'left')
    axes(b,'Spectral answers','Disagreements',xr=(396,502),yr=(0,61),xt=[400,420,440,460,480,500],yt=[0,15,30,45,60])
    p.data('b',rows)

    controls=select(take('minimum'),scope='all',source='s')
    items=[];legs=[]
    for j,g in enumerate('JYZ'):
        cl,mk,ls=CODES[g]
        data=[single(controls,level=t,group=g)for t in ('all','sign','length','cell')]
        y=col(data,'minimum_disagreements',int);assert np.all(np.diff(y)<=0)
        x=np.arange(4)+off(j,3,.19)
        c.vlines(x,0,y,colors=cl,lw=1.15,zorder=2)
        dots(c,x,y,cl,mk,j!=2,4.51,mew=1,zorder=3)
        legs.append(sample(g,cl,mk,j!=2));items+=data
    top(c,legs)
    cats(c,['One','Sign','Length','Cell'])
    axes(c,'Width groups','Minimum mismatches',yr=(-.62,12.17),yt=[0,3,6,9,12])
    p.data('c',items)

    data=select(take('witnesses'),group='Z',source='s',level='cell',scope='all',inverted=1)
    data=sorted(data,key=lambda r:abs(float(r['z_defer'])))
    assert len(data)==5 and all(int(r['min_disagreements'])==1 and not int(r['clashes']) for r in data)
    shown=[]
    for i,r in enumerate(data):
        def tag(s):return r[s+'_key'].split('/')[0][2:]
        lo,hi=[abs(float(r['z_'+k]))*1000 for k in ['answer','defer']]
        assert hi>lo
        shown.append(dict(**r,first=tag('defer'),second=tag('answer'),a_score=lo,d_score=hi))
    at=np.arange(len(shown))
    xlo=col(shown,'a_score');xhi=col(shown,'d_score')
    for y,u,v in zip(at,xlo,xhi):solid(d,[u,v],[y-.119,y+.119],BORDER,'-',1.14,zorder=2)
    dots(d,xhi,at+.119,GREY,'s',True,4.42,mew=1,zorder=3)
    dots(d,xlo,at-.119,TEAL,'D',False,3.97,zorder=3)
    top(d,[sample('Deferred',GREY,'s',True),sample('Answered',TEAL,'D')])
    d.set_yticks(at,[r['first']+' / '+r['second']for r in shown],fontsize=8.12)
    axes(d,'Spectral score (× 10³)','',xr=(6.78,13.66),xt=[7,8,9,10,11,12,13],yr=(-.46,4.50))
    p.data('d',shown)

    common=by(select(take('common'),group='Z'),'left')
    assert len(common)==106
    left=1000*col(common,'left')
    right=1000*col(common,'right')
    assert np.array_equal(right[:-1],left[1:])
    marks=[]
    for j,(field,(_,nm,cl,mk,ls))in enumerate(zip('sf',MODES)):
        v=col(common,field+'_fail',int)
        e.step(np.r_[left,right[-1]],np.r_[v,v[-1]],where='post',color=cl,ls=ls,lw=1.16,zorder=2.1)
        ix=np.flatnonzero(np.r_[True,v[1:]!=v[:-1]])
        pick=ix
        dots(e,left[pick],v[pick],cl,mk,False,4.05,mew=.9,zorder=3.+j*.15)
        marks.append(key(nm,cl,mk,ls,open=False))
    assert common[-1]['s_fail']==common[-1]['f_fail']
    point(e,right[-1],int(common[-1]['f_fail']),INK,'o',4.28,True,mew=.9,zorder=3.3)
    top(e,marks,True)
    axes(e,'Common width (× 10³)','Failed paths',xr=(8.72,23.21),yr=(-.36,5.59),
         xt=[9,12,15,18,21,23],yt=[0,1,2,3,4,5])
    p.data('e',common)

    eq=by(select(take('matched'),group='Z'),'answers')
    n=col(eq,'answers',int)
    y=col(eq,'delta',int)
    assert list(n)==list(range(404,457))
    assert list(n[y<0])==[439,440]
    ref(f,0,INK,False,'-',.8)
    hdl=[]
    for rule,ok,co,mk,op in [('Spectral',y<0,BLUE,'o',False),('Tied',y==0,GREY,'s',True),('Finite memory',y>0,RED,'^',False)]:
        f.vlines(n[ok],0,y[ok],color=hue(co,.72),lw=.86,zorder=2.23)
        dots(f,n[ok],y[ok],co,mk,op,2.66,mew=.71,zorder=3)
        hdl.append(sample(rule,co,mk,op))
    top(f,hdl)
    axes(f,'Answers per rule','Difference in failed paths',xt=[404,414,424,434,444,454],yt=[-1,0,1,2,3],
         xr=(402.3,457.7),yr=(-1.39,3.45))
    p.data('f',eq)
    p.finish()

if __name__=='__main__':main({'S145':agreement})

