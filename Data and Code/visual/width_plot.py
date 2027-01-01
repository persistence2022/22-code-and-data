from group import *
WIDTHS=[('two','Full',TEAL,'o','-'),('uniform25','1 Hz',PLUM,'s','--')]
def label_keys(ax,ls=True,overlap=False):
    h=[key(n,c,m,s if ls else None,open=i==1) for i,(_,n,c,m,s)in enumerate(WIDTHS)]
    if overlap:h.append(swatch('Shared',FAWN,GOLD))
    above(ax,h,handlelength=1.45,handletextpad=.34,columnspacing=.92)
def measured(p,k):
    return select(p.csv('widths/'+k),method='spectrum',group='Z')
def sweep(ax,r,y1,y2,L,H,low,high):
    band(ax,L,H,FAWN,True)
    q=col(r,'q')*100
    assert q[0]==low and float(r[-1]['until'])*100==high
    for j,(_,txt,cc,m,ls)in enumerate(WIDTHS):
        y=col(r,(y1,y2)[j])
        at=np.unique(np.searchsorted(q,np.linspace(low,high,11,endpoint=False)+.025*j,side='right')-1)
        ax.step(np.r_[q,high],np.r_[y,y[-1]],color=cc,lw=1.13,ls=ls,where='post')

        dots(ax,q[at],y[at],cc,m,j==1,3.43)
    ref(ax,L,GOLD,True,':',.86);ref(ax,H,GOLD,True,':',.86)
    ax.set_xlim(0.,high*1.035);nice(ax,5,'x');fix_ticks(ax,'x')
    nice(ax,5,integer=True);fix_ticks(ax)
    label_keys(ax,True,True)
    ax.set_xlabel('Guard width (%)')
def transfer():
    p=Work('S139',518.)
    a,b,c,d,e,f=p.layout(3,2,pad=(43,23,9,34))
    R=p.csv('widths/calibration')
    s=single(R,method='spectrum',archive='two')
    sp=single(R,method='spectrum',archive='uniform25')
    L=100.*float(sp['left']);H=100.*float(sp['right'])
    low=100.*float(s['left']);high=100.*float(s['right'])
    assert 0.<low<L<H<high
    first=[];lab=[]
    for i,(method,name)in enumerate([('spectrum','S'),('finite','F')]):
        for k,n,cc,m,ls in WIDTHS:
            r=single(R,method=method,archive=k);j=len(first)
            x=100.*float(r['left']);y=100.*float(r['right'])
            if x<y:solid(a,[x,y],[j,j],cc,lw=1.6)
            else:
                assert i==1 and k=='uniform25'and y<0
                point(a,(x+y)*.5,j,RED,'x',5.33,False,mew=1.42)
            point(a,x,j,cc,'o',4.68)
            point(a,y,j,cc,'s',4.56,True,mew=1.04)
            first.append(r);lab.append(name+'   '+n)
    band(a,L,H,FAWN,True);ref(a,0,GREY,True,':',.7)
    above(a,[sample('Lower',INK),sample('Upper',INK,'s',True),sample('Empty',RED,'x')],handlelength=.91)
    a.set_yticks(range(4),lab);a.set_ylim(3.47,-.47);a.set_xlim(-2.03,2.63)
    a.grid(False);nice(a,5,'x');fix_ticks(a,'x')
    a.set_xlabel('Calibration bound (%)')
    p.data('a',first)

    compare=select(measured(p,'exchange'),rule='joint')
    lim=0
    for j,(k,t,cc,m,ls)in enumerate(WIDTHS):
        rows=[single(compare,record=k,width_from=u[0])for u in WIDTHS]
        y=col(rows,'failed');lim=max(lim,max(y));x=np.array([0.,1.])+off(j,2,.054)
        curve(b,x,y,cc,m,ls,open=j==1,size=4.6)
        for u,r in zip(x,rows):
            label(b,u+(-.067 if j==0 else .067),int(r['failed']),r['failed']+'  ('+r['answered']+')',cc,8.12,
                  'right'if j==0 else 'left',b=True)
    label_keys(b)
    b.set_xticks([0.,1.],['From full','From 1 Hz']);b.set_xlim(-.508,1.49)
    b.set_ylim(0,lim+3);nice(b,5,integer=True);fix_ticks(b)
    b.set_xlabel('Source of width');b.set_ylabel('Failed paths')
    p.data('b',compare)
    r=select(measured(p,'stairs'),full_allowed='1');assert len(r)>10
    sweep(c,r,'full_bad','sparse_bad',L,H,low,high)
    c.set_ylabel('Failed paths');c.set_ylim(-.86,max(col(r,'sparse_bad'))*1.105)
    nice(c,5,integer=True);fix_ticks(c)
    sweep(d,r,'full_answer','sparse_answer',L,H,low,high)
    d.set_ylabel('Answered requests')
    def part(names):
        return [{x:item[x]for x in ('group','method','n','q','until','sparse_allowed',*names)} for item in r]
    p.data('c',part(['full_bad','sparse_bad','added','recovered','added_tags','recovered_tags']))
    p.data('d',part(['full_answer','sparse_answer','full_wrong','sparse_wrong','full_miss','sparse_miss']))

    events=measured(p,'cases')
    names=sorted({(r0['tag'],float(r0['ell_m']))for r0 in events})
    assert len({r0['tag']for r0 in events})==len(names)
    for r0 in events:
        j=0 if r0['archive']=='two'else 1
        k=names.index((r0['tag'],float(r0['ell_m'])))
        _,_,cc,m,ls=WIDTHS[j]
        h=k+off(j,2,.29)
        x,y=[100.*float(r0[t])for t in ('first','until')]
        if int(r0['action'])==0:cc=GOLD;m='D'
        solid(e,[x,y],[h,h],cc,lw=1.56)
        point(e,x,h,cc,m,4.03,False)
        point(e,y,h,cc,m,4.03,True,mew=.95)
    above(e,[key('Full',TEAL,'o'),key('1 Hz',PLUM,'s'),key('Omission at 1 Hz',GOLD,'D')],columnspacing=.78,handlelength=1.24)
    e.set_yticks(range(len(names)),['Z'+t[-3:]+'   '+('%g'%l)+' m'for t,l in names])
    pos=e.get_position();e.set_position([pos.x0+22./W,pos.y0,pos.width-22./W,pos.height])
    e.set_ylim(len(names)-.42,-.58);e.set_xlim(L-.023,H+.023)
    e.set_xlabel('Shared guard width (%)')
    e.grid(False);rowshade(e,len(names));nice(e,5,'x');fix_ticks(e,'x')
    p.data('e',events)
    count=measured(p,'fronts');q=select(count,domain='shared')
    budgets=col(q,'answers',int);assert np.all(np.diff(budgets)==1)
    for j,(nm,txt,cc,m,ls)in enumerate(WIDTHS):
        y=col(q,('full_bad','sparse_bad')[j])
        curve(f,budgets,y,cc,m,ls,open=j==1,size=4.13)
    label_keys(f);f.set_ylim(-.22,max(col(q,'sparse_bad'))+1)
    f.set_xticks(budgets[::2]);nice(f,5,integer=True);fix_ticks(f)
    f.set_ylabel('Failed paths');f.set_xlabel('Matched answer count')
    p.data('f',q)
    p.finish()
if __name__=='__main__':main({'S139':transfer})

