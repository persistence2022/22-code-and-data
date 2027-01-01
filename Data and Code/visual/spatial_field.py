from panel import *
BUDS=[1,2,4,8,16,32,64]
ACQ=['origin','anchor','neighbours','rank','sep05','sep2','sep4']
LABELS=['Grid','Start','Local','Rank','0.5 s','2 s','4 s']
FCLR=[(GREY,'o',':'),(BLUE,'s','-.'),(PLUM,'D','--'),(TEAL,'o','-'),(GOLD,'v','-.'),(RED,'^','--'),(INK,'P',':')]
PLOT={'P':('Parked',GREY,'D','--'),'R':('Rated',BLUE,'o','-')}
def row(r,s,k):
    return single(r,scheme=ACQ[s],budget=k)
def ticks(a):
    cats(a,LABELS);a.tick_params(axis='x',labelsize=8.2)
def by_order(a,r,k,subset,scale=1.):
    handles=[]
    for i in subset:
        co,mk,ls=FCLR[i]
        y=np.array([float(row(r,i,bud)[k])for bud in BUDS])*scale
        curve(a,np.arange(7),y,co,mk,ls,open=i in (1,2,5),size=3.6)
        handles.append(key(LABELS[i],co,mk,ls,ms=3.6,open=i in (1,2,5)))
    above(a,handles,handlelength=1.35,handletextpad=.42,columnspacing=.9)
    cats(a,[str(t)for t in BUDS]);a.set_xlabel('Readings per window')
def allrows(t,rel='matched',scope='all'):return select(t,relation=rel,scope=scope)
def statuses(a):
    above(a,[key(name,c,m,s,open=(k=='P'),ms=3.7)for k,(name,c,m,s)in PLOT.items()])
def retrieval():
    p=Work('S107',462)
    ax=p.layout(3,2,pad=(42,22,11,32))
    z=allrows(p.csv('field/summary'))
    for i,g in enumerate(['P','R']):
        s=select(z,record=g)
        assert len(s)==49 and np.all(col(s,'n')==56)
        for j,(k,subset,yl)in enumerate([('exact',[2,3,5],'Exact peak hits'),('worst',[1,3,5],'Smallest peak ratio'),('mean_lift',[0,3,5],'Mean gain over shifts')]):
            a=ax[j*2+i]
            by_order(a,s,k,subset)
            axes(a,None,PLOT[g][0]+'   '+yl.lower())
            if k=='exact':
                a.set_ylim(-2.,59.);standard(a,yt=[0,14,28,42,56])
            if k=='worst':
                low=min(float(x[k])for x in s if x['scheme']in [ACQ[q]for q in subset])
                span=max(.1,1.-low)
                a.set_ylim(.88,1.005);standard(a,yt=[.88,.91,.94,.97,1.])
            if k=='mean_lift':
                ref(a,0,GREY,ls=':');nice(a,4)
            p.data(chr(97+j*2+i),[{z:r[z]for z in ('record','scheme','budget','n',k)}for r in s if r['scheme']in [ACQ[q]for q in subset]])
    p.finish()
def robustness():
    p=Work('S108',476)
    a,b,c,d,e,f=p.layout(3,2,pad=(42,23,12,34))
    r=p.csv('field/summary')
    h=p.csv('field/budgets')
    z=select(allrows(r),budget=8)
    z0=select(allrows(r,'orthogonal'),budget=8)
    for k,ax,rows in [('a',a,z),('b',b,z0)]:
        for j,g in enumerate(['P','R']):
            nm,co,mk,ls=PLOT[g]
            xx=np.arange(7)+(j-.5)*.32
            for t,x in enumerate(xx):
                w=row(select(rows,record=g),t,8)
                lo,mi,hi=[float(w[q])for q in ('worst','q10','median')]
                solid(ax,[x,x],[lo,hi],co,lw=1.06)
                solid(ax,[x-.07,x+.07],[lo,lo],co,lw=.97)
                point(ax,x,mi,co,'_',6.)
                point(ax,x,hi,co,mk,3.92,open=j==0)
        ticks(ax)
        axes(ax,'Selection rule',('Same'if ax is a else'Cross')+' bearing ratio',
             yt=[0,.25,.5,.75,1],yr=(-.035,1.045))
        above(ax,[sample('Parked',GREY,'D',True),sample('Rated',BLUE),sample('10th pct.',INK,'_',ms=6.)],
              handlelength=.98,columnspacing=.84)
        p.data(k,rows)
    for i,(ax,g)in enumerate([(c,'P'),(d,'R')]):
        t=select(h,record=g,budget=8,relation='matched')
        for j,v in enumerate(['rank','sep2']):
            cl,mk,ls=FCLR[3+2*j]
            case=select(t,scheme=v)
            original=col(case,'ratio');worst=col(case,'d10_min')
            assert np.all(worst<=original)
            xx=np.sort(100*(original-worst))
            x=np.r_[0,xx,max(2.,100*max(col(z,'max_loss100')))]
            y=np.searchsorted(xx,x,'right')*100/len(xx)
            ax.step(x,y,color=cl,ls=ls,where='post',lw=1.11)
            ii=np.searchsorted(y,np.arange(10,100,15))
            dots(ax,x[ii],y[ii],cl,mk,open=j==1,size=3.72)
        axes(ax,'Loss (percentage points)',PLOT[g][0]+'   cumulative share (%)',yt=[0,25,50,75,100],yr=(-4,105))
        zz=[t0 for t0 in t if t0['scheme']in ['rank','sep2']]
        maximum=max(float(t0['ratio'])-float(t0['d10_min'])for t0 in zz)*100
        ax.set_xlim(-.028*maximum,maximum*1.04)
        ax.set_xticks([x for x in ax.get_xticks()if 0.<=x<maximum*1.04])
        above(ax,[key('Rank',*FCLR[3]),key('2 s',*FCLR[5],open=True)])
        p.data(chr(99+i),zz)
    for j,(key0,ax,metric,ylab)in enumerate([('e',e,'exact','Exact hits (%)'),('f',f,'worst100_min','Smallest offset ratio')]):
        data=[]
        for k,g in enumerate(['P','R']):
            nm,co,mk,ls=PLOT[g]
            for i,scope in enumerate(['all','first12']):
                t=select(allrows(r,scope=scope),record=g,budget=8)
                data+=t
                xx=np.arange(7)+(2*k+i-1.5)*.168
                yy=np.array([float(row(t,u,8)[metric])for u in range(7)])
                if metric=='exact':yy*=100./float(t[0]['n'])
                dots(ax,xx,yy,co,mk if not i else '^',open=i==1,size=3.66,mew=.81)
        ticks(ax);axes(ax,'Selection rule',ylab)
        if not j:standard(ax,yt=[0,25,50,75,100]);ax.set_ylim(-4,104)
        else:ax.set_ylim(-.03,1.045);standard(ax,yt=[0,.25,.5,.75,1])
        above(ax,[sample('P14',GREY,'D'),sample('P12',GREY,'^',True),sample('R14',BLUE),sample('R12',BLUE,'^',True)],handlelength=1.,handletextpad=.31,columnspacing=.88)
        p.data(key0,data)
    p.finish()
if __name__=='__main__':main({'S107':retrieval,'S108':robustness})
