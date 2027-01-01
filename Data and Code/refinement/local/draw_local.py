from pathlib import Path
import argparse,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'figures'))
from style import *
BASE=HERE/'tables'

def take(plate,name,**attrs):
    path='refinement/local/tables/'+name+'.csv'
    f=BASE/(name+'.csv')
    plate.sources[path]=dict(location=path,sha256=digest(f))
    table=readrows(f)
    return select(table,**attrs)if attrs else table

def finish(p):
    p.finish()
    row=json.loads((CHECK/(p.num+'.json')).read_text('utf-8-sig'))
    if row['outside']or row['text_overlap']or any(z['possible']for z in row['legends']):
        print(row['outside'],row['text_overlap'],[z for z in row['legends']if z['possible']])
        raise ValueError('Inspect layout for '+p.num)
    print(p.num,flush=True)

def top(ax,g,x=.5,y=1.05,n=None,**options):
    args=dict(columnspacing=.88,handletextpad=.38,handlelength=1.33,fontsize=8.15)
    args.update(options)
    return above(ax,g,n,x=x,y=y,**args)



from matplotlib.ticker import MaxNLocator
TAGS=['yt041','yt069','yt027','yt035']
STYLES=[('041',BLUE,'o','-'),('069',PLUM,'D','--'),('027',GOLD,'s',':'),('035',TEAL,'v','-.')]
GRID=['D4N4_M4_C0','D8N4_M4_C0','D4N8_M4_C0','D8N8_M4_C0']
MOD=['D8N8_M%d_C0'%n for n in (0,2,4,6,8)]+['D8N8_M8_C1']
ORDER=GRID[:3]+MOD

def trim(ax,nums,n=5,axis='y',zero=True):
    x=np.asarray(nums).ravel()
    assert np.isfinite(x).all()
    u=x.min();v=x.max()
    if zero:u=min(0,u);v=max(0,v)
    pad=.09*(v-u)if u!=v else 1.
    lo,hi=u-pad,v+pad
    q=ax.xaxis if axis=='x'else ax.yaxis
    ticks=MaxNLocator(n,min_n_ticks=3).tick_values(lo,hi)
    q.set_ticks([float(v)for v in ticks if lo<=v<=hi])
    (ax.set_xlim if axis=='x'else ax.set_ylim)(lo,hi)

def diag(ax,rows,keys,labels,field,unit,ylabel,shift=0,connect=False):
    ticks=np.arange(len(keys))
    results=[]
    for i,((name,c,m,ls),tag)in enumerate(zip(STYLES,TAGS)):
        values=[(float(single(rows,tag=tag,config=k)[field])-shift)/unit for k in keys]
        where=ticks+(i-1.5)*(.07 if connect else .145)
        curve(ax,where,values,c,m,ls if connect else None,open=i in (1,2),size=4.15)
        results.append(values)
    ax.set_xticks(ticks,labels)
    ax.set_xlim(-.49,ticks[-1]+.49)
    trim(ax,results)
    ax.set_ylabel(ylabel)
    ref(ax)
    top(ax,[key(n,c,m,ls if connect else None,open=i in (1,2)) for i,(n,c,m,ls)in enumerate(STYLES)])

def panel99():
    p=Plate('S99',450)
    hw=(W-2)/2
    a=p.at('a',0,0,hw,146,(39,22,9,24))
    b=p.at('b',hw+2,0,hw,146,(42,22,10,24))
    c=p.at('c',0,148,hw,145,(39,22,9,24))
    d=p.at('d',hw+2,148,hw,145,(42,22,10,24))
    e=p.at('e',0,295,hw,155,(39,22,9,30))
    f=p.at('f',hw+2,295,hw,155,(42,22,10,30))
    src=take(p,'full_trace',used=1)
    assert len(src)==36
    def request(keys):
        return [{n:r[n] for n in ['tag','ell','config','peak_Nm','peak_tick','native_margin_Nm','common_Nm','native_gain_Nm']}
            for k in keys for t in TAGS for r in [single(src,tag=t,config=k)]]
    gr=request(GRID);mc=request(MOD)
    p.data('a',gr);p.data('c',mc)
    diag(a,gr,GRID,[k[:4]for k in GRID],'native_margin_Nm',1e6,'Peak margin (MN m)')
    diag(c,mc,MOD,['M0','M2','M4','M6','M8','M8 C1'],'native_margin_Nm',1e6,'Peak margin (MN m)',connect=True)
    inter=take(p,'full_interaction')
    p.data('b',inter)
    vals=[]
    for i,(lab,col0,m,co)in enumerate([('Native','native','o',TEAL),('1.25 ms','common','s',PLUM)]):
        x=np.arange(len(TAGS))+(i-.5)*.24
        y=[float(single(inter,clock=col0,tag=k)['interaction_Nm'])/1e3 for k in TAGS]
        vals.append(y)
        b.vlines(x,0,y,color=co,lw=1.05)
        curve(b,x,y,co,m,None,open=i==1,size=4.2)
    ref(b)
    top(b,[sample('Native',TEAL),sample('1.25 ms',PLUM,'s',True)])
    b.set_ylabel('Interaction (kN m)')
    b.set_xticks(range(4),[k[2:]for k in TAGS]);b.set_xlim(-.5,3.5)
    trim(b,vals)

    pairs=take(p,'full_pairs',contrast='main',used=1)
    assert len(pairs)==4
    p.data('d',pairs)
    x=np.arange(4);values=[]
    for dx,m,co,s in ((-.17,'held_signed_Nm',BLUE,'o'),(0,'reselection_Nm',GOLD,'s'),(.17,'delta_Nm',PLUM,'D')):
        y=col([single(pairs,tag=k)for k in TAGS],m)/1e6
        values.append(y)
        d.vlines(x+dx,0,y,color=co,lw=1.02)
        curve(d,x+dx,y,co,s,None,open=s=='s',size=4.15)
    assert np.all(col(pairs,'reversal_Nm')==0)and np.all(col(pairs,'sampling_Nm')==0)
    d.set_xticks(x,[k[2:]for k in TAGS]);d.set_xlim(-.5,3.5)
    trim(d,values)
    ref(d);d.set_ylabel('Peak change (MN m)')
    top(d,[sample('Held',BLUE),sample('Reselected gain',GOLD,'s',True),sample('Net',PLUM,'D')])
    reg=take(p,'full_windows',tag='yt069')
    mark=int(single(src,tag='yt069',config=MOD[2])['peak_tick'])
    reg=[r for r in reg if abs(int(r['tick'])-mark)<=40]
    p.data('e',[dict(**r,offset_us=(int(r['tick'])-mark)*625)for r in reg])
    ylist=[]
    for i,(k,label,co,ls) in enumerate([(MOD[2],'M4',RED,'-'),(MOD[3],'M6',PLUM,'--'),(MOD[5],'M8 C1',TEAL,'-.')]):
        y=(abs(col(reg,k))-230000000)/1e3
        x=(col(reg,'tick')-mark)*.625
        curve(e,x,y,co,None,ls,lw=1.05)
        at=int(np.argmax(y))
        assert int(reg[at]['tick'])==int(single(src,tag='yt069',config=k)['peak_tick'])
        curve(e,[x[at]],[y[at]],co,['o','D','s'][i],None,size=3.6,open=True)
        ylist.extend(y)
    ref(e,0);ref(e,0,BORDER,True,':')
    axes(e,'Time from M4 peak (ms)','Margin (kN m)',[-24,-12,0,12,24],xr=(-25,25))
    trim(e,[0,*ylist],zero=False)
    top(e,[key('M4',RED,'o','-',open=True),key('M6',PLUM,'D','--',open=True),key('M8 C1',TEAL,'s','-.',open=True)])
    audit=take(p,'full_legality')
    p.data('f',[single(audit,tag=t,config=k)for t in TAGS for k in ORDER])
    codes={'LD':(TEAL,'v'),'DH':(RED,'^'),'D':(GREY,'o')}
    series=set()
    f.grid(False)
    for j,t in enumerate(TAGS):
        if j%2==0:f.axhspan(j-.48,j+.48,color=LIGHT,zorder=-2,lw=0)
        for i,k in enumerate(ORDER):
            row=single(audit,tag=t,config=k)
            name=row['replace'];series.add(name)
            co,m=codes[name]
            curve(f,[i],[j],co,m,None,size=5.2,open=name=='D')
    marks=['4/4','8/4','4/8','0','2','4','6','8','8+']
    ref(f,2.5,BORDER,True,'-',.82)
    f.set_xticks(range(9),marks)
    f.set_yticks(range(4),[k[2:]for k in TAGS])
    axes(f,'D/N at M4             Modes at D8N8','Path',xr=(-.5,8.5),yr=(3.5,-.5),grid=None)
    top(f,[sample(s,co,m,s=='D')for s,(co,m)in codes.items()if s in series])
    finish(p)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description='Four near-threshold requests under time, mesh, modal and coupling changes.')
    ap.add_argument('--tables',type=Path,default=BASE)
    ap.add_argument('--only',nargs='*',type=int)
    cmd=ap.parse_args();BASE=cmd.tables
    available=sorted(int(k[5:])for k in globals()if k.startswith('panel')and k[5:].isdigit())
    for num in cmd.only or available:globals()['panel'+str(num)]()



