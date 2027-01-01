from pathlib import Path
import argparse,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'figures'))
from style import *
BASE=HERE/'tables'

def take(plate,name,**attrs):
    path='refinement/communication/tables/'+name+'.csv'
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



def panel101():
    p=Plate('S101',469)
    hw=(W-4)/2
    a=p.at('a',0,0,hw,153,(42,22,7,34))
    b=p.at('b',hw+4,0,hw,153,(43,22,8,34))
    c=p.at('c',0,155,hw,153,(42,22,7,32))
    d=p.at('d',hw+4,155,hw,153,(43,22,8,32))
    e=p.at('e',0,311,hw,158,(42,22,7,35))
    f=p.at('f',hw+4,311,hw,158,(43,22,8,35))
    starts=[4,8,12]
    trace=take(p,'full_trace',used=1)
    nc=lambda i,j:f'D{i}H{j}'
    full=[(4,2),(4,4)]+[(i,j)for i in starts[1:]for j in (2,4,i)]
    assert len(trace)==4*len(full) and len(set(full))==len(full)
    def pr(tag,case):
        return single(trace,tag=tag,case=nc(*case))

    def groups(q,n,levels,names):
        q.set_xlim(-.5,n-.5)
        q.set_xticks(range(n),names)
        for j,(s,k,lab)in enumerate(levels):
            if j%2:q.axvspan(s-.5,s+k-.5,color=LIGHT,zorder=-4,lw=0)
            if j:ref(q,s-.5,BORDER,True,'-',.65)
            tr=q.get_xaxis_transform()
            q.plot([s-.36,s+k-.64],[-.158,-.158],transform=tr,lw=.58,c=BORDER,clip_on=False)
            label(q,s+(k-1)/2,-.24,lab,INK,8.4,ha='center',b=True,transform=tr)

    def marks(q,ys,delta=.17,bar=False,base=0.,size=4):
        for j,(t,co,m,_)in enumerate(STYLES):
            x=np.arange(len(ys[j]))+(j-1.5)*delta
            if bar:q.vlines(x,base,ys[j],color=hue(co,.82),lw=.87,zorder=2)
            curve(q,x,ys[j],co,m,None,open=j in (1,2),size=size,zorder=4)
        top(q,[sample(t,c0,m,j in (1,2)) for j,(t,c0,m,_)in enumerate(STYLES)])
    def margins(cells,code,q,name,yaxis):
        data=[];ys=[]
        for tag in TAGS:
            group=[pr(tag,v)for v in cells]
            ys.append([int(z[name])/1000 for z in group])
            data.extend([{k:r[k] for k in ('tag','ell','case','peak_Nm','peak_tick','margin_Nm','gain_Nm')}for r in group])
        p.data(code,data)
        trim(q,ys,n=5)
        groups(q,len(cells),[(next(i for i,k in enumerate(cells)if k[0]==s),
              sum(1 for x,y in cells if x==s),'D'+str(s)) for s in dict.fromkeys(x for x,y in cells)],
              ['H'+str(v)for u,v in cells])
        ref(q)
        marks(q,ys,.196 if len(cells)>6 else .158,bar=code=='d',
              size=3.6 if len(cells)>6 else 4.)
        q.set_ylabel(yaxis)
    margins(full,'a',a,'margin_Nm','Peak margin (kN m)')
    margins([t for t in full if t[0]>4],'d',d,'gain_Nm','Native peak gain (kN m)')

    update=[((i,2),(i,4))for i in starts]+[((i,4),(i,i))for i in starts[1:]]
    bb=[]
    ys=[]
    for tag in TAGS:
        q=[]
        for x,y in update:
            l,r=pr(tag,x),pr(tag,y)
            v=int(r['peak_Nm'])-int(l['peak_Nm'])
            bb.append(dict(tag=tag,ell=l['ell'],before=l['case'],after=r['case'],
                           left_Nm=l['peak_Nm'],right_Nm=r['peak_Nm'],change_Nm=v))
            q.append(v/1e3)
        ys.append(q)
    p.data('b',bb)
    trim(b,ys)
    groups(b,len(update),[(0,len(starts),'H2 to H4'),(len(starts),len(starts)-1,'H4 to each step')],
           ['D'+str(x[0])for x,y in update])
    ref(b)
    marks(b,ys,.155,bar=True)
    b.set_ylabel('Peak change (kN m)')

    src=take(p,'full_windows',tag='yt069')
    win=[z for z in src if abs(int(z['relative_tick']))<=96]
    assert len(win)==33
    xc=np.array([int(z['relative_tick'])/4.8 for z in win])
    cols0=[nc(g,4)for g in starts]
    p.data('c',[{k:z[k]for k in ['tag','ell','tick','relative_tick']+cols0}for z in win])
    handles=[];vs=[]
    for case,(co,mark,line) in zip(cols0,[(RED,'o','-'),(PLUM,'D','--'),(TEAL,'s','-.')]):
        values=[(abs(int(z[case]))-230000000)/1000 for z in win]
        ix=int(np.argmax(values))
        peak=single(trace,tag='yt069',case=case)
        if int(peak['peak_tick'])>=int(win[0]['tick']) and int(peak['peak_tick'])<=int(win[-1]['tick']):
            assert round(values[ix]*1000)==int(peak['margin_Nm'])-int(peak['gain_Nm'])
        curve(c,xc,values,co,None,line,lw=1.06)
        curve(c,[xc[ix]],[values[ix]],co,mark,None,open=True,size=4)
        vs+=values
        handles.append(key(case,co,mark,line,open=True))
    top(c,handles)
    trim(c,vs)
    ref(c);ref(c,0,BORDER,True,':')
    axes(c,'Time from D4H4 peak on 069 (ms)','Margin (kN m)',[-20,-10,0,10,20],xr=(-20.6,20.6))

    states=take(p,'full_states')
    moves=[(nc(i,2),nc(j,2),str(i)+'–'+str(j))for i,j in zip(starts,starts[1:])]
    moves+=[(nc(i,2),nc(i,4),'D'+str(i)) for i in starts]
    for code,ax,name,unit,scale,title in [
        ('e',e,'PC_PICommand','rad',1e6,'PI command RMS change (μrad)'),
        ('f',f,'WE_Vw','m/s',1e3,'Wind estimate RMS change (mm/s)')]:
        rr=[];yy=[]
        for tag in TAGS:
            vals=[]
            for left,right,_ in moves:
                v=single(states,tag=tag,left=left,right=right,field=name)
                assert v['unit']==unit and int(v['stride'])==12
                rr.append({k:v[k]for k in ['tag','ell','left','right','field','unit','stride','rms']})
                vals.append(scale*float(v['rms']))
            yy.append(vals)
        p.data(code,rr)
        s=len(starts)-1
        groups(ax,len(moves),[(0,s,'D pair at H2'),(s,len(starts),'H2 to H4')],[k for l,r,k in moves])
        lo=np.min(yy);hi=np.max(yy)
        assert lo>0
        bot,tip=lo*.76,hi*1.32
        ax.set_yscale('log')
        ax.set_ylim(bot,tip)
        ticks=[i*10.**j for j in range(-5,5)for i in (1,2,5) if bot<i*10.**j<tip]
        if len(ticks)>7:ticks=ticks[::2]
        ax.set_yticks(ticks,[f'{n:g}'for n in ticks])
        ax.minorticks_off()
        marks(ax,yy,.168)
        ax.set_ylabel(title)
    finish(p)

def panel102():
    p=Plate('S102',409)
    hw=(W-6)/2
    a=p.at('a',0,0,hw,244,(61,20,5,30),None)
    b=p.at('b',hw+6,0,hw,244,(47,20,6,29),None)
    c=p.at('c',0,246,hw,163,(35,22,6,39),None)
    d=p.at('d',hw+6,246,hw,163,(41,22,6,39),'y')
    sites=take(p,'full_categories',single=1)
    assert len(sites)==40
    p.data('a',sites)
    levels=['L','LD','D','DH','H']
    pal={'L':(MINT,LOW),'LD':(MINT,LOW),'D':(LIGHT,GREY),
         'DH':(FAWN,HIGH),'H':(FAWN,HIGH),'none':(LILAC,PLUM)}
    ys=[]
    for j,tag in enumerate(TAGS):
        for k,op in enumerate(('add','replace')):
            y=2*j+k
            ys.append(tag[2:]+'  '+op)
            for i,cl in enumerate(levels):
                q=single(sites,rule=op,tag=tag,low_class=cl)['outcome']
                bg,fg=pal[q]
                a.fill_between([i-.48,i+.48],y-.464,y+.464,color=bg,lw=0)
                label(a,i,y,'×' if q=='none'else q,c=fg,b=True,sz=9.25,ha='center')
        if j<3:ref(a,2*j+1.5,BORDER,False,'-',.6)
    a.set_xticks(range(5),levels);a.set_yticks(range(8),ys)
    axes(a,'Allowed actions of the new peak',None,xr=(-.5,4.5),yr=(7.5,-.5),grid=None)
    a.tick_params(length=0)
    note(a,.5,1.065,'×   No common action',PLUM,ha='center')

    cert=take(p,'full_disjoint')
    assert len(cert)==19
    p.data('b',cert)
    labs=[]
    for j,r in enumerate(cert):
        a0=int(r['left_lowest']);a1=int(r['right_highest'])
        assert a0>a1 and (int(r['active'])==27)==(j!=18)
        labs.append('%03d / %03d'%(int(r['old_left']),int(r['old_right'])))
        if j==18:b.axhspan(j-.5,j+.5,color=LILAC,lw=0,zorder=-10)
        elif j%2==0:b.axhspan(j-.5,j+.5,color=LIGHT,lw=0,zorder=-10)
        b.hlines(j,a1,a0,color=BORDER,lw=1.35)
        curve(b,[a0],[j],BLUE,'o',None,size=4.45)
        curve(b,[a1],[j],GOLD,'s',None,open=True,size=4.15)
        label(b,1.88,j,r['ell']+' m',c=PLUM if j==18 else GREY,sz=8.1,ha='center')
    ref(b,1.46,EDGE,True,'-',.8)
    b.set_xticks([-1,0,1],['L','D','H']);b.set_yticks(range(19),labs)
    b.tick_params(axis='y',length=0,labelsize=8.15)
    axes(b,'Action bound',None,xr=(-1.385,2.35),yr=(18.5,-.5),grid=None)
    top(b,[sample('Lower rank, min',BLUE),sample('Higher rank, max',GOLD,'s',True)],y=1.022,x=.46)
    src=take(p,'full_decisions')
    assert len(src)==54
    p.data('c',[{k:r[k]for k in ('method','masks','f_bad','failures')}for r in src])
    p.data('d',src)
    codes=levels[:3]
    order=[(x,y)for x in codes for y in codes]
    for ax in [c,d]:
        for x in (2.5,5.5):ref(ax,x,BORDER,True,'-',.72)
        ax.axvspan(2.5,5.5,color=LIGHT,zorder=-5,lw=0)
        ax.set_xticks(range(9),[y for x,y in order],fontsize=8.3)
        ax.set_xlim(-.5,8.5)
        for x,mark in zip((1,4,7),codes):
            ax.plot([x-1.33,x+1.33],[-.151,-.151],transform=ax.get_xaxis_transform(),lw=.65,c=BORDER,clip_on=False)
            label(ax,x,-.233,mark,INK,8.5,ha='center',b=True,transform=ax.get_xaxis_transform())
        note(ax,-.055,-.083,'069',INK,8.4,ha='right')
        note(ax,-.055,-.233,'041',INK,8.4,ha='right',b=True)
    c.grid(axis='y')
    c.set_yticks(range(2,7))
    c.set_ylim(1.58,6.42)
    c.set_ylabel('Failed paths')
    d.set_yscale('log');d.set_ylim(.19,32)
    d.set_yticks([.25,.5,1,2,4,8,16,32],['0.25','0.5','1','2','4','8','16','32'])
    d.minorticks_off()
    d.set_ylabel('Worst tail per 10 000')
    xx=np.arange(9)
    for k,(m,n,co,sym)in enumerate([('spectrum','Spectrum',BLUE,'o'),('finite','Finite',RED,'s')]):
        groups=[[single(src,method=m,masks='|'.join([x,y,'D',z]))for z in ('D','DH','H')]for x,y in order]
        assert all(group[0]['upper']==group[1]['upper'] and len(set(r['f_bad']for r in group))==1 for group in groups)
        y=np.array([int(g[0]['f_bad']) for g in groups])
        curve(c,xx+(k-.5)*.27,y,co,sym,None,open=False,size=4.35)
        for a0,gidx in enumerate([0,2]):
            loc=xx+(k-.5)*.31
            y=[float(g[gidx]['upper'])*10000 for g in groups]
            curve(d,loc,y,co,sym,None,open=a0==1,size=4.05)
        for xi,g in zip(xx+(k-.5)*.31,groups):
            d.vlines(xi,float(g[2]['upper'])*10000,float(g[0]['upper'])*10000,lw=.78,color=hue(co,.7),zorder=1)
    top(c,[sample('Spectrum',BLUE),sample('Finite memory',RED,'s',False)])
    top(d,[sample('035 permits D',INK),sample('035 requires H',INK,'o',True)])
    finish(p)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description='Response and admissible actions at four requests under changes in both time intervals.')
    ap.add_argument('--tables',type=Path,default=BASE)
    ap.add_argument('--only',nargs='*',type=int)
    cmd=ap.parse_args();BASE=cmd.tables
    available=sorted(int(k[5:])for k in globals()if k.startswith('panel')and k[5:].isdigit())
    for num in cmd.only or available:globals()['panel'+str(num)]()





