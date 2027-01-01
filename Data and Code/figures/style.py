import os,sys,math,io,zipfile,csv,json,hashlib
from pathlib import Path
from functools import lru_cache
HOME=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HOME/'src'))
from common import OUT,INPUTS,ROOT,SRC,np,digest,table,save_json,arrayfile,readrows,utc
from collections import defaultdict,Counter
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch,Rectangle
from matplotlib.ticker import MultipleLocator,FixedLocator,FuncFormatter,NullFormatter,MaxNLocator,LogLocator,ScalarFormatter
from matplotlib import font_manager as fm
from matplotlib.transforms import Bbox
import matplotlib.colors as mc
from matplotlib.text import Text
from itertools import combinations
from matplotlib.markers import MarkerStyle
W=180*72/25.4
FAMILY=os.environ.get('FIGURE_FONT','Times New Roman')
FACE=Path(fm.findfont(FAMILY,fallback_to_default=False))
INK='#19364B';GREY='#4B6071';GRAY=GREY;BORDER='#91A5B0';EDGE='#BDCED6';FAINT='#E9F0F3'
BLUE='#006CAE';RED='#C64412';TEAL='#007F70';PLUM='#75519C';GOLD='#A26E0E'
PALE='#E4F1F9';FAWN='#FAEADF';MINT='#DDF2ED';LILAC='#EFE9F6';WHITE='#FFFFFF';LIGHT='#F1F6F8'
LOW=TEAL;HIGH=RED;CONFLICT=PLUM;AMBIG=GREY;MISS=GOLD
CYCLE=[BLUE,RED,TEAL,PLUM,GOLD,GREY]
SUPPORT={0:(GREY,'s','--'),10:(BLUE,'o','-.'),22.5:(RED,'^','-')}
BASIS={'P4':(BLUE,'o','-'),'W3':(RED,'^','--')}
ACTION={'low':(LOW,'v'),'high':(HIGH,'^'),'defer':(GREY,'o'),'conflict':(PLUM,'X')}
TONE={'complete':TEAL,'limited':GOLD}
PC={'keep':GREY,'ratio':GOLD,'spectrum':BLUE,'spectrum_scaled':BLUE,'finite':RED,'finite_scaled':RED,
     'centered':TEAL,'matrix':PLUM,'matrix_scaled':PLUM,'linear':GOLD,'gaussian':TEAL}
GROUP={'test':(BLUE,'o','-'),'shift':(RED,'^','--'),'cal':(GREY,'s',':')}
OUTFIG=Path(os.environ.get('MONOPILE_FIGURES',ROOT.parent/'Figures'))
DATA=Path(os.environ.get('MONOPILE_PLOT_DATA',ROOT/'plot_data'))
CHECK=Path(os.environ.get('MONOPILE_FIGURE_LOG',OUT/'validation/figures'))
def setup():
    mpl.rcParams.update({'font.family':FAMILY,'font.size':8.5,'font.weight':'normal','text.color':INK,
        'axes.labelcolor':INK,'axes.edgecolor':INK,'axes.labelsize':8.85,'axes.labelpad':3.2,
        'axes.linewidth':.67,'axes.spines.top':False,'axes.spines.right':False,'axes.axisbelow':True,
        'axes.autolimit_mode':'data','axes.grid':False,'axes.unicode_minus':True,'axes.formatter.useoffset':False,
        'ytick.labelsize':8.25,'xtick.labelsize':8.25,'xtick.color':INK,'ytick.color':INK,
        'xtick.direction':'out','ytick.direction':'out','xtick.major.width':.6,'ytick.major.width':.6,
        'xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.major.pad':2.3,'ytick.major.pad':2.3,
        'xtick.minor.visible':False,'ytick.minor.visible':False,
        'grid.color':'#D6E1E6','grid.linewidth':.42,'grid.alpha':1.,
        'lines.linewidth':1.1,'lines.markersize':3.8,'lines.markeredgewidth':.72,
        'lines.solid_capstyle':'round','lines.dash_capstyle':'butt','lines.scale_dashes':False,
        'lines.dashed_pattern':[4.,2.25],'lines.dashdot_pattern':[4.,1.8,1.,1.8],
        'legend.fontsize':8.,'legend.frameon':False,'legend.handlelength':1.75,'legend.handletextpad':.5,
        'legend.borderaxespad':.4,'legend.borderpad':.22,'legend.columnspacing':1.12,'legend.labelspacing':.26,
        'legend.fancybox':False,'legend.framealpha':1.,'legend.edgecolor':'none',
        'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'monopile-support',
        'path.simplify':False,'path.snap':False,'figure.facecolor':'white','axes.facecolor':'white',
        'savefig.facecolor':'white','savefig.transparent':False,'hatch.linewidth':.46,
        'mathtext.fontset':'custom','mathtext.rm':FAMILY,'mathtext.it':FAMILY+':italic',
        'mathtext.bf':FAMILY+':bold','mathtext.bfit':FAMILY+':bold:italic','mathtext.default':'regular'})
setup()
def mid(rows,lo='lo',hi='hi',k=1.):
    return (col(rows,lo)+col(rows,hi))*.5*k
def col(r,k,dtype=float):
    return np.asarray([a[k]for a in r],dtype=dtype)
def select(r,**kw):
    return [a for a in r if all((float(a[k])==v if type(v)in (float,int)else a[k]==v)for k,v in kw.items())]
def single(r,**kw):
    z=select(r,**kw)
    if len(z)!=1:raise ValueError((len(r),kw,len(z)))
    return z[0]
def key(t,c=INK,m=None,s='-',lw=1.1,open=False,ms=4.1):
    return Line2D([],[],label=t,color=c,marker=m,markersize=ms,markeredgecolor=c,markerfacecolor=WHITE if open else c,
                  linestyle=s or 'none',linewidth=lw)
def sample(t,c,m='o',open=False,ms=4.3):return key(t,c,m,None,open=open,ms=ms)
def swatch(t,c,edge=None,hatch=None):
    return Patch(facecolor=c,edgecolor=edge if edge else c,label=t,hatch=hatch,linewidth=.5)
def legend(ax,handles,loc='upper left',n=1,xy=None,**kw):
    return ax.legend(handles=handles,loc=loc,ncol=n,bbox_to_anchor=xy,**kw)
def above(ax,handles,n=None,x=.5,y=1.04,**kw):
    return legend(ax,handles,'lower center',n or len(handles),xy=(x,y),borderaxespad=0,**kw)
def curve(ax,x,y,c=BLUE,m='o',s='-',open=False,lw=1.12,size=3.75,**kw):
    return ax.plot(x,y,color=c,marker=m,linestyle=s or 'none',markerfacecolor=WHITE if open else c,
         markeredgecolor=c,markersize=size,lw=lw,**kw)[0]
def ref(ax,value=0.,c=GREY,vert=False,ls='--',lw=.75,z=1.8):
    return (ax.axvline if vert else ax.axhline)(value,linestyle=ls,color=c,linewidth=lw,zorder=z)
def axes(ax,x,y,xt=None,yt=None,xr=None,yr=None,grid='y'):
    if x:ax.set_xlabel(x)
    if y:ax.set_ylabel(y)
    if xt is not None:ax.set_xticks(xt)
    if yt is not None:ax.set_yticks(yt)
    if xr is not None:ax.set_xlim(*xr)
    if yr is not None:ax.set_ylim(*yr)
    if grid:ax.grid(axis=grid)
    return ax
def nice(ax,n=5,axis='y',integer=False):
    (ax.xaxis if axis=='x'else ax.yaxis).set_major_locator(MaxNLocator(n,integer=integer,min_n_ticks=3))
def tagfile(code):
    s=str(code)
    return 'Figure_'+('S'+s[1:].zfill(2) if s[0]=='S'else s.zfill(2))
def value(x):
    if isinstance(x,np.generic):return x.item()
    if isinstance(x,np.ndarray):return x.tolist()
    return str(x)
def label(ax,x,y,t,c=INK,sz=8.25,ha='left',va='center',b=False,**kw):
    return ax.text(x,y,t,color=c,fontsize=sz,ha=ha,va=va,weight='bold'if b else'normal',**kw)
def note(ax,x,y,t,c=INK,sz=8.25,ha='left',va='center',b=False,**kw):
    return label(ax,x,y,t,c,sz,ha,va,b,transform=ax.transAxes,**kw)
def hue(c,p=.5):
    return mc.to_hex((1.-p)*np.ones(3)+p*np.asarray(mc.to_rgb(c)))
def reset():
    plt.close('all');setup()

class Plate:
    def __init__(self,num,height):
        reset();self.num=tagfile(num);self.H=height
        self.fig=plt.figure(figsize=(W/72.,height/72.),dpi=144)
        self.panels={};self.sources={};self.tables={};self.meta=[]
    def at(self,tag,x,y,w,h,pad=(40,21,9,30),grid='y'):

        l,t,r,b=pad
        ax=self.fig.add_axes([(x+l)/W,1-(y+h-b)/self.H,(w-l-r)/W,(h-t-b)/self.H])
        if grid:ax.grid(axis=grid)
        self.fig.text((x+2)/W,1-(y+9.2)/self.H,'('+tag+')',ha='left',va='center',weight='bold',fontsize=10.3)
        self.panels[tag]=ax;self.meta.append(dict(tag=tag,x=x,y=y,w=w,h=h,left=l,top=t,right=r,bottom=b))
        return ax
    def layout(self,nr=2,nc=2,pad=(40,21,10,31),gaps=(1.,1.),grid='y'):
        w=(W-(nc-1)*gaps[0])/nc;h=(self.H-(nr-1)*gaps[1])/nr
        return [self.at(chr(97+j*nc+i),i*(w+gaps[0]),j*(h+gaps[1]),w,h,pad,grid)
                for j in range(nr)for i in range(nc)]
    def read(self,path):
        if path.startswith('@'):
            f=INPUTS/'reference/compatibility.zip'
            name='results/'+path[1:]
            with zipfile.ZipFile(f)as z:b=z.read(name)
            self.sources[path]=dict(container='inputs/reference/compatibility.zip',member=name,
                                      sha256=hashlib.sha256(b).hexdigest())
            return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
        f=OUT/path
        self.sources[path]=dict(location='results/'+path,sha256=digest(f))
        return readrows(f)
    def binary(self,path):
        f=OUT/path;self.sources[path]=dict(location='results/'+path,sha256=digest(f))
        return np.load(f,allow_pickle=False)
    def data(self,k,rows):
        data=list(rows)
        assert k not in self.tables and len(data)
        self.tables[k]=data
    def outputs(self):
        return OUTFIG/(self.num+'.pdf'),OUTFIG/(self.num+'.svg')
    def finish(self):
        code=self.num.removeprefix('Figure_')
        if code in _R3NEW:_r3revise(self)
        self.contrast_work=[]
        for key in _R3COLOR.get(code,()):
            rows=list(_r3adjust(self.panels[key]))
            assert rows,(self.num,key)
            self.contrast_work.extend([dict(figure=self.num,panel=key,**r)for r in rows])
        self.fig.canvas.draw()
        ren=self.fig.canvas.get_renderer();text=[];out=[];labels=[]
        for a in self.fig.findobj(Text):
            if not a.get_visible()or not a.get_text()or a.get_alpha()==0:continue
            bb=a.get_window_extent(ren)
            if bb.width*bb.height<=0:continue
            s=tuple(float(x*.5)for x in bb.extents)
            info=dict(text=a.get_text(),size=a.get_fontsize(),bounds=s)
            text.append(info)
            if min(s[0],s[1],W-s[2],self.H-s[3])<-.2:out.append(info['text'])
        close=[]
        for a,b in combinations(text,2):
            box=Bbox.intersection(Bbox.from_extents(*a['bounds']),Bbox.from_extents(*b['bounds']))
            if box is not None and box.width>.7 and box.height>1.1:
                close.append((a['text'],b['text'],round(float(box.width),2),round(float(box.height),2)))
        for n,ax in self.panels.items():
            if ax.get_legend()is None:continue
            box=ax.get_legend().get_window_extent(ren)
            over=0
            for ln in ax.lines:
                if ln.get_path().transformed(ln.get_transform()).intersects_bbox(box,filled=False):over+=1
            for sc in ax.collections:
                offs=sc.get_offsets()
                if len(offs)>1:
                    pts=sc.get_offset_transform().transform(offs)
                    over+=int(((pts[:,0]>box.x0)&(pts[:,0]<box.x1)&(pts[:,1]>box.y0)&(pts[:,1]<box.y1)).sum())
            labels.append(dict(panel=n,box=[float(t*.5) for t in box.extents],possible=over))
        pdf,svg=self.outputs()
        OUTFIG.mkdir(exist_ok=True,parents=True);d=DATA/self.num;d.mkdir(exist_ok=True,parents=True)
        assert self.tables and self.sources and len(self.tables)>=len(self.panels)
        self.fig.savefig(pdf,metadata={'CreationDate':None,'Creator':'Matplotlib','Title':None})
        self.fig.savefig(svg,metadata={'Date':None})
        assert '<image ' not in svg.read_text('utf-8')
        import emf as metafile
        metafile.write(self.fig,pdf.with_suffix('.emf'))
        ink={}
        for k,r in self.tables.items():
            target=d/(k+'.csv');table(target,r);ink[k]=dict(rows=len(r),sha256=digest(target))
        save_json(d/'sources.json',dict(figure=self.num,source=self.sources,panels=ink))
        obj=dict(date=utc(),art=self.num,pdf=digest(pdf),svg=digest(svg),emf=digest(pdf.with_suffix('.emf')),mpl=mpl.__version__,font=FACE.name,
                 width=W,height=self.H,panels=self.meta,text=text,outside=out,text_overlap=close,legends=labels)
        save_json(CHECK/(self.num+'.json'),obj)
        print(self.num,len(self.panels),len(text),'bounds',out,'text',close[:5],'legend',[(t['panel'],t['possible'])for t in labels if t['possible']],flush=True)
        plt.close(self.fig)



_R3NEW=('04', 'S05', 'S20', 'S42', 'S46', 'S47', 'S59', 'S87', 'S94', 'S97', 'S102')
_R3COLOR={'09': 'd', '11': 'd', 'S10': 'abcd', 'S33': 'a', 'S36': 'd', 'S65': 'ab', 'S92': 'a', 'S93': 'e'}
def _r3shrink_left(ax,pts):
    pos=ax.get_position()
    ax.set_position([pos.x0+pts/W,pos.y0,pos.width-pts/W,pos.height])
def _r3modes(p,a):


    rows=p.tables['a_step']
    assert len(rows)==64
    a.clear()
    hh=[]
    for dt,co,m in [(.0025,BLUE,'s'),(.00125,PLUM,'D')]:
        u=select(rows,step_s=dt)
        assert len(u)==32 and all(float(z['damping'])==.01 for z in u)
        x=1000*(1-col(u,'exact'));y=1000*(1-col(u,'ABM4'))
        assert np.allclose(x,1000*(1-np.exp(-2*np.pi*col(u,'Hz')*.01*dt)),rtol=1.e-10,atol=1.e-11)
        assert x.min()>1 and x.max()<5.9 and y.min()>1 and y.max()<3.39
        curve(a,x,y,co,m,None,open=dt==.0025,size=3.45,zorder=3)
        hh.append(sample(str(dt*1000)+' ms',co,m,open=dt==.0025))
        j=col(u,'Hz')>35
        print('high band',dt,'ABM/analytic',(y[j]/x[j]).min(),(y[j]/x[j]).max(),flush=True)
    for r,ls,name in [(1,'--','Equal'),(.5,':','Half')]:
        end=min(5.97,3.42/r)
        curve(a,[.8,end],[.8*r,end*r],GREY,None,ls,lw=.85,zorder=1.)
        hh.append(key(name,GREY,None,ls))
    axes(a,'Exact decay per step (‰)','ABM4 decay per step (‰)',[1,2,3,4,5],[1,1.5,2,2.5,3],
         (.80,5.97),(.72,3.42),None)
    above(a,hh,handlelength=1.28,handletextpad=.4,columnspacing=.91)
    a.set_yticks([1,1.5,2,2.5,3],['1','1.5','2','2.5','3'])
    label(a,5.63,1.89,'35.4–36.1 Hz',INK,ha='right')
    label(a,5.63,1.57,'2.5 ms',BLUE,ha='right',b=True)
    a.plot([5.42,5.58],[2.07,2.69],color=EDGE,lw=.79)
def _r3revise(p):
    code=p.num[7:];axes0=p.panels
    a=axes0['a']
    if code=='04':
        tt=axes0['e'].get_legend().get_texts()
        assert [q.get_text()for q in tt][:2]==['$p$ = 0.8955','$p$ = 0.9045']
        for q in tt[:2]:q.set_text(q.get_text().replace('$p$ =','Multiplier'))
    elif code=='S05':
        axes0['d'].set_xlim(.077,25200)
    elif code=='S20':
        h=[sample(t,c,m,open=j%2==1)for j,(t,c,m)in enumerate([
            ('15.001 m',TEAL,'o'),('30.001 m',PLUM,'s'),('Pair',INK,'D'),
            ('Neutral',GOLD,'^'),('Base',GREY,'v')])]
        above(a,h,columnspacing=.66,handletextpad=.26,handlelength=.78,x=.44)
    elif code=='S42':
        for slot in 'ab':
            ax=axes0[slot];ll=list(ax.lines)
            assert len(ll)==2 and all(len(z.get_xdata())==14 for z in ll)
            for u in ll:u.set_linestyle('None')
            for ix in range(14):
                ax.plot([t.get_xdata()[ix]for t in ll],[t.get_ydata()[ix]for t in ll],
                        color=BORDER,lw=.87,zorder=1)
            above(ax,[sample('Carried',GREY,'s',True),sample('Recalibrated',BLUE,'o')])
            ax.set_xlabel('Threshold tested (MN m)')
    elif code=='S46':
        for slot in 'cd':
            ax=axes0[slot];ll=list(ax.lines)
            assert len(ll)==2
            for u in ll:u.set_linestyle('None')


            assert len(ax.collections)==2
            for side,art,colour in zip((-1,1),list(ax.collections),(BLUE,RED)):
                segments=np.array(art.get_segments(),copy=True)
                assert segments.shape==(4,2,2)
                segments[:,:,0]+=.095*side
                art.set_segments(segments)
                xc=segments[:,:,0].ravel()
                ax.hlines(segments[:,:,1].ravel(),xc-.034,xc+.034,colors=colour,lw=.67)
            above(ax,[sample('Standard',BLUE),sample('Refined',RED,'^',True)])
    elif code=='S47':
        axes0['c'].set_yticks([.00001,.0001,.001,.01],['10⁻⁵','10⁻⁴','10⁻³','10⁻²'])
    elif code=='S59':
        f=axes0['f']
        count=0
        for art in f.collections:
            if not hasattr(art,'get_segments') or not np.isclose(art.get_linewidths()[0],1.19):continue
            seg,=art.get_segments()
            mid_y=seg[:,1].mean()
            assert np.isclose(abs(mid_y-round(mid_y)),.17)
            assert np.isclose(abs(seg[1,1]-seg[0,1]),.31)
            seg[:,1]=round(mid_y)+np.sign(mid_y-round(mid_y))*.399+np.array([-.079,.079])
            art.set_segments([seg]);count+=1
        assert count==10 and f.yaxis_inverted()
        f.set_ylim(4.55,-.55)
        above(axes0['f'],[sample('Spectral',BLUE),sample('Finite memory',RED,'^',True),
                sample('Original split',INK,'|',ms=6.5)],x=.39,handlelength=.89,
                columnspacing=1.03,handletextpad=.44)
    elif code=='S87':
        _r3modes(p,a)
    elif code=='S94':
        for slot,col0,sym in [('a',BLUE,'o'),('b',RED,'^')]:
            ax=axes0[slot]
            cc=hue(col0,.716);fixed=0
            for q in ax.lines:
                if q.get_marker()!=sym or q.get_markersize()>2.4:continue
                fixed+=1
                q.set_color(cc);q.set_markerfacecolor(cc);q.set_markeredgecolor(cc)
            assert fixed==5
            above(ax,[sample('Window and sensor',cc,sym,ms=3.1),key('Mean',INK,lw=1.4),
                sample('Worst',col0,sym,True)],x=.46,columnspacing=.88,handletextpad=.38,handlelength=1.33,fontsize=8.15)
    elif code=='S97':
        _r3shrink_left(a,3.5)
        md=next(t for t in p.meta if t['tag']=='a')
        md['left']+=3.5
    elif code=='S102':
        for slot in ('c','d'):
            ax=axes0[slot];n=0
            for q in ax.lines:
                if q.get_marker()=='s'and q.get_color()==RED:
                    q.set_marker('^');n+=1
            assert n==(1 if slot=='c' else 2)
        above(axes0['c'],[sample('Spectral',BLUE),sample('Finite memory',RED,'^')])
    else:raise KeyError(code)

def _r3lum(c):
    x=np.asarray(mc.to_rgb(c))
    return float(np.dot(np.where(x<=.04045,x/12.92,((x+.055)/1.055)**2.4),[.2126,.7152,.0722]))
def _r3ratio(c,t):
    a,b=sorted((_r3lum(c),_r3lum(t)))
    return (b+.05)/(a+.05)
def _r3on(c,original=INK):
    if _r3ratio(c,original)>=4.5:return original
    opt=(INK,'#071A25','#000000',WHITE)
    return next(k for k in opt if _r3ratio(c,k)>=4.5)
def _r3adjust(ax):
    blocks=[a for a in ax.patches if isinstance(a,Rectangle)and a.get_fill() and a.get_facecolor()[-1]>=.99]
    for q in ax.texts:
        if q.get_transform()!=ax.transData:continue
        x,y=q.get_position()
        patch=[r for r in blocks if abs(r.get_center()[0]-float(x))<.03 and abs(r.get_center()[1]-float(y))<.03]
        if not patch:continue
        assert len(patch)==1
        bg=mc.to_hex(patch[0].get_facecolor())
        c=mc.to_hex(q.get_color())
        k=mc.to_hex(_r3on(bg,c))
        if c!=k:q.set_color(k)
        yield dict(x=x,y=y,value=q.get_text(),fill=bg,before=c,after=k,old_ratio=_r3ratio(c,bg),new_ratio=_r3ratio(bg,k))
