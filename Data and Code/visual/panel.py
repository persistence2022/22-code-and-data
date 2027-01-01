import os,sys,argparse
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'figures'))
from style import *
from matplotlib.ticker import NullLocator
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Polygon
from itertools import groupby
ADDED=Path(os.getenv('PAPER_CALCULATIONS',OUT)).resolve()
LENGTHS=(7.5,10.,22.5,30.)
SUP=[(GOLD,'D',':'),(BLUE,'o','-.'),(RED,'^','-'),(PLUM,'s','--')]
METHODS=(('spectrum','Spectral',BLUE,'o','-'),('finite','Finite memory',RED,'^','--'))
ORDER=('M','MR','MR_UH','MR_UH_sync')
OLABS=['Section','Both','Cell','Time']
NC=['four','five','six','six_long','seven','eight']
FAM={'four':('Four lengths',BLUE,'o','-'),'all':('Full range',PLUM,'s','--')}
DUAL=[(PLUM,'o','-'),(TEAL,'s','--')]
def seq(r,k,dtype=float):
    return sorted(set(col(r,k,dtype).tolist()))
def by(r,k,dtype=float):
    return sorted(r,key=lambda t:dtype(t[k]))
def attach(ax,k):
    for sp in ax.spines.values():sp.set_visible(False)
    ax.tick_params(length=0,axis=k)
def band(ax,lo,hi,c=FAINT,vert=False,z=0):
    return (ax.axvspan if vert else ax.axhspan)(lo,hi,color=c,zorder=z,lw=0)
def dots(ax,x,y,c=BLUE,m='o',open=False,size=4,**kw):
    return curve(ax,x,y,c,m,None,open=open,size=size,**kw)
def solid(ax,x,y,c=BLUE,s='-',lw=1.15,**kw):
    return curve(ax,x,y,c,None,s,lw=lw,**kw)
def point(ax,x,y,c,m='o',size=4,open=False,**kw):
    return dots(ax,[x],[y],c,m,open,size,**kw)
def standard(ax,xt=None,yt=None):
    if xt is not None:
        ax.set_xticks(xt,[('%g'%v).replace('-','−')for v in xt])
        ax.xaxis.set_minor_locator(NullLocator())
    if yt is not None:
        ax.set_yticks(yt,[('%g'%v).replace('-','−')for v in yt])
        ax.yaxis.set_minor_locator(NullLocator())
def logy(ax,values):
    ax.set_yscale('log')
    standard(ax,yt=values)
def rowshade(ax,n):
    for k in range(0,n,2):band(ax,k-.5,k+.5,LIGHT)
def cats(ax,txt):
    ax.set_xticks(np.arange(len(txt)),txt)
    ax.set_xlim(-.47,len(txt)-.53)
def side(ax,txt):
    ax.set_yticks(np.arange(len(txt)),txt)
    ax.set_ylim(len(txt)-.48,-.52)
def fit_ticks(ax,values,labels=None):
    ax.set_xticks(values,labels or [str(c)for c in values])
def zone(ax,orientation=False):
    band(ax,.90,1.1,LIGHT,orientation)
    ref(ax,1.,GREY,orientation,':',.8)
def head(ax,labs,**opt):
    return above(ax,[key(t,*m)for t,m in labs],**opt)
def step_cdf(ax,values,c,m,s,den=1.,quant=.11):
    a,counts=np.unique(values,return_counts=True)
    f=100*np.cumsum(counts)/len(values)
    ax.step(a/den,f,where='post',color=c,ls=s,lw=1.06)
    if m:
        j=np.searchsorted(f,np.arange(.09,1.,quant)*100)
        dots(ax,a[j]/den,f[j],c,m,open=(s!='-'),size=3.25)
def loglevels(ax,vals,axis='y'):

    t=str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹')
    g=getattr(ax,'set_'+axis+'scale')
    g('log')
    getattr(ax,'set_'+axis+'ticks')([10.**v for v in vals],['10'+str(v).translate(t)if v!=0 else'1'for v in vals])
    getattr(ax,axis+'axis').set_minor_locator(NullLocator())
def xlabels(ax,labels,at=None):
    ax.set_xticks(np.arange(len(labels))if at is None else at,labels)
def abline(ax,x,y,colr=INK):
    ax.plot(x,y,':',color=colr,lw=.79,zorder=1)
class Work(Plate):
    def source(self,n):
        path=ADDED/'calculations'/n
        target='calculations/'+n
        self.sources[target]={'location':'results/'+target,'sha256':digest(path)}
        return path
    def csv(self,n):
        return readrows(self.source(n+'.csv'))
    def obj(self,n):
        return json.loads(self.source(n+'.json').read_text(encoding='utf-8-sig'))
    def finish(self):

        assert self.panels.keys()<=self.tables.keys()
        super().finish()
        notes=json.loads((CHECK/(self.num+'.json')).read_text('utf-8-sig'))
        if notes['text_overlap']or notes['outside']or any(r['possible']for r in notes['legends']):
            print('CHECK',self.num,flush=True)
def main(tasks):
    ap=argparse.ArgumentParser()
    ap.add_argument('items',nargs='*',choices=None)
    opts=ap.parse_args()
    for k in opts.items or tasks:
        tasks[str(k)]()

