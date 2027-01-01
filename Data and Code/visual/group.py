from panel import *
PROOF=os.getenv('MONOPILE_LAYOUT_TEST','0')=='1'
if PROOF and ROOT.parent.resolve().is_relative_to(OUTFIG.resolve()):raise RuntimeError('Use scratch space for test figures')
if PROOF and OUTFIG.resolve().is_relative_to(ROOT.parent):raise RuntimeError('Do not write test figures to the paper')
EVAL='Y'if PROOF else 'Z'
COHORTS=['J','Y']if PROOF else ['J','Y','Z']
N={'C':39,'J':100,'Y':80,'Z':128}
CODES={'J':(GREY,'D',':'),'Y':(BLUE,'o','--'),'Z':(TEAL,'s','-')}
MODES=list(METHODS)
CLRS=[(GREY,'o',':'),(PLUM,'s','-'),(BLUE,'^','--'),(TEAL,'D','-.')]
def proof_range():
    return ['J','Y']if PROOF else ['Y','Z']
def fix_ticks(ax,which='y'):
    axis=ax.xaxis if which=='x'else ax.yaxis
    lo,hi=sorted(axis.get_view_interval())
    ticks=axis.get_majorticklocs()
    if any(v<lo-1.e-10 or v>hi+1.e-10 for v in ticks):
        axis.set_ticks([v for v in ticks if lo-1.e-10<=v<=hi+1.e-10])
def counts(ax,k='y'):
    nice(ax,5,k,True)
    if k=='y':ax.set_ylim(bottom=0)
    else:ax.set_xlim(left=0)
    fix_ticks(ax,k)
def cohort_lines(ax,L=COHORTS):
    above(ax,[key(g+'   '+str(N[g])+' paths',*CODES[g],open=g!='Z',ms=3.8)for g in L],
            columnspacing=.85,handlelength=1.43,handletextpad=.36,fontsize=8.1)
def inputs(ax):
    cats(ax,OLABS);ax.set_xlabel('Information in the comparator')
def groups(ax,clocks=False):
    above(ax,[key(name,c,m,s,open=(j==1))for j,(_,name,c,m,s)in enumerate(MODES)])
def method_handles(ls=True):
    return [key(name,c,m,s if ls else None,open=(i==1))for i,(_,name,c,m,s)in enumerate(MODES)]
def cohort_id(ax,g,corner='right'):
    note(ax,.97 if corner=='right'else.03,.932,g+'   '+str(N[g])+' paths',CODES.get(g,(GREY,))[0],ha=corner,b=True)
def off(j,n,scale=.17):return scale*(j-(n-1)/2.)
def bg(ax,lo=-.47,hi=.47):band(ax,lo,hi,LIGHT,True)
def extend(ax,x,y,val,lw=1.):
    for t,k,u in zip(x,y,val):
        if np.isfinite(u):ax.plot([t,t],[k,u],color=BORDER,lw=lw)
def paired(ax,txt,c0,m,loc,n=2):return label(ax,loc[0],loc[1],txt,c0,8.3,'center')
def precalc(v,fig):return fig.csv(EVAL+'/'+v)
def two_level(ax,tags,angles=False):
    ax.set_yticks(range(len(tags)),tags);ax.set_ylim(len(tags)-.55,-.45);rowshade(ax,len(tags))
def as_sorted(raw,key0='scheme'):return sorted(raw,key=lambda r:ORDER.index(r[key0]))

