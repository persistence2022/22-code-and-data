from panel import *

GRID=np.arange(28,225,28)
FAMILY4=[('N',BLUE,'o','-'),('N scaled',GOLD,'s','--'),('C',PLUM,'^',':'),('C scaled',TEAL,'D','-.')]
TWO=[('Nodal',BLUE,'o','-'),('Curvature',TEAL,'s','--')]
def maxrow(t,y,field='elements',grid=GRID):
    values=[]
    for n in grid:
        a=[float(r[y])for r in t if int(r[field])==n]
        assert a and np.all(np.isfinite(a))
        values.append(max(a))
    return np.array(values)
def marker(names):
    return [key(s,c,m,line,open=line!='-') for s,c,m,line in names]
def scale(ax,arr=GRID):
    axes(ax,'Beam elements',None,arr,xr=(arr[0]-9,arr[-1]+9))
def reverse():
    p=Work('48',391)
    a,b,c,d=p.layout(pad=(44,22,10,33))
    tab=select(p.csv('matlab/condition'),ell_m=22.5)
    rows=[]
    for i,(name,cc,m,s)in enumerate(FAMILY4,1):
        u=select(tab,method=i)
        k=maxrow(u,'cond2')
        curve(a,GRID,k,cc,m,s,open=i!=1,size=3.8)
        rows.extend(dict(elements=n,method=i,max_condition=v)for n,v in zip(GRID,k))
    scale(a)
    axes(a,None,'Condition number',yr=(15,1.2e13))
    loglevels(a,[2,4,6,8,10,12])
    above(a,marker(FAMILY4),columnspacing=.61,handlelength=1.14)
    u=select(p.csv('precision/chain'),elements=224,side=-1)
    steps=['reference_Nm','full_Nm','roots_Nm','stored_Nm','solved_Nm','reported_Nm']
    for i,(cc,m,s)in enumerate([(GOLD,'D','--'),(BLUE,'o','-')]):
        sub=single(u,refit=i)
        y=[float(sub[f])for f in steps]
        curve(b,np.arange(6)+(i-.5)*.153,y,cc,m,s,open=not i,size=4.4)
    ref(b,0,INK,ls=':')
    axes(b,'Replacement step','Lower clearance (N m)',yt=[-.02,0,.02,.04],yr=(-.024,.056))
    cats(b,['Start','Mesh','Input','Matrix','Solve','Peak'])
    above(b,[key('Fixed load',GOLD,'D','--',open=True),key('Refitted',BLUE,'o'),key('Boundary',INK,None,':')],columnspacing=.8)
    v=[p.csv('matlab/'+s)for s in ['extrema','curvature']]
    x=GRID[1:]
    for i,(name,cc,m,s)in enumerate(TWO):
        q=by(select(v[i],refit=1),'elements')[1:]
        curve(c,x+(i-.5)*4.65,col(q,'low_margin_Nm'),cc,m,s,open=i!=0,size=4.4)
    ref(c,0,INK,ls=':')
    axes(c,None,'Lower clearance (N m)',yt=[-.02,0,.02,.04,.06,.08],yr=(-.025,.094))
    scale(c,x)
    above(c,marker(TWO)+[key('Boundary',INK,None,':')],columnspacing=.86)
    for i,(name,cc,m,s)in enumerate(TWO):
        for k in [0,1]:
            y=col(by(select(v[i],refit=k),'elements'),'peak_error_MNm')*1.e6
            curve(d,GRID+(i-.5)*5.6,y,cc,m if k else'^',s if k else':',open=i!=0,size=4.2)
    scale(d)
    axes(d,None,'Maximum peak error (N m)',yr=(8.e-5,69.))
    loglevels(d,[-4,-3,-2,-1,0,1])
    above(d,[key('N fixed',BLUE,'^',':'),key('C fixed',TEAL,'^',':',open=True),
             key('N fit',BLUE,'o'),key('C fit',TEAL,'s','--',open=True)],columnspacing=.7,handlelength=1.15)
    allrows=[dict(r,coordinates=code)for f,code in zip(v,['nodal','curvature'])for r in f]
    p.data('a',rows);p.data('a_svd',tab);p.data('b',u)
    p.data('c',[r for r in allrows if r['refit']=='1'and int(r['elements'])>28])
    p.data('d',allrows);p.finish()


def lifts():
    p=Work('S125',385);a,b,c,d=p.layout(pad=(44,22,10,32))
    q=p.csv('tight/diameters')
    assert len(q)==3684
    r=select(q,target='continuous')
    w=select(q,target='clock')
    for name,cc,m in [('resolved',TEAL,'o'),('incompatible',PLUM,'s')]:
        sel=select(r,action=name)
        dots(a,1e3*col(sel,'computed_gap_MNm'),col(sel,'high_cost'),cc,m,False,1.44,mew=.14)
    ref(a,100,INK,True,':')
    axes(a,'Achieved peak difference (kN m)','Larger load norm',[100,110,120,130,140],
         [.94,.945,.95,.955,.96,.965],(94,143),(.939,.965))
    above(a,[sample('Admit',TEAL),sample('Conflict',PLUM,'s'),key('Limit',INK,None,':')])
    gaps=[]
    for u,cc,m,s in [(w,BLUE,'o','-'),(r,PLUM,'s','--')]:
        y=(col(u,'upper_MNm')-col(u,'computed_gap_MNm'))*1e12
        assert min(y)>0 and max(y)<800.
        gaps.extend(dict(id=f['id'],target=f['target'],difference_microNm=k)for f,k in zip(u,y))
        step_cdf(b,y,cc,m,s)
    axes(b,'Shortfall from upper bound (µN m)','Cumulative share (%)',yt=range(0,101,20),
         xr=(6.45,1070),yr=(-4,104))
    b.set_xscale('log');standard(b,xt=[10,20,50,100,200,500,1000])
    above(b,[key('Clock',BLUE,'o'),key('Continuous',PLUM,'s','--',open=True)])
    z=p.csv('tight/peaks')
    t=seq(z,'phase_period',int);cnt=[]
    for n in t:
        u=select(z,phase_period=n)
        y=col(u,'period_queries')
        depth=seq(u,'max_depth',int);assert depth==[7]
        cnt.append(dict(period=n,locations=len(y),minimum=min(y),maximum=max(y),median=np.median(y),
                        exhaustive=n*(2**depth[0]-1)))
    c.vlines(t,col(cnt,'minimum'),col(cnt,'maximum'),lw=1,color=BLUE)
    dots(c,t,col(cnt,'median'),BLUE,'o',False,4.)
    curve(c,t,col(cnt,'exhaustive'),GOLD,'^','--',open=True)
    axes(c,'Repeating phase length (ticks)','Additional midpoints',xr=(.72,709),yr=(8,120000))
    c.set_xscale('log');standard(c,xt=[1,2,5,10,20,50,100,260,520]);loglevels(c,[1,2,3,4,5])
    above(c,[sample('Adaptive',BLUE),key('Uniform',GOLD,'^','--',open=True)])
    rows=[]
    for i,f in enumerate(('extrema','curvature')):
        u=p.csv('matlab/'+f)
        for j in [0,1]:
            v=by(select(u,refit=j),'elements')
            cc=TEAL if i else BLUE
            x=GRID+(2*i+j-1.5)*4.9
            y=col(v,'crossings')
            dots(d,x,y+1,cc,'^'if j==0 else'o',i==1,4.05)
            rows.extend(dict(t,coordinates=f)for t in v)
    scale(d)
    d.set_yscale('log')
    d.set_xlim(16,236)
    d.set_ylim(.785,28)
    d.set_yticks([1,2,3,6,11,21],[0,1,2,5,10,20])
    d.yaxis.set_minor_locator(NullLocator())
    axes(d,None,'Pairs with a sign change')
    above(d,[sample('N fixed',BLUE,'^'),sample('N fit',BLUE),sample('C fixed',TEAL,'^',True),sample('C fit',TEAL,'o',True)],
           columnspacing=.73,handlelength=.89)
    p.data('a',r);p.data('b',gaps);p.data('b_clock',w);p.data('c',cnt);p.data('c_periods',z);p.data('d',rows)
    p.finish()


def roundoff():
    p=Work('S126',383);a,b,c,d=p.layout(pad=(44,22,10,32))
    q=p.csv('matlab/transformation')
    info=[('Matrix',BLUE,'o','-'),('Section',RED,'s','--'),('Shapes',TEAL,'D','-.'),('Load',PLUM,'^',':')]
    for i,((title,cc,m,s),field)in enumerate(zip(info,['full_matrix','section','shape_residual','load'])):
        y=col(q,field)
        assert min(y)>0
        curve(a,GRID+(-2.82 if i==2 else 2.82 if i==3 else 0),y,cc,m,s,open=s!='-',size=3.65)
    scale(a)
    axes(a,None,'Normalised difference',yr=(1.25e-17,4.e-7))
    loglevels(a,[-16,-14,-12,-10,-8])
    above(a,marker(info),columnspacing=.57,handlelength=1.12)
    t=select(p.csv('precision/chain'),side=-1,refit=1)
    for (title,cc,m,s),field in zip(info,['mesh','parameters','assembly','solve']):
        y=abs(col(t,field+'_Nm'))
        assert np.all(y>0)
        curve(b,GRID+(-2.74 if field=='mesh'else 2.74 if field=='parameters'else 0),y,cc,m,s,open=s!='-',size=3.78)
    scale(b);axes(b,None,'Absolute change (N m)',yr=(2.25e-8,1.1))
    loglevels(b,[-7,-6,-5,-4,-3,-2,-1,0])
    above(b,[key(n,cc,m,s,open=s!='-')for n,(_,cc,m,s)in zip(['Mesh','Input','Matrix','Solve'],info)],columnspacing=.65,handlelength=1.12)
    margins=select(p.csv('matlab/scaling'),refit=1)
    cond=p.csv('matlab/condition')
    rows=[];modes=FAMILY4+[('C modes',RED,'v','-')]
    for j,(name,cc,m,s)in enumerate(modes):
        u=by(select(margins,method=j+1),'elements')
        r=maxrow(select(cond,method=j+1),'backward')
        err=col(u,'max_error_Nm')
        assert all(err>0)
        rows.extend(dict(method=j+1,elements=k,backward=xi,absolute_Nm=yi)for k,xi,yi in zip(GRID,r,err))
        if j in (0,1,3,4):
            dots(c,r*1.e16,err,cc,m,s!='-',3.45)
        curve(d,GRID+[-5.1,.2,-2.7,2.7,5.1][j],err,cc,m,s,open=s!='-',size=3.35)
    axes(c,'Normalised residual (×10⁻¹⁶)','Clearance error (N m)',xr=(.026,17.8),yr=(7.e-10,.34))
    c.set_xscale('log');standard(c,xt=[.05,.1,.2,.5,1,2,5,10])
    loglevels(c,[-9,-7,-5,-3,-1])
    above(c,[sample(title,cc,m,s!='-')for j,(title,cc,m,s)in enumerate(modes)if j!=2],
          columnspacing=.78,handlelength=.94)
    scale(d)
    d.set_xlim(16,236)
    axes(d,None,'Clearance error (N m)',yr=(7.e-10,.34))
    loglevels(d,[-9,-7,-5,-3,-1])
    above(d,[key(n,cc,m,s,open=s!='-')for n,(_,cc,m,s)in zip(['N','Ns','C','Cs','Cs*'],modes)],columnspacing=.77,handlelength=1.15)
    p.data('a',q);p.data('b',t);p.data('c',rows);p.data('c_back',cond);p.data('d',margins);p.finish()


def grouped():
    p=Work('S127',383);a,b,c,d=p.layout(pad=(45,22,10,33))
    u=p.csv('grouping/overlap')
    q=select(u,target='clock')
    x=col(q,'percent')
    v=5000*(col(q,'even_lower')-9)
    solid(a,x,v,GREY,':')
    solid(a,x,col(q,'radius_excess_Nm'),BLUE,'-')
    i=np.argmin(abs(x-.125))
    point(a,x[i],col(q,'radius_excess_Nm')[i],RED,'D',5.1)
    ref(a,0,INK,ls='--')
    axes(a,'Shared weight (%)','Excess half width (N m)',[0,.05,.1,.125,.15,.2],[-150,-100,-50,0,50,100],
         (-.008,.207),(-167,107))
    above(a,[key('Second',GREY,None,':'),key('Both',BLUE),sample('Test',RED,'D'),key('Limit',INK,None,'--')],
          columnspacing=.67,handlelength=1.13)
    s=by(select(p.csv('grouping/checks'),groups=6),'attained')
    x=np.arange(1,len(s)+1)
    a1=col(s,'attained');a2=col(s,'largest_lp')
    for j,v1,v2 in zip(x,a1,a2):solid(b,[j-.219,j+.219],[v1,v2],BORDER,lw=.91)
    dots(b,x-.219,a1,TEAL,'s',False,3.8)
    dots(b,x+.219,a2,PLUM,'o',True,4.1)
    ref(b,9,INK,ls='--')
    axes(b,'Map order','Reaction gain',[1,4,8,12,16],np.arange(9,9.61,.1),(.26,16.74),(8.97,9.625))
    above(b,[sample('Witness',TEAL,'s'),sample('Direct LP',PLUM,'o',True),key('Limit',INK,None,'--')],columnspacing=.82)
    t=by(select(p.csv('grouping/observations'),scheme=int(s[0]['scheme'])),'index')
    h=select(p.csv('grouping/maps'),kind='stored',scheme=int(s[0]['scheme']))
    mat=np.zeros((8,len(t)))
    for y in h:mat[int(y['output']),int(y['index'])]=float(y['weight'])
    for sign,cc,m,j in [('negative',TEAL,'s',0),('positive',PLUM,'o',1)]:
        y=1e3*col(t,sign+'_report')
        assert max(abs(mat@y))<1.e-9
        x=col(t,'index')+(j-.5)*.35
        c.vlines(x,0,y,lw=.78,color=cc)
        dots(c,x,y,cc,m,j==1,3.04,zorder=4)
    ref(c,0,INK,ls='--')
    axes(c,'Reading index','Reported reaction (kN m)',np.arange(0,27,5),[-12,-8,-4,0,4,8,12],(-.72,26.72),(-13.2,13.2))
    above(c,[sample('Negative',TEAL,'s'),sample('Positive',PLUM,'o',True)],columnspacing=.82)
    f=p.csv('matlab/groups')
    for i,(name,cc,m,l)in enumerate([('Fixed load',GOLD,'D','--'),('Refitted',BLUE,'o','-')]):
        sub=by(select(f,refit=i),'elements')
        y=np.maximum(col(sub,'clock_error_MNm'),col(sub,'continuous_error_MNm'))*1.e6
        curve(d,col(sub,'elements'),y,cc,m,l,open=not i)
    ref(d,10,RED,ls=':')
    axes(d,'Beam elements','Maximum peak error (N m)',[28,56,84,112,168,224],xr=(17,235),yr=(6.e-5,62))
    loglevels(d,[-4,-3,-2,-1,0,1])
    above(d,[key('Fixed load',GOLD,'D','--',open=True),key('Refitted',BLUE,'o'),key('Clearance',RED,None,':')],
           columnspacing=.62,handlelength=1.14)
    p.data('a',q);p.data('b',[dict(rank=i+1,**r)for i,r in enumerate(s)])
    p.data('c',t);p.data('c_coefficients',h);p.data('d',f)
    pair=p.csv('grouping/pairs')
    assert abs(min((1.-float(r['continuous']))*1.e6 for r in pair if r['world']=='-1')-10)<1.e-6
    p.data('d_pairs',pair);p.finish()

if __name__=='__main__':main({'48':reverse,'S125':lifts,'S126':roundoff,'S127':grouped})

