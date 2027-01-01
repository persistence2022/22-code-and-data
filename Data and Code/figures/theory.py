from style import *
from record_model import F,system
FREQ=list(F); HZ=[f'{k:.2f}'for k in F]
XM='Archive radius (kN m)'; YM='Mandatory half-width (kN m)'
def cut(ax,x,vert=False,**kw):ref(ax,x,INK,vert,**kw)
def alph(ax,y,lab,xr,yr,xt,xtitle):
    axes(ax,xtitle,'Frequency set',xt=xt,yt=y,xr=xr,yr=yr,grid='x')
    ax.set_yticklabels(lab)
    ax.tick_params(axis='y',length=0)
def classified(ax,x,y,r,columns=('contains_first','missed')):
    ax.bar(x,col(r,'allowed'),color=EDGE,width=.68)
    z=col(r,'conflicts')
    ax.bar(x,z,color=PLUM,width=.68)
    ax.bar(x,col(r,columns[1]),color=GOLD,width=.68)
    for t,v,u in zip(x,col(r,'allowed',int),col(r,'conflicts',int)):
        label(ax,t,v+1.4,str(u)+'/'+str(v),ha='center',va='bottom',sz=7.9)
    axes(ax,'Number of frequencies',y,x,[0,20,40,60,80],(.42,8.58),(0,81))
    above(ax,[swatch('Separated',EDGE),swatch('Contains first',PLUM),swatch('Missed',GOLD)],columnspacing=1.)
def f3():
    p=Plate(3,305)
    a=p.at('a',0,0,236,149,(33,21,7,30))
    b=p.at('b',237,0,W-237,149,(49,21,5,30),None)
    c=p.at('c',0,150,236,155,(45,21,8,31),'x')
    d=p.at('d',237,150,W-237,155,(49,21,10,31),'x')
    cnt=select(p.read('reference/frequencies.csv'),basis='P4')
    inv=p.read('reference/inverse.csv')
    cand=select(inv,side='high')
    ID=[u['indices']for u in cand];rows=[]
    classified(a,np.arange(1,9),'Number of sets',cnt);p.data('a',cnt)
    yy=np.arange(len(ID))[::-1];xx=np.arange(8)
    for i,(row,y)in enumerate(zip(cand,yy)):
        bad=int(row['conflict']);c0=PLUM if bad else TEAL;m='X' if bad else 'o'
        if i%2==0:b.axhspan(y-.49,y+.49,color=LIGHT,ec='none',zorder=.1)
        for j,f in enumerate(F):
            take=int(str(j+1)in ID[i]);rows.append(dict(indices=ID[i],hz=f,included=take,conflict=bad))
            if take:curve(b,j,y,c0,m,None,open=not bad,size=5.3)
            else:curve(b,j,y,BORDER,'.',None,size=1.6)
    b.axhline(3.5,color=BORDER,lw=.6)
    alph(b,yy,ID,(-.48,7.48),(-.58,5.58),xx,'Frequency (Hz)')
    b.set_xticklabels(HZ);b.grid(False)
    above(b,[sample('Separated',TEAL,'o',True),sample('Conflict',PLUM,'X')])
    p.data('b',rows)
    cur=select(p.read('@combinations/exchange_interval.csv'),control='period')
    xx=mid(cur,'lower','upper',1e6)-5000
    for i,(row,x)in enumerate(zip(cur,xx)):
        y=3-i;sep=row['status']=='separable';c0=TEAL if sep else PLUM
        c.plot([0,x],[y,y],color=c0,lw=1.3)
        curve(c,x,y,c0,'o'if sep else'X',None,open=sep,size=5)
        label(c,x+(6 if sep else -6),y,('%+.1f'%x).replace('-','−'),c0,ha='left'if sep else'right')
    cut(c,0,True);alph(c,np.arange(4)[::-1],ID[2:],(-118,124),(-.6,3.6),[-100,-50,0,50,100],'Critical radius minus 5 kN m (N m)')
    above(c,[sample('Separated',TEAL,'o',True),sample('Conflict',PLUM,'X')])
    p.data('c',[dict(r,difference_Nm=q)for r,q in zip(cur,xx)])
    for i,y in enumerate(yy):
        v=select(inv,indices=ID[i])
        u=mid(v,'margin_lower','margin_upper',1000)-100.
        d.plot(u,[y,y],color=BORDER,lw=.75)
        for t,x in zip(v,u):
            hi=t['side']=='high';curve(d,x,y,HIGH if hi else LOW,'^'if hi else'v',None,size=4.4,open=not hi)
    alph(d,yy,ID,(-4.2,1.3),(-.58,5.58),np.arange(-4,2),'Critical width minus 100 kN m (kN m)')
    cut(d,0.,True);d.axhline(3.5,color=BORDER,lw=.6)
    above(d,[sample('Required low',LOW,'v',True),sample('Required high',HIGH,'^')])
    p.data('d',inv)
    p.finish()

def f4():
    p=Plate(4,438)
    a,b,c,d=[p.at('abcd'[i],(W*.5+.5)*(i%2),157*(i//2),(W-1)*.5,156,(39,21,10,31))for i in range(4)]
    e=p.at('e',0,313,W,125,(39,19,10,31))
    rows=select(p.read('obligation/width.csv'),width=.005,mask=255,side='high')
    for i,(basis,(color,m,s))in enumerate(BASIS.items()):
        for linked in [0,1]:
            v=select(rows,basis=basis,linked=linked)
            curve(a,col(v,'eta')*1000,mid(v,k=1000),color,m,s,open=bool(linked))
    cut(a,100.)
    axes(a,XM,YM,np.arange(0,11,2),np.arange(0,201,50),(-.32,10.35),(-7,203))
    above(a,[key(basis+' '+['free','equal'][l],c0,m,s,open=bool(l))for basis,(c0,m,s)in BASIS.items()for l in range(2)],x=.45,handlelength=1.2,handletextpad=.3,columnspacing=.8)
    p.data('a',rows)
    rows=select(p.read('obligation/width.csv'),mask=255,linked=0,eta=.005)
    for i,(basis,(color,m,s))in enumerate(BASIS.items()):
        hi=select(rows,basis=basis,side='high');lo=select(rows,basis=basis,side='low')
        x=col(hi,'width')*100
        dy=mid(hi,k=1000)-mid(lo,k=1000)
        curve(b,x,dy,color,m,s,open=False)
    axes(b,'Relative support half-width (%)','High minus low width (kN m)',[0,.25,.50,.75,1.],xr=(-.036,1.045))
    nice(b,4);above(b,[key(k,*v)for k,v in BASIS.items()]);p.data('b',rows)
    midrow=single(p.read('obligation/interior.csv'),case=37)
    z=p.binary('obligation/interior.npz');fr=z['W37_f'];A=system('P4',tuple(fr)).matrix('mrv')[1]
    diff=(A@z['W37_x']-z['W37_archive']).reshape(-1,3)*1e3
    assert np.isclose(np.linalg.norm(diff),float(midrow['half'])*1e3)
    assert np.max(np.abs(A@z['W37_z']-z['W37_archive']+diff.ravel()*.001))<1e-11
    bot=0.;xx=np.arange(len(fr));keys=['Moment','Reaction','Scaled shear'];colors=[BLUE,PLUM,GOLD]
    for i,color in enumerate(colors):
        v=100*np.abs(diff[:,i])**2/25
        c.bar(xx,v,width=.64,bottom=bot,color=color)
        bot=bot+v
    axes(c,'Frequency (Hz)','Squared budget used (%)',xx,xr=(-.54,7.54),yr=(0,max(bot)*1.08))
    c.set_xticklabels(HZ);nice(c,4)
    above(c,[swatch(k,s)for k,s in zip(keys,colors)],columnspacing=.95)
    p.data('c',[dict(f_Hz=f,**{k+'2_kNm2':abs(diff[j,i])**2 for i,k in enumerate(['m','r','v'])},eta_kNm=5,half_kNm=np.linalg.norm(diff))for j,f in enumerate(fr)])
    t=np.linspace(-.12,.12,961)
    hi,lo=(np.real(np.exp(2j*np.pi*np.outer(t,fr))@z['W37_'+key0])for key0 in ['high','low'])
    cut(d,0.)
    dh=(hi-1.1)*1.e3;dl=(lo-1.)*1.e3
    curve(d,t,dh,HIGH,None,'-');curve(d,t,dl,LOW,None,'--')
    axes(d,'Time from high peak (s)','Excess over boundary (kN m)',[-.12,-.06,0,.06,.12],np.arange(-20,6,5),(-.12,.12),(-23,7.5))
    above(d,[key('Above 1.1 MN m',HIGH),key('Below 1.0 MN m',LOW,s='--')])
    label(d,.0,4.4,'+3.80',HIGH,ha='center',va='bottom',sz=8.)
    label(d,-.005,-4.2,'−3.43',LOW,ha='center',va='top',sz=8.)
    p.data('d',[dict(time_s=i,high_MNm=j,low_MNm=k,high_excess_kNm=v,low_excess_kNm=y)for i,j,k,v,y in zip(t,hi,lo,dh,dl)])
    t=np.linspace(-12.5,12.5,5001)
    hi,lo=(np.real(np.exp(2j*np.pi*np.outer(t,fr))@z['W37_'+key0])for key0 in ['high','low'])
    for y in [-1.,1.]:
        e.axhspan(.9*y,1.1*y,color=FAINT,ec='none')
    curve(e,t,hi,HIGH,None,'-');curve(e,t,lo,LOW,None,'--')
    axes(e,'Time from high peak (s)','Moment (MN m)',np.arange(-12,13,2),[-1.,-.5,0,.5,1.],(-12.5,12.5),(-1.2,1.2))
    above(e,[key('$p$ = 0.8955',HIGH),key('$p$ = 0.9045',LOW,s='--'),swatch('Guard band',FAINT,EDGE)],columnspacing=1.5)
    p.data('e',[dict(time_s=i,high_MNm=j,low_MNm=k)for i,j,k in zip(t,hi,lo)])
    p.data('witness',[midrow])
    p.finish()

def run(ids):
    for n in ids:globals()['f'+n.lower()]()
if __name__=='__main__':run(sys.argv[1:]or['3','4'])
