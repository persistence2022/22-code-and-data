from style import *
from record_model import F,system,P0,norm
from theory import HZ,cut,XM
TYPE={'point':('Pointwise',GREY,'s',':'),'shared':('Shared',BLUE,'o','-'),'force':('Force ball',TEAL,'^','--')}
def keys(order=TYPE):
    return [key(*TYPE[m])for m in order]
def margin(ax):
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:('%g'%v).replace('-','−')))
def f5():
    p=Plate(5,317);a,b,c,d=p.layout(pad=(42,22,10,31))
    rs=p.read('closure/phase.csv');singletons=select(rs,size=1)
    x=np.arange(8)
    a.bar(x,col(singletons,'closure_norm'),color=BLUE,width=.63)
    a.bar(x,col(singletons,'active_norm'),color=EDGE,width=.63)
    cut(a,float(rs[0]['all_norm']))
    for j,r in enumerate(singletons[:3]):
        label(a,j,float(r['closure_norm'])+.12,'+'+HZ[int(r['closure'][-1])-1],BLUE,va='bottom',ha='center',sz=7.8)
    axes(a,'Single occupied frequency (Hz)','Row norm',x,np.arange(5),(-.6,7.6),(0,4.85))
    a.set_xticklabels(HZ)
    above(a,[swatch('Occupied',EDGE),swatch('To closure',BLUE),key('All eight',INK,s='--',lw=.75)])
    p.data('a',singletons)
    z=p.binary('symmetry/profile_witness.npz')
    t=single(p.read('symmetry/profiles.csv'),case='P4_d2_r1_00')
    tag=t['case']+'_';B=system('P4');H=B.target(P0)[1]
    M=np.stack([H,-H*((-1.)**B.k)[:,None]])
    y=z[tag+'y'];test=[y,y-.005*M[0].conj()/norm(H),y-.005*M[1].conj()/norm(H),y+z[tag+'minpert']]
    moments=np.einsum('ijh,kjh->ki',M,np.array(test)).real
    assert maxabs2(moments[3]-float(t['analytic']))<1e-9
    assert maxabs2(np.diag(moments[1:3])-float(t['pointwise']))<1.e-9
    testlabels=['Centre','First only','Second only','Shared']
    for j,colr in enumerate([BLUE,PLUM]):
        b.bar(np.arange(4)+(j-.5)*.34,(moments[:,j]-1)*1e3,width=.33,color=colr)
    cut(b,0.)
    axes(b,'Choice of perturbation','Signed excess (kN m)',np.arange(4),[-5,0,5,10,15,20,25,30],(-.52,3.52),(-8.,31.))
    b.set_xticklabels(testlabels)
    above(b,[swatch('First crest',BLUE),swatch('Reversed trough',PLUM)])
    p.data('b',[dict(perturbation=lab,first_MNm=u,second_MNm=v,cut_MNm=1.)for lab,(u,v)in zip(testlabels,moments)])
    q=[r for r in p.read('symmetry/profiles.csv')if r['case'].startswith('P4_d2_r1_')and float(r['relative'])<=1.500001]
    x=col(q,'relative')
    aa=float(t['selected_norm']);bb=float(t['remaining_norm']);s=float(t['center_peak'])
    xx=np.linspace(0.,1.5,301);t1=np.minimum(1.,xx)*float(t['switch_MNm'])
    v=(s-t1-aa*np.sqrt(.005**2-(t1/bb)**2)-1)*1e3
    pt=(float(t['pointwise'])-1.)*1e3
    curve(c,[0,1.5],[pt,pt],GREY,None,':',lw=1.4)
    curve(c,xx,v,BLUE,None,'-')
    curve(c,x[::2],(mid(q,k=1.)[::2]-1.)*1e3,TEAL,'o',None,True,size=3.7)
    cut(c,0.);cut(c,1.,True)
    axes(c,'Complement amplitude / switch value','Lower peak minus cut (kN m)',[0,.25,.50,.75,1,1.25,1.5],[-6,-3,0,3,6],(-.05,1.55),(-6.5,6.4))
    above(c,[key('Pointwise',GREY,s=':'),key('Analytic',BLUE),sample('Solved',TEAL,'o',True)])
    p.data('c',q)
    p.data('c_curve',[dict(ratio=q0,lower_minus_cut_kNm=q1,point_minus_cut_kNm=pt)for q0,q1 in zip(xx,v)])
    rr=sorted(rs,key=lambda u:float(u['eta_lo']))
    d.set_yscale('log');d.set_xscale('log');xx=np.arange(1,256);lo=col(rr,'eta_lo')*1e3
    for flag,colr,m in [('1',BLUE,'.'),('0',PLUM,'X')]:
        j=col(rr,'sharp',str)==flag
        curve(d,xx[j],lo[j],colr,m,None,size=3 if flag=='1'else 4.8)
    cut(d,5.)
    axes(d,'Rank among occupied sets','Linear range (kN m)',[1,2,3,5,10,20,50,100,250],[2,5,10,30,100,300,1000],(.86,305),(1.55,1400))
    d.set_xticklabels(['1','2','3','5','10','20','50','100','250']);d.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    d.set_yticklabels(['2','5','10','30','100','300','1000'])
    d.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    legend(d,[sample('Linear at 5 kN m',BLUE),sample('Beyond range',PLUM,'X')],loc='upper left')
    p.data('d',[dict(order=i+1,**r)for i,r in enumerate(rr)])
    p.finish()
def maxabs2(v):return np.max(np.abs(v))
def primary(rows):
    return select(rows,variant='primary')
def f6():
    p=Plate(6,454)
    a=p.at('a',0,0,W,143,(41,19,11,31))
    b,c,d,e=[p.at('bcde'[i],(W+.5)/2*(i%2),143.5+(i//2)*155.5,(W-.5)/2,155,(42,21,10,31))for i in range(4)]
    all_data=p.read('obligation/record_actions.csv');r0=primary(all_data)
    r=sorted(r0,key=lambda u:(float(u['target']),u['basis'],float(u['truth_low'])))
    a.axhspan(.9,1.1,color=LIGHT,ec='none');cut(a,1.)
    for i in np.arange(24.5,216,24):ref(a,i,EDGE,True,'-',.58,.4)
    for i in np.arange(12.5,216,24):ref(a,i,BORDER,True,':',.48,.4)
    for basis in BASIS:
        for t in ['low','defer','high']:
            jj=(col(r,'action',str)==t)&(col(r,'basis',str)==basis);x=np.arange(1,217)[jj]
            colr=ACTION[t][0];m=BASIS[basis][1]
            lo=col(r,'lower_lo')[jj];hi=col(r,'upper_hi')[jj]
            a.vlines(x,lo,hi,color=colr,lw=.61)
            curve(a,x,col(r,'truth_low')[jj],colr,m,None,open=basis=='P4',size=1.85,markeredgewidth=.45)
    axes(a,'Nominal peak (MN m)','Compatible peak (MN m)',np.arange(12.5,216,24),[.7,.8,.9,1.,1.1,1.2,1.3],(-1,218),(.685,1.326))
    a.set_xticklabels([f'{float(row["target"]):.3f}'for row in r[::24]])
    above(a,[sample('P4 truth',INK,'o',True),sample('W3 truth',INK,'^')]+[key(t.capitalize(),ACTION[t][0],lw=1.65)for t in ['low','defer','high']]+[swatch('Guard',LIGHT,EDGE)])
    p.data('a',[dict(order=i+1,**v)for i,v in enumerate(r)])
    r=[r for r in all_data if r['variant']in ('primary','drop_rv','drop_mr','drop_v')and int(r['direction'])<=3 and float(r['target'])in [.89,1.,1.11]]
    assert len(r)==72
    b.set_yscale('log')
    for i,(bt,(co,m,ls))in enumerate(BASIS.items()):
        for j,arc in enumerate(['v','rv','mr','mrv']):
            z=select(r,basis=bt,archive=arc);x=j+(.13 if i else -.13)
            diff=col(z,'upper_hi')-col(z,'lower_lo')
            b.vlines(x,min(diff),max(diff),lw=1.25,color=co)
            curve(b,x,np.median(diff),co,m,None,size=4.3)
            label(b,x,max(diff)*1.55,str(sum(int(y['conflict'])for y in z)),co,ha='center',sz=8.0)
    axes(b,'Archived components','Interval width (MN m)',np.arange(4),[.05,.1,.5,1,5,10,50],(-.48,3.48),(.035,91))
    b.set_xticklabels(['V','R + V','M + R','M + R + V'])
    b.set_yticklabels(['0.05','0.1','0.5','1','5','10','50'])
    b.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    above(b,[sample(t,co,m)for t,(co,m,_)in BASIS.items()])
    p.data('b',[dict(v,outer_width=float(v['upper_hi'])-float(v['lower_lo']))for v in r])
    r=select(p.read('distance/contrasts.csv'),width=.005)
    test=[]
    for i,bt in enumerate(['P4','W3']):
        s=select(r,basis=bt)
        for j,k in enumerate(['sharing','energy']):
            z=col(s,'minimum');fx=col(s,'force_lo')
            q=(col(s,'sharing_lo')if k=='sharing'else fx-np.maximum(z,col(s,'shared_hi')))*1e3
            xx=np.sort(q[q>1.e-5])[::-1];color,m,ls=BASIS[bt]
            x=np.arange(1,len(xx)+1);open0=j>0
            if len(x):
                curve(c,x,xx,color,m if j==0 else 's',ls if j==0 else':',open=open0,size=3.8,markevery=1 if j==0 else 3)
            test.extend([dict(basis=bt,case=v['case'],term=k,bound_kNm=w,positive=int(w>1e-5))for v,w in zip(s,q)])
    axes(c,'Rank of positive increment','Radius gain (kN m)',[1,10,20,30,40,47],np.arange(5),(-.2,48.7),(-.13,4.45))
    above(c,[key('P4 shared',BLUE,'o'),key('W3 shared',RED,'^','--'),key('W3 force',RED,'s',':',open=True)],columnspacing=.72,handletextpad=.3)
    p.data('c',test)
    s=select(p.read('distance/decisions.csv'),basis='W3',width=.005)
    for i,(method,(name,co,m,ls))in enumerate(TYPE.items()):
        z=select(s,method=method)
        x=np.log10(col(z,'kNm'))
        y=col(z,'high')
        curve(d,x,y,co,m,ls,open=i==0,size=[5.9,3.5,4.][i])
    h=select(s,method='force')
    curve(d,x,col(h,'empty'),PLUM,'X','-.',size=3.9)
    ticks=[.5,1,2,5,10,20,50,100]
    axes(d,XM,'W3 records (of 108)',np.log10(ticks),[0,20,40,60,80,100],(-.39,2.08),(-5,102))
    d.set_xticklabels([str(x)for x in ticks])
    above(d,[*keys(),key('Empty',PLUM,'X','-.')],x=.46,columnspacing=.72,handletextpad=.28,handlelength=1.4)
    p.data('d',s)
    high_end(p,e,r,r0);p.finish()
def high_end(p,e,r,r0):
    hh=[t for t in r0 if t['basis']=='W3'and float(t['target'])==1.22]
    y=[single(r,case=t['case'])for t in hh];assert len(y)==12
    xx=np.arange(1,13)
    e.vlines(xx,col(y,'point_lo')*1000,col(y,'force_hi')*1000,color=BORDER,lw=.95)
    for i,(k,(title,co,m,ls))in enumerate(TYPE.items()):
        curve(e,xx,mid(y,k+'_lo',k+'_hi',1000),co,m,None,open=i==0,size=[4.8,3.6,4.1][i])
    cut(e,50.)
    axes(e,'W3 direction at 1.22 MN m','Critical radius (kN m)',xx,[44,46,48,50,52,54],(.4,12.6),(43.8,54.2))
    above(e,[sample(t,co,m,open=i==0)for i,(t,co,m,s)in enumerate(TYPE.values())])
    p.data('e',y)

def run(ids):
    for n in ids:globals()['f'+n.lower()]()
if __name__=='__main__':run(sys.argv[1:]or['5','6'])
