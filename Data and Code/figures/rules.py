from replication import *
ORD='ordered/'
Z='parity/evaluation/'
PF=[('symmetric','Common',GREY,'s'),('separate','Separate',BLUE,'o')]
def order():
    p=Plate(17,369);u=W/2
    a=p.at('a',0,0,u,176,(56,22,10,32),'x')
    b=p.at('b',u,0,u,176,(48,22,12,32),'x')
    c=p.at('c',0,177,u,192,(43,22,10,43))
    d=p.at('d',u,177,u,192,(42,22,12,43))
    fam=select(p.read(ORD+'diagnostics/development/families.csv'),reference='joint')
    ss=select(fam,method='spectrum',support='all')
    cuts=['230','240','250','grid'];rr=[single(ss,cut=k)for k in cuts]
    group_rows(a,['230','240','250','14 values'])
    for i,q in enumerate(rr):
        for j,(l,r,t,co,m) in enumerate([('A','C',-100.,LOW,'o'),('B','D',100.,HIGH,'^')]):
            x=max(0.,t*float(q[l]));y=t*float(q[r])
            v=i+(j-.5)*.34
            curve(a,[x,y],[v]*2,co,None,'-'if x<y else':',lw=1.)
            curve(a,[x],[v],co,m,None,size=4.4)
            curve(a,[y],[v],co,m,None,True,size=4.4)
    above(a,[sample('Low',LOW),sample('High',HIGH,'^')])
    axes(a,'Admissible margin (%)','',[0,1,2,3],xr=(-.13,3.25),grid='x')
    p.data('a',rr)
    keys=['symmetric','separate','ordered','function','request']
    groups=['base','extended','all']
    group_rows(b,['Common','Separate','Ordered','Score map','Request'])
    sums=[]
    for j,(scope,n,co,m)in enumerate(zip(groups,['Base','Extended','All four'],[GREY,PLUM,TEAL],['s','^','o'])):
        sub=select(fam,support=scope)
        assert len(sub)==165
        x=[sum(int(z[t])for z in sub)for t in keys]
        assert sorted(x)==x
        curve(b,x,np.arange(5)+(j-1)*.24,co,m,None,open=j<2,size=4.25)
        sums.extend(dict(scope=scope,tier=k,available=v,tasks=len(sub))for k,v in zip(keys,x))
    above(b,[sample('Base',GREY,'s',True),sample('Extended',PLUM,'^',True),sample('All four',TEAL)],columnspacing=1.)
    axes(b,'Feasible calibration tasks','',[0,40,80,120,165],xr=(-6,173),grid='x')
    p.data('b',sums)
    ss=select(p.read(ORD+'evaluation/scores.csv'),reference='joint',support='all',method='spectrum')
    items=[v for v in ss if v['cut']!='grid' and v['policy']in ['symmetric','separate']]
    labs=sorted({v['cut']for v in items},key=int)
    assert len(labs)==14
    for ax,k,field,title in [(c,'c','answers','Requests answered (%)'),(d,'d','bad_paths','Paths with a violation (%)')]:
        for j,(method,_,co,m)in enumerate(PF):
            for i,cut in enumerate(labs):
                v=single(items,policy=method,cut=cut);xx=i+(j-.5)*.32
                if v['issued']=='0':
                    label(ax,xx,.066,'×',co,9.,'center',b=True,transform=ax.get_xaxis_transform())
                    continue
                y=float(v[field])*(.25 if field=='answers'else 1.)
                curve(ax,[xx],[y],co,m,None,j==0,size=4.2)
        above(ax,[sample('Common',GREY,'s',True),sample('Separate',BLUE),sample('Withheld',GREY,'x')],columnspacing=.93)
        axes(ax,'Threshold (MN m)',title,range(14),xr=(-.62,13.62),yr=(86,101.4)if k=='c'else(-2,10.))
        ax.set_xticklabels(labs,rotation=55,ha='right',rotation_mode='anchor')
        ax.set_yticks([90,92,94,96,98,100]if k=='c'else[0,2,4,6,8,10])
        p.data(k,items)
    p.finish()
def sign_change():
    p=Plate(19,376);u=W/2
    a=p.at('a',0,0,u,184,(44,23,12,33))
    b=p.at('b',u,0,u,184,(44,23,13,33))
    c=p.at('c',0,186,u,190,(45,23,11,32),'x')
    d=p.at('d',u,186,u,190,(48,23,13,33),'x')
    ss=select(p.read(Z+'diagnostics.csv'),ref='joint',method='spectrum')
    assert len(ss)==400
    classes=[(True,TEAL,'o','Both improve'),(False,GREY,'^','Other')]
    for j,(v,co,m,_)in enumerate(classes):
        data=select(ss,lower_both=int(v))
        for ax,x,y in [(a,'shortfall','change'),(b,'symmetric_saving','directional_saving')]:
            ax.scatter(col(data,x),col(data,y),s=8,marker=m,lw=.55,edgecolor=co,facecolor='none'if j else co,zorder=4-j)
    for ax in [a,b]:
        ref(ax,0,BORDER);ref(ax,0,BORDER,True)
        above(ax,[sample(n,co,m,k>0)for k,(v,co,m,n)in enumerate(classes)])
    t=col(ss,'shortfall');y=col(ss,'change')
    lo=min(t.min(),y.min())-3;hi=max(t.max(),y.max())+3
    curve(a,[lo,hi],[lo,hi],GREY,None,'--',lw=.84)
    axes(a,'Initial shortfall (MN m)','Predicted change (MN m)',xr=(lo,hi),yr=(lo,hi))
    axes(b,'Symmetric gain (MN m)','Directional gain (MN m)')
    b.margins(.075)
    x0,x1=b.get_xlim();y0,y1=b.get_ylim()
    curve(b,[max(x0,-y1),min(x1,-y0)],[-max(x0,-y1),-min(x1,-y0)],GREY,None,'--',lw=.83)
    b.set_xlim(x0,x1);b.set_ylim(y0,y1)
    for ax,k in [(a,'a'),(b,'b')]:nice(ax);nice(ax,5,'x');visible(ax);p.data(k,ss)
    summary=select(p.read(Z+'summary.csv'),reference='joint',method='spectrum',subset='all')
    rs=[single(summary,support='%g'%e)for e in SUP]
    group_rows(c,['%g m'%e for e in SUP])
    for k,r in enumerate(rs):
        x=float(r['at_old']);y=float(r['reselection_plus']);z=float(r['change'])
        assert abs(x+y-z)<1.e-9
        for j,(field,co,m) in enumerate([('at_old',PLUM,'s'),('reselection_plus',GOLD,'^'),('change',BLUE,'o')]):
            curve(c,[float(r[field])],[k+(j-1)*.23],co,m,None,j<2,size=4.45)
    ref(c,vert=True)
    above(c,[sample('Old time',PLUM,'s',True),sample('Reselection',GOLD,'^',True),sample('Net',BLUE)],columnspacing=.9)
    c.set_xlabel('Contribution to peak change (MN m)');xpad(c);p.data('c',rs)
    se=select(p.read(Z+'intervals.csv'),reference='joint',support='all')
    methods=['spectrum','finite','matrix','spectrum_scaled','finite_scaled','matrix_scaled']
    group_rows(d,['Spectral','Finite','Matrix','S × gain','F × gain','M × gain'])
    t=[]
    for k,method in enumerate(methods):
        for j,(field,co,m)in enumerate([('symmetric_saving',PLUM,'s'),('directional_saving',TEAL,'^'),('saving',BLUE,'o')]):
            v=single(se,method=method,metric=field);t.append(v)
            interval(d,k,*[float(v[key])for key in ['lo','mean','hi']],co,m,(j-1)*.247,j<2,4.05,.062)
    ref(d,vert=True);d.set_xlabel('Reduction in absolute error (MN m)');xpad(d)
    above(d,[sample('Symmetric',PLUM,'s',True),sample('Directional',TEAL,'^',True),sample('Net',BLUE)],columnspacing=.9)
    p.data('d',t);p.finish()
if __name__=='__main__':order();sign_change()

