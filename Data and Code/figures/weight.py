from changes import *
MODELS={'original':'No weight','opposite':'Reverse sign','plus':'With weight','no_pressure':'No pressure',
        'no_drag':'No drag','no_spin':'No rotary','prescribed':'With angle'}
BR={'std':'Reference','dt':'Half step','mesh':'Fine mesh','both':'Both','outer10':'Outer only','fill01':'Fill only',
    'dry00':'Neither','no_drag':'No drag','wave':'Three off','bed':'Bed end','steady':'Steady aero',
    'wind':'No water','long':'Long base','longwind':'Long, dry'}
def range_dot(ax,x,y,col,m,open=False,lw=.78):
    lo,mid,hi=np.percentile(x,[0,50,100])
    ax.plot([lo,hi],[y,y],color=col,lw=lw)
    curve(ax,mid,y,col,m,None,open=open,size=4.2)
def effect():
    p=Plate('S30',369)
    u=155;w=W/2
    a=p.at('a',0,0,w,u,(41,23,12,32))
    b=p.at('b',w,0,w,u,(42,23,7,32))
    c=p.at('c',0,u,w,369-u,(69,22,9,31),'x')
    d=p.at('d',w,u,W-w,369-u,(60,22,11,31),'x')
    f='lever/standard/examples/test001_std_22.5_15.001.npz'
    with p.binary(f)as data:
        t=data['time'];g=(t>=120)&(t<=150)
        raw=[dict(t_s=x,initial_kNm=r*1e3,gravity_kNm=w*1e3,final_kNm=s*1e3)
             for x,r,w,s in zip(t[g],data['base'][g],data['weight'][g],data['residual'][g])]
    assert len(raw)==601 and max(abs(r['initial_kNm']+r['gravity_kNm']-r['final_kNm'])for r in raw)<1e-9
    syms=[('initial_kNm','Initial',GREY,'-'),('gravity_kNm','Weight',GOLD,'--'),('final_kNm','Updated',TEAL,'-')]
    for k,_,colr,s in syms:curve(a,col(raw,'t_s'),col(raw,k),colr,None,s,lw=.98)
    axes(a,'Time (s)','Moment (kN m)',range(120,151,5),range(-10,11,5),(120,150),(-11.1,11.3))
    above(a,[key(t,c,None,s)for _,t,c,s in syms],handlelength=1.65,columnspacing=1.1)
    p.data('a',raw)
    energy=select(p.read('lever/standard/energy_standard.csv'),group='test')
    t=[]
    for j,(name,co,m) in enumerate(HEAD):
        z=select(energy,h=H[j]);x=col(z,'increment')/col(z,'base');v=col(z,'with_weight')/col(z,'base')
        delta=1.+col(z,'cross')/(2*col(z,'increment')*col(z,'base'))
        assert len(z)==120 and abs((x-1)**2+2*x*delta-v**2).max()<1.e-9
        curve(b,(x-1)*100,100*v,co,m,None,open=j==1,size=2.6,lw=.6,markeredgewidth=.61)
        t.extend(dict(a,amplitude_mismatch_pct=(x1-1)*100,remaining_pct=v1*100,alignment_deficit=d1)
                   for a,x1,v1,d1 in zip(z,x,v,delta))
    ref(b,0,BORDER,True);axes(b,'Amplitude mismatch (%)','Residual retained (%)',range(-1,5),[0,3,6,9,12],(-1.14,4.15),(0,12.52))
    above(b,hkey(),handlelength=1.)
    p.data('b',t)
    raw=[i for i in select(p.read('lever/standard/sections.csv'),group='test')if i['model']in MODELS]
    group_rows(c,list(MODELS.values()))
    c.set_xscale('log');c.set_xlim(.085,39);logticks(c,'x',[.1,.3,1,3,10,30])
    c.set_xlabel('RMS error (kN m)')
    for i,v in enumerate(MODELS):
        for j,(name,co,m)in enumerate(HEAD):
            z=select(raw,model=v,h=H[j]);assert len(z)==120
            range_dot(c,col(z,'rms')*1.e3,i+(j-.5)*.35,co,m,j==1,1.)
    above(c,hkey(),handlelength=1.)
    p.data('c',raw)
    arms=p.read('lever/arms/energy_arms.csv')
    assert set(BR)==set(r['branch']for r in arms)
    group_rows(d,list(BR.values()))
    d.set_xlim(-.31,30.8);d.set_xticks(range(0,31,5));d.set_xlabel('Residual retained (%)')
    for i,v in enumerate(BR):
        z=select(arms,branch=v);assert len(z)==24
        r=100*col(z,'with_weight')/col(z,'base')
        range_dot(d,r,i,INK,'o',lw=1.06)
    above(d,[key('Median and range',INK,'o')])
    p.data('d',[dict(r,remaining_pct=float(r['with_weight'])*100/float(r['base']))for r in arms])
    p.finish()
if __name__=='__main__':effect()
