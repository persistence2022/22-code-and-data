from weight import *
BEAMS=[('Beam 1',BLUE,'o'),('Beam 2',RED,'^'),('Beam 3',TEAL,'s')]
FILTERS=[('0','amplitude'),('8192','raw'),('32768','raw'),('8192','equal_rms'),('32768','equal_rms')]
WINDOWS=[('8192',BLUE,'o'),('32768',RED,'^')]
FILTERLAB=['Scalar','8192','32768','8192 RMS','32768 RMS']
LOAD=[1,4,8,12]
BANDS=['full','no_low','no_high','band']
BKEY=[('Full',INK,'o'),('≥10 Hz',GOLD,'^'),('≤2 kHz',PLUM,'s'),('10 Hz to 2 kHz',TEAL,'D')]
def bkeys():return [sample(n,c,m,i==2)for i,(n,c,m)in enumerate(BEAMS)]
def wkeys():return [sample(n,c,m,i==1)for i,(n,c,m)in enumerate(WINDOWS)]
def sortecdf(ax,x,c,s):
    y=np.arange(len(x)+1)*100./len(x)
    u=np.r_[x.min(),np.sort(x)]
    curve(ax,u,y,c,None,s,lw=1.16,drawstyle='steps-post')
def field(ax,xt,xlabel,xr,terms=FILTERLAB):
    group_rows(ax,terms);ax.set_xlabel(xlabel);ax.set_xticks(xt);ax.set_xlim(*xr)
    ref(ax,0,BORDER,True)
def compare():
    p=Plate(18,365);w=W/2
    a=p.at('a',0,0,w,173,(55,22,9,31),'x')
    b=p.at('b',w,0,w,173,(43,26,9,31))
    c=p.at('c',0,173,w,192,(55,29,9,32),'x')
    d=p.at('d',w,173,w,192,(43,29,9,32))
    full=p.read('orion/controls/by_beam.csv')
    effects=[]
    field(a,[-.10,-.075,-.05,-.025,0,.025],'Change in threshold length',(-.103,.035))
    for i,(n,m) in enumerate(FILTERS):
        for j,(_,co,mk)in enumerate(BEAMS):
            s=select(full,window=n,mode=m,beam=j+1)
            f=single(s,method='identity');v=single(s,method='none')
            off=float(f['obligation'])-float(v['obligation'])
            effects.append(dict(window=n,mode=m,beam=j+1,original=v['obligation'],own=f['obligation'],delta=off))
            curve(a,off,i+(j-1)*.255,co,mk,None,open=j==2,size=4.)
    above(a,bkeys(),columnspacing=1.,handlelength=.94)
    a.xaxis.set_major_formatter(FuncFormatter(lambda x,p:('%g'%x).replace('-','−')))
    p.data('a',effects)
    allq=p.read('orion/controls/peaks.csv');ec=[]
    ref(b,0,BORDER,True)
    keys=[]
    for j,(n,co,mk)in enumerate(WINDOWS):
        v=select(allq,window=n);assert len(v)==432
        for m,ls in [('even','-'),('odd','--')]:
            xs=100*col(v,m)/col(v,'p')
            sortecdf(b,xs,co,ls)
            keys.append(key(n+' '+m,co,None,ls))
        ec.extend(dict(r,even_pct=100*float(r['even'])/float(r['p']),odd_pct=100*float(r['odd'])/float(r['p']))for r in v)
    axes(b,'Peak component relative to baseline (%)','Records at or below (%)',range(-20,41,10),range(0,101,25),(-23,42),(-2.,102))
    above(b,keys,n=2,y=1.006,handlelength=2.1,columnspacing=1.4,labelspacing=.125)
    p.data('b',ec)
    raw=p.read('orion/controls/overall.csv')
    pairs=p.read('orion/controls/permutations.csv')
    field(c,[-.1,-.075,-.05,-.025,0,.025],'Change in threshold length',(-.103,.039))
    c.xaxis.set_major_formatter(FuncFormatter(lambda x,p:('%g'%x).replace('-','−')))
    z=[]
    for i,(n,m) in enumerate(FILTERS):
        pr=select(pairs,window=n,mode=m)
        obs=select(raw,window=n,mode=m)
        org=float(single(obs,method='none')['obligation'])
        for r in pr:
            label0='Own'if r['assignment']=='123'else'Mixed'
            u=float(r['delta']);assert abs(float(r['obligation'])-org-u)<1.e-12
            z.append(dict(window=n,mode=m,condition=label0,assignment=r['assignment'],baseline=org,delta=u))
        u=float(single(obs,method='reverse')['obligation'])-org
        z.append(dict(window=n,mode=m,condition='Reverse',assignment='123',baseline=org,delta=u))
        mix=col(select(z,window=n,mode=m,condition='Mixed'),'delta')
        assert len(mix)==5
        c.hlines(i+.25,min(mix),max(mix),lw=2.35,color=GREY)
        c.vlines([min(mix),max(mix)],i+.17,i+.33,lw=.86,color=GREY)
        curve(c,float(single(pr,assignment='123')['delta']),i-.25,INK,'D',None)
        curve(c,u,i,GOLD,'s',None,open=True)
    above(c,[sample('Own',INK,'D'),sample('Reverse',GOLD,'s',True),key('Other assignments',GREY,None,'-',lw=2.35)],handlelength=1.23,columnspacing=.88)
    p.data('c',z)
    zv=[]
    for j,(n,co,mk)in enumerate(WINDOWS):
        v=select(pairs,window=n,mode='raw')
        base=single(raw,window=n,mode='raw',method='none')
        for r in v:
            x=float(r['delta']);y=float(r['wave_error'])-float(base['wave_error'])
            own=r['assignment']=='123'
            curve(d,x,y,co,mk,None,open=not own,size=5.5 if own else 4.,lw=.78,markeredgewidth=.88)
            zv.append(dict(r,wave_baseline=base['wave_error'],delta_wave=y))
    ref(d,0,BORDER)
    axes(d,'Change in threshold length','Change in waveform error',[-.10,-.08,-.06,-.04],np.arange(0,.101,.02),(-.101,-.031),(-.005,.100))
    above(d,[sample(n+' '+t,co,mk,j==1)for n,co,mk in WINDOWS for j,t in enumerate(('own','other'))],n=2,y=1.008,columnspacing=1.55,handlelength=1.1,labelspacing=.14)
    p.data('d',zv)
    p.finish()



def scalar():
    p=Plate('S33',359)
    w=230
    a=p.at('a',0,0,w,359,(60,22,9,34),None)
    b=p.at('b',w,0,W-w,180,(66,23,10,31),'x')
    c=p.at('c',w,180,W-w,179,(46,23,10,31),'x')
    data=p.read('orion/scalar_contrasts.csv')
    order=[10,20,30,60];yvals=[]
    for j in range(3):
        for k,s in enumerate(LOAD):
            y=j*4+k+j*.2
            yvals.append(y)
            for i,t in enumerate(order):
                r=single(data,beam=j+1,level=s,torque=t)
                x=float(r['u_5_1'])*1000
                level=.06+.92*math.sqrt(abs(x)/450)
                level=min(level,.60) if level<=.79 else 1.
                a.add_patch(Rectangle((i-.486,y-.478),.972,.956,facecolor=hue(RED if x>0 else TEAL,level),lw=0))
                label(a,i,y,('%.1f'%x).replace('-','−'),WHITE if level>.875 else INK,ha='center',sz=8.3)
    a.set_xticks(range(4),order);a.set_yticks(yvals,[str(x)for x in LOAD]*3)
    for j in range(3):label(a,-1.68,4.2*j+1.5,'Beam '+str(j+1),INK,8.35,ha='center',b=True,rotation=90,clip_on=False)
    a.set_xlim(-.51,3.52);a.set_ylim(11.91,-.52)
    a.set_xlabel('Tightening torque (cN m)')
    a.set_ylabel('Base level (m/s²)',labelpad=22)
    note(a,.995,1.041,'×1000',ha='right',sz=8.2)
    a.tick_params(length=0)
    for s in ('bottom','left'):a.spines[s].set_visible(False)
    above(a,[swatch('Shorter',TEAL),swatch('Longer',RED)],columnspacing=1.5,handlelength=1.55,y=1.012)
    p.data('a',data)
    modes=['current','rms','crest','transfer','half','own','other_old']
    q=select(p.read('orion/scalar_overall.csv'),split='both',centred=1)
    group_rows(b,['Peers','Gain only','Crest only','Both','Half of both','Own old','Peer old'])
    for j,(n,co,mk)in enumerate([('5',BLUE,'o'),('10',PLUM,'^'),('20',GOLD,'s')]):
        x=[float(single(q,method=m)['u_'+n+'_1'])for m in modes]
        curve(b,x,np.arange(len(modes))+(j-1)*.24,co,mk,None,open=j==2,size=3.56)
    b.set_xlim(.081,.194);b.set_xticks([.09,.11,.13,.15,.17,.19])
    b.set_xlabel('Threshold length')
    above(b,[sample(t+'%',co,mk,j==2)for j,(t,co,mk)in enumerate([('5',BLUE,'o'),('10',PLUM,'^'),('20',GOLD,'s')])],columnspacing=1.3,handlelength=1.1)
    p.data('b',q)
    vals=select(p.read('orion/extremes/means.csv'),drop_folder=0,target_beam=0,band='full')
    field(c,[-.12,-.09,-.06,-.03,0,.03],'Reduction in squared log error',(-.124,.032),['All']+[f'{x} m/s²'for x in LOAD])
    styles=[('benefit_g','Gain',BLUE,'o'),('benefit_c','Crest',RED,'^'),('interaction','Cross',PLUM,'s'),('benefit','Total',INK,'D')]
    for k,(_,n,co,mk)in enumerate(styles):
        xx=[float(single(vals,level=v)[styles[k][0]])for v in [0]+LOAD]
        yy=np.arange(5)+.207*(k-1.5)
        for x,y in zip(xx,yy):curve(c,[0,x],[y,y],co,None,'-',lw=.82)
        curve(c,xx,yy,co,mk,None,open=k==2,size=3.6)
    above(c,[sample(n,co,mk,j==2)for j,(_,n,co,mk)in enumerate(styles)],columnspacing=.96,handlelength=.88)
    p.data('c',vals)
    p.finish()

def waveform():
    p=Plate('S34',363);w=W/2
    a=p.at('a',0,0,w,181,(42,22,9,31))
    b=p.at('b',w,0,w,181,(43,22,9,31))
    c=p.at('c',0,181,w,182,(58,23,10,33),'x')
    d=p.at('d',w,181,w,182,(52,23,10,33),'x')
    rows=p.read('orion/wave_contrasts.csv')
    for j,(_,co,mk)in enumerate(BEAMS):
        f=select(rows,beam=j+1);assert len(f)==16
        curve(a,col(f,'u_5_1'),col(f,'wave_error'),co,mk,None,size=3.85,open=j==2)
    ref(a,0,BORDER,True);ref(a,0,BORDER)
    axes(a,'Change in threshold length','Change in waveform error',[-.12,-.09,-.06,-.03,0,.03],[-.01,0,.01,.02],(-.14,.038),(-.016,.027))
    above(a,bkeys(),columnspacing=.91,handlelength=.89)
    p.data('a',rows)
    errs=[x for x in p.read('orion/wave_errors.csv') if x['method']=='transfer'and x['lo']=='10'and x['window']=='full']
    for j,(n,co,mk)in enumerate(WINDOWS):
        f=select(errs,fft=n);assert len(f)==432
        sortecdf(b,100*np.expm1(col(f,'log_error')),co,'-'if j==0 else'--')
    ref(b,0,BORDER,True)
    mn,mx=100*np.expm1([min(col(errs,'log_error')),max(col(errs,'log_error'))])
    x0,x1=math.floor(mn/10)*10,math.ceil(mx/10)*10
    axes(b,'Signed peak error (%)','Records at or below (%)',range(x0,x1+1,20),range(0,101,25),(x0-1.,x1+1.),(-2.,102))
    above(b,[key(n,co,None,'-'if j==0 else'--')for j,(n,co,mk)in enumerate(WINDOWS)],handlelength=2.2)
    p.data('b',[dict(r,signed_pct=100*np.expm1(float(r['log_error'])))for r in errs])
    allq=p.read('orion/wave_overall.csv')
    seq=['current','transfer','half','own']
    panel=select(allq,lo=10,window='full')
    group_rows(c,['Peers','Plus old','Half old','Own old'])
    for j,(n,co,mk)in enumerate(WINDOWS):
        x=[single(panel,fft=n,method=m)for m in seq]
        curve(c,col(x,'u_5_1'),np.arange(4)+.29*(j-.5),co,mk,None,open=j==1,size=4.15)
    c.set_xlim(.188,.77);c.set_xticks(np.arange(.2,.76,.1));c.set_xlabel('Threshold length')
    above(c,wkeys(),handlelength=1.2)
    p.data('c',panel)
    z=[]
    for i,(lo,window) in enumerate([(10,'full'),(10,'inner'),(5,'full'),(5,'inner')]):
        for j,(n,co,mk)in enumerate(WINDOWS):
            A,B=[single(allq,lo=lo,window=window,fft=n,method=t)for t in seq[:2]]
            diff=float(B['u_5_1'])-float(A['u_5_1'])
            delta=float(B['wave_error'])-float(A['wave_error'])
            z.append(dict(fft=n,lo=lo,window=window,delta=diff,wave_delta=delta,
                          current=A['u_5_1'],transfer=B['u_5_1'],wave_current=A['wave_error'],wave_transfer=B['wave_error']))
            y=i+.31*(j-.5)
            curve(d,[diff,delta],[y,y],co,None,'--' if j else '-',lw=.88)
            curve(d,diff,y,co,'o',None,size=4.15)
            curve(d,delta,y,co,'s',None,size=3.95,open=True)
    field(d,[-.08,-.04,0,.04],'Change from peer prediction',(-.092,.043),['10 Hz, full','10 Hz, core','5 Hz, full','5 Hz, core'])
    above(d,[sample('Length',INK,'o'),sample('Waveform',INK,'s',True),key('8192',BLUE),key('32768',RED,None,'--')],handlelength=1.32,columnspacing=.95)
    p.data('d',z);p.finish()



def extremes():
    p=Plate('S36',397);w=W/2
    a=p.at('a',0,0,w,173,(44,22,9,32))
    b=p.at('b',w,0,w,173,(42,22,10,32))
    c=p.at('c',0,173,w,224,(44,35,10,32),'x')
    d=p.at('d',w,173,w,224,(58,22,10,32),None)
    totals=select(p.read('orion/extremes/features.csv'),band='full')
    energy=p.read('orion/extremes/energy.csv')
    v=[]
    for u in energy:
        t=single(totals,case=u['case'])
        v.append(dict(case=u['case'],beam=t['beam'],level=t['level'],torque=t['torque'],
               fraction_pct=100*float(u['high_vel_power_fraction']),at_original_pct=100*float(u['high_at_peak'])/float(t['peak']),
               crest=t['crest'],original=t['peak'],high=u['high_at_peak']))
    assert len(v)==540 and sum(r['at_original_pct']>50 for r in v)==14
    a.set_xscale('log');logticks(a,'x',[.0001,.001,.01,.1,1])
    for j,(_,co,mk)in enumerate(BEAMS):
        r=select(v,beam=j+1)
        curve(a,col(r,'fraction_pct'),col(r,'at_original_pct'),co,mk,None,size=2.48,open=j==2,markeredgewidth=.5)
    a.set_yscale('symlog',linthresh=.5,linscale=.96)
    logticks(a,'y',[-.5,0,.5,1,3,10,30,100])
    ref(a,50,BORDER)
    axes(a,'Mean square above 2 kHz (%)','Peak share above 2 kHz (%)',None,None,(.000075,2.4),(-.55,115))
    above(a,bkeys(),columnspacing=.91,handlelength=.92)
    p.data('a',v)
    selected=max(v,key=lambda r:float(r['crest']))['case']
    trace=select(p.read('orion/extremes/local.csv'),case=selected)
    parts=[dict(r,below=float(r['velocity'])-float(r['high']))for r in trace]
    styles=[('velocity','Full',INK,'-'),('below','≤2 kHz',TEAL,'--'),('high','>2 kHz',RED,'-.')]
    for k,n,co,s in styles:curve(b,col(parts,'relative_s')*1e3,col(parts,k)*1e3,co,None,s,lw=1.02)
    axes(b,'Time from peak (ms)','Velocity (mm/s)',[-2,-1,0,1,2],range(-200,101,50),(-2.04,2.04),(-201,104))
    above(b,[key(n,co,None,ls)for _,n,co,ls in styles],handlelength=1.61,columnspacing=.9)
    p.data('b',parts)
    groups=select(p.read('orion/extremes/means.csv'),target_beam=0)
    y=select(groups,drop_folder=0)
    field(c,[0,.04,.08,.12,.16],'Change in threshold length',(-.012,.177),['All']+[f'{x} m/s²' for x in LOAD])
    for j,(n,co,mk)in enumerate(BKEY):
        x=[float(single(y,band=BANDS[j],level=lev)['delta_U'])for lev in [0]+LOAD]
        row=np.arange(5)+(j-1.5)*.19
        for v,g in zip(x,row):curve(c,[0,v],[g,g],co,None,'-',lw=.8)
        curve(c,x,row,co,mk,None,size=3.65,open=j in (1,2))
    above(c,[sample(n,co,mk,j in (1,2))for j,(n,co,mk)in enumerate(BKEY)],n=2,y=1.011,handlelength=1.,columnspacing=1.43)
    p.data('c',y)
    z=select(groups,level=0)
    lab=['None'];coord=[(0,0)]
    for beam in range(4):
        for folder in range(1,4):
            lab.append(('All'if not beam else'B'+str(beam))+' / '+str(folder))
            coord.append((beam,folder))
    for r,(u,l)in enumerate(coord):
        for i,n in enumerate(BANDS):
            t=single(z,drop_beam=u,drop_folder=l,band=n)
            x=float(t['delta_U'])*1000
            assert x>0
            g=x/120
            g=1. if g>.72 else min(.61,g)
            d.add_patch(Rectangle((i-.493,r-.468),.986,.936,facecolor=hue(RED,g),lw=0))
            label(d,i,r,'%.1f'%x,WHITE if g>.755 else INK,ha='center',sz=8.16,b=r==0)
    d.set_ylim(12.5,-.5);d.set_xlim(-.5,3.5)
    d.set_yticks(range(13),lab)
    d.set_xticks(range(4),['Full','≥10 Hz','≤2 kHz','Band'])
    d.set_xlabel('Velocity and base filters')
    d.set_ylabel('Old group omitted',labelpad=3.6)
    d.tick_params(length=0,pad=3.)
    for spine in ('bottom','left'):d.spines[spine].set_visible(False)
    for r in (.5,3.5,6.5,9.5):ref(d,r,WHITE,ls='-',lw=1.22)
    above(d,[swatch('Increase in threshold length ×1000',RED)],handlelength=1.6,y=1.013)
    p.data('d',z)
    p.finish()

if __name__=='__main__':compare();scalar();waveform();extremes()
