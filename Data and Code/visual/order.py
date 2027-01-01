from group import *
def ladder():
    p=Work(32,465)
    a,b,c,d,e,f=p.layout(3,2,pad=(40,23,10,32))
    old=[]
    for i,g in enumerate(COHORTS):
        t=p.csv(g+'/ladder');old+=t
        r=as_sorted(select(t,method='spectrum'))
        for key0 in ['edges','comparable','g_min']:
            assert np.array_equal(col(r,key0),col(as_sorted(select(t,method='finite')),key0))
        for ax,col0,den in [(a,'comparable','total_pairs'),(b,'edges','total_pairs')]:
            curve(ax,np.arange(4),100*col(r,col0)/col(r,den),*CODES[g],open=g!='Z',size=4)
    for ax,ylab in [(a,'Comparable pairs (%)'),(b,'Conflicting pairs (%)')]:
        inputs(ax);axes(ax,None,ylab);ax.set_ylim(-.025*ax.get_ylim()[1],1.04*ax.get_ylim()[1]);fix_ticks(ax)
        bg(ax,.59,1.41);cohort_lines(ax)
    p.data('a',[{k:t[k]for k in ('cohort','n','scheme','comparable','total_pairs')}for t in old if t['method']=='spectrum'])
    p.data('b',[{k:t[k]for k in ('cohort','n','scheme','edges','self_edges','total_pairs')}for t in old if t['method']=='spectrum'])
    q=select(old,cohort=EVAL)
    z=as_sorted(select(q,method='spectrum'))
    x=np.arange(4)
    c.bar(x,col(z,'g_min'),width=.55,color=hue(PLUM,.82),edgecolor=PLUM,lw=.66)
    for xx,t in zip(x,z):label(c,xx,float(t['g_min'])+.04*max(col(z,'g_min')),t['g_min'],PLUM,8.35,'center',b=True)
    cc=[swatch('Minimum',hue(PLUM,.82),PLUM)]
    for j,(m,name,cl,mk,sty)in enumerate(MODES):
        r=as_sorted(select(q,method=m))
        assert len(set(col(r,'fail')))==1
        ref(c,int(r[0]['fail']),cl,ls=sty,lw=1.24,z=4);cc.append(key(name,cl,None,sty))
        u=x+off(j,2,.19)
        y=col(r,'p');lo=100*col(r,'lower');obs=100*col(r,'gap')
        for h,tt in enumerate(r):
            yy=y[h];opened=tt['gate_open']=='0'
            point(d,u[h],yy,cl,mk,5.3,open=opened)
        for xx,low,high in zip(u,lo,obs):
            solid(e,[xx,xx],[low,high],cl,lw=1.12)
            solid(e,[xx-.057,xx+.057],[low,low],cl,lw=.87)
            point(e,xx,high,cl,mk,4.42,open=j==1)
    for u in (c,d,e):
        inputs(u);bg(u,.55,1.45)
    axes(c,None,'Failed paths',yr=(0.,max(max(col(z,'g_min')),max(col(q,'fail')),1)*1.25))
    nice(c,5,integer=True);fix_ticks(c);above(c,cc,columnspacing=.6,handlelength=1.17)
    ref(d,.025,GREY,ls='--')
    pmin=min(col(q,'p'));k=min(-2,int(np.floor(np.log10(pmin))))
    loglevels(d,list(range(0,k-1,-max(1,int(np.ceil(abs(k)/5)))))[::-1])
    axes(d,None,'Largest paired tail',yr=(min(.004,pmin*.10),1.6))
    above(d,[sample('Spectral',BLUE,'o'),sample('Finite memory',RED,'^'),key('0.025',GREY,None,'--')],columnspacing=.8,handlelength=1.2)
    ref(e,0,GREY,ls=':');axes(e,None,'Gap (percentage points)');fix_ticks(e)
    above(e,[*method_handles(False),sample('Lower bound',GREY,'_',ms=7.)],columnspacing=.58,handlelength=.94)
    p.data('c',q);p.data('d',q);p.data('e',q)
    rec=precalc('decisions',p);size=N[EVAL];matrix=[]
    for j,(m,name,cl,mk,sty) in enumerate(MODES):
        r=select(rec,method=m)
        failure=single(q,scheme='M',method=m)
        for a0,v in enumerate([None,*LENGTHS]):
            t=r if v is None else select(r,ell=v)
            group={x['tag']for x in t}
            wrong={x['tag']for x in t if int(x['wrong'])}
            fail={x['tag']for x in t if int(x['bad'])}
            assert len(group)==size and wrong<=fail
            if v is None:assert len(fail)==int(failure['fail'])
            xx=a0+off(j,2,.34)
            f.bar(xx,len(wrong),color=cl,edgecolor=cl,width=.31,lw=.69)
            if fail-wrong:f.bar(xx,len(fail-wrong),bottom=len(wrong),color=WHITE,edgecolor=cl,width=.31,lw=.9)
            matrix.append(dict(method=m,ell=v if v else 'any',n=size,wrong=len(wrong),defer_only=len(fail-wrong),failure=len(fail)))
    cats(f,['Any','7.5','10','22.5','30'])
    axes(f,'Equivalent length (m)','Failed paths')
    nice(f,5,integer=True);f.set_ylim(0.,max(1,max(r['failure']for r in matrix))*1.14)
    fix_ticks(f)
    choices=[swatch('Spectral',BLUE),swatch('Finite memory',RED)]
    if any(r['defer_only']for r in matrix):choices.append(swatch('Defer only',WHITE,GREY))
    above(f,choices,columnspacing=.79,handlelength=1.16)
    p.data('f',matrix);p.finish()
def ranks():
    p=Work(33,339)
    a,b,c,d=p.layout(pad=(41,23,10,32))
    ctrl=['reaction','within_cells','labels_M','labels_MR']
    names=['Rank','Local rank','Cell A','Cell B']
    obs=precalc('rank_controls',p)
    for letter,ax,kind,ylab in [('a',a,'minimum','Minimum failures'),('b',b,'conflicts','Conflicting pairs')]:
        rows=[single(obs,control=co,quantity=kind)for co in ctrl]
        t=np.arange(4)
        for j,r in enumerate(rows):
            x=j-.09
            lo,hi=[float(r[k])for k in ['q025','q975']]
            solid(ax,[x,x],[lo,hi],BLUE,lw=1.18)
            for y in [lo,hi]:solid(ax,[x-.055,x+.055],[y,y],BLUE,lw=.89)
            point(ax,x,float(r['average']),BLUE,'o',4.55,True)
            point(ax,x+.19,float(r['original']),PLUM,'s',4.55)
        cats(ax,names)
        axes(ax,'Randomised quantity',ylab);nice(ax,5,integer=True);fix_ticks(ax)
        above(ax,[sample('Mean',BLUE,'o',True),key('Central 95%',BLUE),sample('Actual',PLUM,'s')])
        p.data(letter,rows)
    raw=precalc('rank_margins',p)
    for key0,ax,mode in [('c',c,'reaction'),('d',d,'within_cells')]:
        t=select(raw,control=mode)
        data=[]
        for gap in seq(t,'separation',int):
            part=select(t,separation=gap)
            n=sum(col(part,'linked',int))
            nr=sum(col(part,'removed',int))
            if n<=0:continue

            data.append(dict(gap=gap,denominator=int(n),removed=int(nr),expected=sum(float(v['prob'])*int(v['linked']) for v in part)))
        assert data
        q=single(obs,control=mode,quantity='conflicts')
        found=sum(z['denominator']-z['removed']for z in data)
        assert found==int(q['ranked'])
        assert abs(sum(z['denominator']-z['expected']for z in data)-float(q['expectation']))<1.e-5
        for k,l in [('removed',PLUM),('expected',BLUE)]:
            val=np.cumsum(col(data,k));x=col(data,'gap')
            ax.step(x,val,where='post',color=l,ls='-'if l==PLUM else'--',lw=1.23)
        axes(ax,'Separation in section rank','Conflicts removed')
        nice(ax,6,axis='x',integer=True);fix_ticks(ax,'x');counts(ax)
        above(ax,[key('Actual',PLUM),key('Exact mean',BLUE,None,'--')])
        p.data(key0,data);p.data(key0+'_source',t)
    p.finish()
def windows():
    p=Work(34,478)
    a,b,c,d,e,f=p.layout(3,2,pad=(39,23,11,32))
    profile=precalc('window_profile',p)
    for r0 in profile:
        r0['defer_failure']=int(r0['bad_requests'])-int(r0['wrong_requests'])
        assert 0<=r0['defer_failure']<=int(r0['miss_requests'])
    m=precalc('context',p)
    paths=precalc('path_windows',p)
    holds=[]
    for i,(method,name,cl,mk,sty)in enumerate(MODES):
        v=select(profile,method=method)
        tx=col(v,'radius_s')
        assert len(v)==5401 and abs(tx[-1]-270)<1e-8
        x=np.log10(tx+.1)
        for u,field in [(a,'bad'),(b,'wrong_requests'),(c,'defer_failure')]:
            u.step(x,col(v,field),where='post',color=cl,ls=sty,lw=1.18)
            ticks=[0,10,40,200,600,1800,5400]
            y=col(v,field)
            dots(u,x[ticks],y[ticks],cl,mk,open=i==1)
        histories=select(paths,method=method)
        for j,(k,co)in enumerate([('final_peak_at',cl),('final_action_at',cl)]):
            l=np.sort(col(histories,k)*.05)
            assert min(l)>=0.
            v0=np.searchsorted(l,tx+1.e-8,side='right')/len(l)*100
            xx=x
            d.step(xx,v0,color=cl,ls=sty if j else ('-.' if i else ':'),where='post',lw=1.13)
            t=np.array([0,10,40,200,600,1800,5400])
            dots(d,xx[t],v0[t],cl,mk if j else 's',open=j==0 or i==1,size=3.3)
        for k,ell in enumerate(LENGTHS):
            trial=select(m,method=method,ell=ell,policy='window_only')
            assert len(trial)==N[EVAL]
            val0=[sum(col(trial,n,int))for n in ['added','removed']]
            holds.append(dict(ell=ell,method=method,n=len(trial),new=val0[0],rescued=val0[1]))
            xx=k+off(i,2,.34)
            e.bar(xx,val0[0],.29,color=cl)
            e.bar(xx,-val0[1],.29,color=WHITE,edgecolor=cl,lw=.95)
    for k,u,txt in zip('abc',[a,b,c],['Failed paths','Wrong answers','Required answers deferred']):
        groups(u);axes(u,None,txt);nice(u,5,integer=True)
        u.set_ylim(-.055*max(1,u.get_ylim()[1]),max(1.08,1.08*u.get_ylim()[1]));fix_ticks(u)
        if u.get_ylim()[1]<4.:u.set_yticks(np.arange(0,int(u.get_ylim()[1])+1))
        p.data(k,profile if k=='a'else[{z:v[z]for z in ('method','radius_s','wrong_requests'if k=='b'else'defer_failure')}for v in profile])
    for ax in (a,b,c,d):
        ticks=[0,.5,2,10,30,90,270]
        fit_ticks(ax,np.log10(np.array(ticks)+.1),[str(t)for t in ticks])
        ax.set_xlim(-1.1,np.log10(270.1)+.09);ax.set_xlabel('Window radius (s)')
    above(d,[key('S act.',BLUE,'o',ms=3.5),key('S peak',BLUE,'s',':',open=True,ms=3.4),key('F act.',RED,'^','--',open=True,ms=3.5),key('F peak',RED,'s','-.',open=True,ms=3.4)],columnspacing=.77,handlelength=1.4,handletextpad=.4)
    axes(d,None,'Paths settled (%)',yt=[0,25,50,75,100],yr=(-2,104));p.data('d',paths)
    ref(e,0,INK,ls='-');cats(e,['7.5','10','22.5','30'])
    axes(e,'Equivalent length (m)','Change in failed requests');nice(e,5,integer=True);fix_ticks(e)
    above(e,[swatch('Spectral',BLUE),swatch('Finite memory',RED)]+([swatch('Rescued',WHITE,INK)] if max(row0['rescued']for row0 in holds)>0 else []),columnspacing=.67,handlelength=1.37)
    p.data('e',holds)
    results=select(precalc('summary',p),view='context',U='all',H='all')
    for i,(method,name,cl,mk,sty)in enumerate(MODES):
        rr=[single(results,method=method,setting=key0)for key0 in ('at_old','window_only','frozen')]
        f.bar(np.arange(3)+off(i,2,.34),col(rr,'bad_paths'),.31,color=cl)
    cats(f,['Old time','Mirrored ends','Full']);axes(f,'Prediction setting','Failed paths');counts(f)
    above(f,[swatch('Spectral',BLUE),swatch('Finite memory',RED)])
    p.data('f',results);p.finish()
if __name__=='__main__':main({'32':ladder,'33':ranks,'34':windows})

