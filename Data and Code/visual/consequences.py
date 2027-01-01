from group import *
from fractions import Fraction
def price():
    p=Work('S111',345)
    a,b,c,d=p.layout(pad=(40,22,10,32))
    t=precalc('cost_curve',p);v=precalc('price',p);x=precalc('crossings',p)
    for j,scheme in enumerate(ORDER):
        z=by(select(t,level=scheme),'weight')
        u=by(select(v,level=scheme),'wrong')
        cl,mk,st=CLRS[j]
        xx=col(z,'weight');yy=col(z,'best_total')
        assert min(xx)==0. and max(xx)==1.
        predicted=col(u,'wrong')[:,None]+np.outer(col(u,'deferred_only'),xx)
        np.testing.assert_allclose(np.min(predicted,axis=0),yy,atol=1e-12)
        curve(a,col(u,'wrong'),col(u,'deferred_only'),cl,mk,None,open=j%2==0,size=4.18)
        curve(b,xx,yy,cl,mk,st,open=j%2==0,size=3.28,markevery=3)
    axes(a,'Paths with wrong answers','Paths with omissions only')
    nice(a,5,'x',True);nice(a,5,integer=True);fix_ticks(a,'x');fix_ticks(a)
    axes(b,'Relative cost of an omission','Lowest total path cost',xr=(-.02,1.025));nice(b);fix_ticks(b)
    for ax in (b,c):standard(ax,xt=[0,.2,.4,.6,.8,1.])
    for ax in (a,b):
        above(ax,[key(OLABS[j],cl,mk,st if ax is b else None,open=j%2==0,ms=3.3)for j,(cl,mk,st)in enumerate(CLRS)],
             handlelength=1.25,columnspacing=.71,handletextpad=.33,fontsize=8.2)
    p.data('a',v);p.data('b',t)

    for i,(m,nm,cl,mk,st)in enumerate(MODES):
        for j,sch in enumerate(('MR','MR_UH_sync')):
            z=by(select(t,level=sch),'weight')
            zz=col(z,'weight');yy=col(z,'best_total')-col(z,m)
            sty=st if j==0 else(':' if not i else '-.')
            curve(c,zz,yy,cl,mk if not j else 's',sty,open=bool(i or j),size=3.44,markevery=(j+2*i,4))
    ref(c,0,INK,ls=':');axes(c,'Relative cost of an omission','Cost difference',xr=(-.02,1.025))
    above(c,[key(w,q,k,sty,open=op,ms=3.31)for w,q,k,sty,op in [('S Both',BLUE,'o','-',False),('S Time',BLUE,'s',':',True),
         ('F Both',RED,'^','--',True),('F Time',RED,'s','-.',True)]],columnspacing=.64,handletextpad=.28,handlelength=1.18,fontsize=8.2)
    p.data('c',[q for q in t if q['level']in ('MR','MR_UH_sync')])
    for k0,g in enumerate(proof_range()):
        cc=p.csv(g+'/crossings')
        for j,(m,nm,cl,mk,st)in enumerate(MODES):
            z=as_sorted(select(cc,method=m))
            for h,r in enumerate(z):
                x0=h+off(2*k0+j,4,.17)
                if int(r['no_more_expensive']):
                    lo=float(Fraction(r['begin']));hi=float(Fraction(r['end']))
                    solid(d,[x0,x0],[lo,hi],cl,st,lw=1.1)
                    point(d,x0,lo,cl,mk,3.9,open=(k0==0))
                    solid(d,[x0-.057,x0+.057],[hi,hi],cl,lw=.78)
                else:point(d,x0,1.07,INK,'x',3.5)
    inputs(d);axes(d,None,'Admissible cost ratio',yt=[0,.25,.5,.75,1],yr=(-.03,1.11))
    above(d,[sample(g+' '+nm0,cl,mk,i==0,3.8)for i,g in enumerate(proof_range())for nm0,cl,mk in [('S',BLUE,'o'),('F',RED,'^')]],
          columnspacing=.9,handlelength=1.,handletextpad=.38)
    p.data('d',[s for g in proof_range()for s in p.csv(g+'/crossings')]);p.finish()
def joint():
    p=Work('S112',476)
    a,b,c,d,e,f=p.layout(3,2,pad=(41,22,12,32))
    determ=precalc('stability',p)
    cochange=precalc('joint_change',p)
    radii=precalc('exact_steps',p)
    color=[(BLUE,'o','-'),(RED,'^','--'),(PLUM,'s',':')]
    for panel,ax,goal,ylab in [('a',a,'tail','Radius for tail (MN m)'),('b',b,'gap','Radius for gap (MN m)')]:
        for i,key0 in enumerate(('spectrum','finite','common')):
            cl,mk,sty=color[i]
            for j,scheme in enumerate(ORDER):
                q=single(cochange,method=key0,case='boundary',endpoint=goal,scheme=scheme,contrast='spectrum' if i==2 else key0)
                xx=j+off(i,3,.206)
                if not int(q['possible']):continue
                y=float(q['distance_Nm'])/1.e6
                if i!=2:
                    v=single(determ,method=key0,scheme=scheme,additions='compatible',endpoint=goal)
                    assert v['first_Nm']==q['distance_Nm']
                point(ax,xx,y,cl,mk,4.47,open=i==1)
        inputs(ax);axes(ax,None,ylab)
        u=max([float(v['distance_Nm'])/1e6 for v in cochange if v['endpoint']==goal and v['case']=='boundary'and int(v['possible'])]+[.1])
        ax.set_ylim(-.052*u,u*1.08)
        nice(ax);fix_ticks(ax)
        above(ax,[*method_handles(False),sample('Common',PLUM,'s')],columnspacing=.67,handlelength=1.1)
        p.data(panel,select(cochange,case='boundary',endpoint=goal));p.data(panel+'_margins',select(determ,endpoint=goal))
    for tag,ax,goal in [('c',c,'tail'),('d',d,'gap')]:
        for i,case in enumerate(('boundary','three_MNm')):
            r=as_sorted(select(cochange,case=case,endpoint=goal,method='common',contrast='spectrum'))
            assert len(r)==4
            for j,q in enumerate(r):
                x=j+off(i,2,.237)
                if not int(q['possible']):point(ax,x,-1.,GREY,'x');continue
                point(ax,x,float(q['min_paths']),PLUM if not i else TEAL,'s'if not i else'D',4.58,open=i==1)
        inputs(ax);axes(ax,None,'Minimum changed paths')
        nice(ax,5,integer=True);ax.set_ylim(min(-1.5,ax.get_ylim()[0]),max(2.5,ax.get_ylim()[1]))
        fix_ticks(ax)
        above(ax,[sample('At boundary',PLUM,'s'),sample('At 3 MN m',TEAL,'D',True),sample('None',GREY,'x')],columnspacing=.62,handlelength=1.02)
        p.data(tag,select(cochange,endpoint=goal,method='common'))

    for tag,ax,m in [('e',e,'spectrum'),('f',f,'finite')]:
        sub=select(radii,method=m)
        for j,scheme in enumerate(ORDER):
            r=by(select(sub,scheme=scheme),'radius_Nm')
            if not r:continue
            xx=col(r,'radius_Nm')/1.e6;yy=col(r,'delta')
            cl,mk,st=CLRS[j]
            ax.step(xx,yy,where='post',color=cl,ls=st,lw=1.08)
            dots(ax,xx[-1:],yy[-1:],cl,mk,open=j%2==0,size=4.18)
        ref(ax,3.,GREY,True,':',lw=.63)
        axes(ax,'Extra excursion (MN m)','Gap vs '+('spectral'if m=='spectrum'else'finite')+' (paths)')
        ref(ax,0,GREY,ls=':');nice(ax,5,integer=True);fix_ticks(ax,'x');fix_ticks(ax)
        above(ax,[key(OLABS[j],cl,mk,st,open=j%2==0,ms=3.3)for j,(cl,mk,st)in enumerate(CLRS)],
             handlelength=1.25,columnspacing=.71,handletextpad=.33,fontsize=8.2)
        p.data(tag,sub)
    p.finish()
def alternatives():
    p=Work('S113',334)
    a,b,c,d=p.layout(pad=(43,22,10,33))
    v=precalc('orientation',p)
    order=['MR_sign','MR_UH_sign','MR_UH_sync_Rsign','MR_UH_sync_both']
    alt=[single(v,scheme=s,method='spectrum')for s in order]
    q=precalc('ladder',p)
    comp=[single(q,scheme=r['baseline'],method='spectrum')for r in alt]
    for j,(txt,cl,mk)in enumerate([('Increasing',GREY,'D'),('Flexible',PLUM,'o')]):
        xs=np.arange(4)+off(j,2,.22)
        if j==0:
            yy=col(comp,'g_min')
            rr=col(alt,'baseline_comparable')/col(alt,'denominator')
        else:
            yy=col(alt,'smallest')
            rr=col(alt,'few_ordered_pairs')/col(alt,'denominator')
        dots(a,xs,rr*100,cl,mk,open=j==0,size=4.33)
        dots(b,xs,yy,cl,mk,open=j==0,size=4.33)
    for ax,letter,ylab in [(a,'a','Comparable pairs (%)'),(b,'b','Minimum failures')]:
        cats(ax,['Both','Cell','Time R','Time RT'])
        axes(ax,'Allowed order',ylab)
        ax.set_ylim(bottom=-.05*ax.get_ylim()[1]);nice(ax,integer=True);fix_ticks(ax)
        above(ax,[sample('Increasing',GREY,'D',True),sample('Flexible',PLUM)])
        p.data(letter,v);p.data(letter+'_base',q)
    z=select(p.csv('bench/reflection_summary'),cohort=EVAL)
    for i,(m,nm,cl,mk,st)in enumerate(MODES):
        r=[single(z,method=m,variant=u)for u in ('original','reflection','negative')]
        u=np.arange(3)+off(i,2,.327)
        c.bar(u,col(r,'mean_error'),.296,color=cl)
        d.bar(u,col(r,'lost'),.296,color=cl,edgecolor=cl,lw=.7)
        d.bar(u,-col(r,'gained'),.296,color=WHITE,edgecolor=cl,lw=.85)
    for tag,ax,label0 in [('c',c,'Mean worst error (MN m)'),('d',d,'Lost or recovered paths')]:
        cats(ax,['Original','Reflected','Negated'])
        axes(ax,'Increment',label0);ref(ax,0,GREY,ls='-')
        nice(ax,5,integer=ax is d);fix_ticks(ax)
        above(ax,[swatch('Spectral',BLUE),swatch('Finite',RED)]+([swatch('Recovered',WHITE,INK)] if ax is d else[]))
        p.data(tag,z)
    p.finish()
if __name__=='__main__':main({'S111':price,'S112':joint,'S113':alternatives})
