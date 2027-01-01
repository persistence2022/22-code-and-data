from fractions import Fraction as F
from itertools import product
from scipy.stats import binom,beta
from group import *

def density(row,proof):


    z=proof[row['scheme']+'.'+row['method']]
    n=int(row['n']);r=F(row['lower_fraction']);tau=F(row['conditional'])
    assert z['n']==n and F(z['left'])==r
    cuts=np.asarray(z['threshold'])
    if tau==1:
        assert r==-1
        return np.array([1.]),np.array([1.])
    d=float(r);x=np.linspace(abs(d),1,513)
    conditional=.5*(1+np.divide(d,x,out=np.zeros_like(x),where=x>0))
    counts=np.arange(n+1)[:,None]
    y=(binom.pmf(counts,n,x)*binom.sf(cuts[:,None]-1,counts,conditional)).sum(0)
    assert np.isfinite(y).all() and min(y)>=0 and max(y)<.025+1.e-11
    return x,y
def intervals():
    p=Work('S116',338)
    a,b,c,d=p.layout(pad=(45,22,11,33))
    for g,ax,bot,tag,tag2 in zip(proof_range(),(a,b),(c,d),'ab','cd'):
        r=p.csv(g+'/risk_limits')
        proof=p.obj(g+'/limit_proof')
        cert=p.csv(g+'/limit_check')
        assert len(cert)==8 and min(col(cert,'lower_check'))==min(col(cert,'upper_check'))==1
        h=[];probs=[]
        for j,(m,nm,cl,mk,s)in enumerate(MODES):
            z=as_sorted(select(r,method=m))
            assert len(z)==4 and min(col(z,'n'))==N[g]
            x=np.arange(4)+off(j,2,.34)
            old=100*col(z,'primary_component');ordered=100*col(z,'ordered_low')
            for ii,u,v in zip(x,old,ordered):
                solid(ax,[ii-.053,ii+.053],[u,v],cl,lw=.92)
            dots(ax,x-.053,old,cl,'s',True,size=4.13)
            dots(ax,x+.053,ordered,cl,mk,size=4.4)
            h.extend([sample(('S'if j==0 else'F')+' comp.',cl,'s',True,3.74),
                      sample(('S'if j==0 else'F')+' pair',cl,mk,False,3.85)])
            target=single(z,scheme='MR')
            q,y=density(target,proof)
            if len(q)>1:
                solid(bot,q,y*100,cl,s,lw=1.16)
                i=np.argmax(y)
                point(bot,q[i],y[i]*100,cl,mk,size=4.57,open=j==1)
            else:point(bot,1.,100.,cl,mk,size=4.2)
            probs.extend(dict(cohort=g,method=m,n=N[g],scheme='MR',discordance=u,
                   probability=v,ordered_lower=target['ordered_low'],conditional=target['conditional'])for u,v in zip(q,y))
        bg(ax,.58,1.42);ref(ax,0,INK,ls=':');inputs(ax)
        axes(ax,None,g+'   lower gap (points)')
        above(ax,h,columnspacing=.65,handlelength=1.03,handletextpad=.33)
        nice(ax,5);fix_ticks(ax)
        ref(bot,2.5,GREY,ls=':')
        axes(bot,'Discordance probability',g+'   tail event (%)',xr=(-.02,1.035),yr=(-.06,2.73))
        if max(col(probs,'probability'))>.03:bot.set_ylim(-2.,107.)
        standard(bot,xt=[0,.2,.4,.6,.8,1.])
        above(bot,[*method_handles(True),key('2.5%',GREY,None,':')],handlelength=1.49,columnspacing=.72,handletextpad=.39)
        p.data(tag,r);p.data(tag+'_certificate',cert)
        p.data(tag2,probs)
    p.finish()

CELLS=list(product([20,22],[4,5]))
def cellaxis(ax):
    cats(ax,['%d / %d'%v for v in CELLS])
    ax.set_xlabel('Wind speed (m/s) and wave height (m)')
def environments():
    p=Work('S117',473)
    a,b,c,d,e,f=p.layout(3,2,pad=(42,22,11,33))
    data=[]
    for j,g in enumerate(COHORTS):
        rows=select(p.csv(g+'/summary'),method='spectrum',view='decisions')
        z=[single(rows,U=str(u),H=str(h))for u,h in CELLS]
        actual=col(z,'paths',int);assert actual.sum()==N[g]and min(actual)>0
        pos=np.arange(4)+off(j,len(COHORTS),.235)
        cl,mk,sty=CODES[g]
        a.bar(pos,actual/float(N[g])*100,.221,color=cl)
        for k,(u,h)in enumerate(CELLS):
            data.append(dict(cohort=g,U=u,H=h,n=N[g],paths=int(actual[k]),share=actual[k]/N[g]))
    cellaxis(a);axes(a,None,'Share of paths (%)');fix_ticks(a)
    ref(a,25,INK,ls='--')
    above(a,[swatch(g,CODES[g][0])for g in COHORTS]+[key('25%',INK,None,'--')],columnspacing=.91,handlelength=1.42)
    p.data('a',data)
    rows=precalc('summary',p)
    dec=precalc('decisions',p)
    saved=[];cross=[]
    x=np.arange(4)
    for j,(m,nm,cl,mk,sty)in enumerate(MODES):
        sel=select(rows,method=m,view='decisions')
        h=[single(sel,U=str(uu),H=str(hh))for uu,hh in CELLS]
        cases=col(h,'paths',int);bad=col(h,'bad_paths',int)
        assert cases.sum()==N[EVAL] and np.array_equal(col(h,'requests'),4*cases)
        mandatory=col(h,'required')/col(h,'requests')
        if not j:
            b.bar(x,100*mandatory,.56,color=CODES[EVAL][0])
            old=mandatory.copy();p.data('b',h)
        else:assert np.array_equal(old,mandatory)
        xx=x+off(j,2,.29)
        for k,(u0,num,fails) in enumerate(zip(xx,cases,bad)):
            low=(float(beta.ppf(.025,fails,num+1-fails))if fails else 0.)
            hi=float(beta.ppf(.975,fails+1,num-fails)) if fails<num else 1.
            assert abs(float(h[k]['ci_lo'])-low)<1.e-10 and abs(float(h[k]['ci_hi'])-hi)<1.e-10
            solid(c,[u0,u0],[100*low,100*hi],cl,lw=.89)
            for v in (low,hi):solid(c,[u0-.051,u0+.051],[v*100,v*100],cl,lw=.94)
            point(c,u0,100*fails/num,cl,mk,4.36,open=j==1)
            for v,ax in [('false_low',d),('false_high',e),('miss_defer',f)]:
                count=int(h[k][v]);hits=[r for r in dec if r['method']==m and int(r['U'])==CELLS[k][0]and int(r['H'])==CELLS[k][1]]
                assert len(hits)==4*num and int(sum(col(hits,v)))==count
                deferred=int(len(hits)-sum(col(hits,'answered')))
                if v=='miss_defer':
                    assert deferred>=count
                    solid(ax,[u0,u0],[count,deferred],cl,lw=.87)
                    point(ax,u0-.037,deferred,cl,'s',size=4.17,open=True)
                    point(ax,u0+.037,count,cl,mk,size=4.25)
                else:point(ax,u0,count,cl,mk,size=4.54,open=j==1)
                cross.append(dict(method=m,U=CELLS[k][0],H=CELLS[k][1],paths=int(num),requests=len(hits),event=v,count=count,total_deferred=deferred))
        saved.extend(h)
    cellaxis(b);axes(b,None,'Compulsory requests (%)');fix_ticks(b)
    above(b,[swatch(EVAL+'   all four lengths',CODES[EVAL][0])])
    for ax,k,title,code in [(c,'c','Failed paths (%)',None),(d,'d','Incorrect low answers','false_low'),
                    (e,'e','Incorrect high answers','false_high'),(f,'f','Deferred requests','miss_defer')]:
        cellaxis(ax);axes(ax,None,title)
        if ax is f:
            above(ax,[sample('S all',BLUE,'s',True),sample('S miss',BLUE),sample('F all',RED,'s',True),sample('F miss',RED,'^')],handlelength=1.,handletextpad=.31,columnspacing=.72)
        else:above(ax,method_handles(False))
        hi=max(1.,ax.get_ylim()[1]*1.08)
        if ax is not c and hi<2.:hi=2.20
        ax.set_ylim(-hi*.05,hi)
        nice(ax,4,integer=ax is not c);fix_ticks(ax)
        if hi<3.:standard(ax,yt=[0,1,2])
        p.data(k,select(cross,event=code)if code else saved)
    p.finish()
if __name__=='__main__':main({'S116':intervals,'S117':environments})

