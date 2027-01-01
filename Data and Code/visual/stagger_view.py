from group import *

U=['00_20','10_30']
S=['00_10','10_20','20_30','00_30']
M=['00_%02d'%i for i in range(1,40)]
R=[('covariance','Covariance',PLUM,'o','-'),('linear','Linear',TEAL,'s','--')]
def load(p,k='scores',g=EVAL):
    return p.csv('staggered/'+g+'_'+k)
def shift(ax):
    for x in [.5,1.,1.5]:
        ref(ax,x,INK if x==1 else GREY,True,'--' if x==1 else ':',.74)
    axes(ax,'Second reading in a 2 s cycle (s)','',xt=[0,.5,1.,1.5,2.],xr=(.0,2.))
    nice(ax,5)
    fix_ticks(ax)
def overview():
    p=Work(47,482)
    a,b,c,d,e,f=p.layout(3,2,pad=(43,22,11,31))
    info=[]
    for j,g in enumerate(COHORTS):
        inp=load(p,'exposure',g)
        assert len(inp)==N[g] and all(int(r['used'])==7800 and int(r['remainder'])==201 for r in inp)
        assert np.max(abs(sum(col(inp,k+'_share')for k in ('two','added','unresolved'))-1.))<1.e-10
        cc,mm,ss=CODES[g]
        for i,k in enumerate(['two','added','unresolved']):
            vals=col(inp,k+'_share')*100
            assert min(vals)>0.
            x=i+off(j,len(COHORTS),.17)
            u=np.percentile(vals,[5,50,95])
            solid(a,[x,x],u[::2],cc,ss)
            point(a,x,u[1],cc,mm,4.07,open=g!='Z')
            for y in u[::2]:solid(a,[x-.04,x+.04],[y,y],cc,lw=.95)
        info+=inp
    cats(a,['First two','Added tone','Other bins'])
    logy(a,[.01,.1,1,10,100])
    a.set_ylim(min(.006,a.get_ylim()[0]),160.)
    axes(a,'Frequency components','Residual power (%)')
    cohort_lines(a)
    p.data('a',info)
    cost=load(p,'cost');tab=load(p)
    x=np.arange(1,40)*.05
    for i,(mode,label0,colr,marker,style)in enumerate(R):
        selected=[single(cost,recovery=mode,mask=j)for j in M]
        rms=col(selected,'RMSE_mean')
        curve(b,x,100*(rms/rms[19]-1),colr,marker,style,i==1,lw=.97,size=3.18)
        for j,(method,label1,co,m,s)in enumerate(MODES):
            data=[single(tab,recovery=mode,method=method,mask=v)for v in M]
            n=col(data,'bad_paths')
            assert (n==n[19]+col(data,'lost')-col(data,'gained')).all()
            assert (n==col(data,'wrong_paths')+col(data,'defer_only_paths')).all()
            for ax,y in zip(([c,e],[d,f])[i],[col(data,'MAE'),n]):
                curve(ax,x,y,co,m,s,j==1,lw=.94,size=3.25)
        for ax,z,key0 in [([c,d][i],' mean error (MN m)','cd'[i]),([e,f][i],' failed paths','ef'[i])]:
            shift(ax);ax.set_ylabel(label0+z)
            if ax in [e,f]:
                low,hi=ax.get_ylim()
                ax.set_ylim(min(0.,low),hi+.03*(hi-low))
                nice(ax,5,integer=True)
                fix_ticks(ax)
            groups(ax)
            p.data(key0,[t for t in tab if t['recovery']==mode and t['mask'] in M])
    shift(b)
    ref(b,0,GREY,ls='-',lw=.72)
    b.set_ylabel('Change in reaction RMSE (%)')
    above(b,[key(label0,colr,marker,style,open=i==1)for i,(_,label0,colr,marker,style)in enumerate(R)])
    p.data('b',[t for t in cost if t['mask']in M])
    p.finish()

def origins():
    p=Work('S128',483)
    a,b,c,d,e,f=p.layout(3,2,pad=(42,22,10,32))
    tab=load(p)
    for i,(mode,lab,*_)in enumerate(R):
        ax,ay,az=([a,c,e],[b,d,f])[i]
        masks=['full']+U+S
        subset=[t for t in tab if t['recovery']==mode and t['mask']in masks]
        for j,(method,lbl,co,m,s)in enumerate(MODES):
            rows=[single(subset,method=method,mask=v)for v in masks]
            x=np.arange(7)+off(j,2,.305)

            ax.bar(x,col(rows,'p95'),width=.29,fc=WHITE if j else co,ec=co,lw=1.0)
            above0=col(rows,'wrong_paths')
            ay.bar(x,above0,width=.29,color=co,ec=co,lw=.7)
            ay.bar(x,col(rows,'defer_only_paths'),bottom=above0,width=.29,color=WHITE,ec=co,lw=.88)
            az.bar(x,-col(rows,'gained'),.29,color=WHITE,ec=co,lw=.96)
            az.bar(x,col(rows,'lost'),.29,color=co,ec=co,lw=.80)
        for n,q in enumerate([ax,ay,az]):
            cats(q,['Full','U0','U1','S0','S1','S2','S3'])
            band(q,.5,2.5,LIGHT,True)
            ref(q,2.5,GREY,True,':',.77)
            axes(q,lab+' reconstruction',('95th percentile (MN m)','Failed paths','Change in failed paths')[n])
            nice(q,5,'y',n>0)
            if n<2:q.set_ylim(0.,max(q.get_ylim()[1],1.)*1.025)
            else:
                ref(q,0,INK,ls='-',lw=.77)
                lo,hi=q.get_ylim()
                q.set_ylim(min(-.6,lo),max(.6,hi))
            fix_ticks(q)
            p.data('abcdef'[n*2+i],subset)
            handles=[swatch('Spectral',BLUE),swatch('Finite',RED if n>0 else WHITE,RED)]
            if n==2 or (n==1 and any(int(t['defer_only_paths'])for t in subset)):
                handles.append(swatch('Defer only' if n==1 else 'Recovered',WHITE,INK))
            above(q,handles,columnspacing=.70,handlelength=1.30,handletextpad=.43)
    p.finish()

def within(r,g,mode,method):

    t=select(r,recovery=mode,method=method)
    d={(a['mask'],a['tag']):a for a in t}
    assert len(t)==len(d)==43*N[g]
    names=sorted(set(a['tag']for a in t))
    def vals(kites,k):
        return np.array([[float(d[m,z][k])for m in kites]for z in names])
    A,B=vals(U,'failed'),vals(S,'failed')
    C,D=vals(U,'mean_error'),vals(S,'mean_error')
    assert A.shape==(N[g],2) and B.shape==(N[g],4)

    diff=B.mean(0)[:,None]-A.mean(0)
    assert diff.shape==(4,2)
    data=[]
    for i,z in enumerate(names):
        x,y=A[i],B[i]
        flag='unchanged'
        if y.max()<x.min():flag='fewer'
        elif y.min()>x.max():flag='more'
        elif x.min()!=x.max() or y.min()!=y.max():flag='sensitive'
        else:assert x.min()==y.max()
        data.append(dict(cohort=g,recovery=mode,method=method,tag=z,
            mean_error_difference=D[i].mean()-C[i].mean(),U0=int(x[0]),U1=int(x[1]),
            S0=int(y[0]),S1=int(y[1]),S2=int(y[2]),S3=int(y[3]),status=flag,
            **{f'error_{m}':v for m,v in zip(['U0','U1','S0','S1','S2','S3'],[*C[i],*D[i]])}))
    return data,diff*100

def paired_shifts():
    p=Work('S129',481)
    a,b,c,d,e,f=p.layout(3,2,pad=(43,22,10,32))
    raw={g:load(p,'paths',g)for g in COHORTS}
    agg={g:load(p,'scores',g)for g in COHORTS}
    for i,(mode,lab,*_)in enumerate(R):
        ax,ay,az=([a,c,e],[b,d,f])[i]
        allrows=[]
        for h,g in enumerate(COHORTS):
            for j,(method,t,co,m,s) in enumerate(MODES):
                data,diff=within(raw[g],g,mode,method)
                allrows+=data
                U0=single(agg[g],mask=U[0],method=method,recovery=mode)
                S0=single(agg[g],mask=S[0],method=method,recovery=mode)
                assert abs(diff[0,0]-100*(int(S0['bad_paths'])-int(U0['bad_paths']))/N[g])<1.e-10
                x=h+off(j,2,.33)
                lo,u,median,v,hi=np.percentile(col(data,'mean_error_difference'),[5,25,50,75,95])
                solid(ax,[x,x],[lo,hi],co,s,lw=1.0)
                ax.bar(x,v-u,width=.19,fc=hue(co,.20),ec=co,bottom=u,lw=.95,zorder=2)
                point(ax,x,median,co,m,4.3,open=j==1,zorder=3)
                for q,zs in [(ax,[lo,hi]),(ay,[diff.min(),diff.max()])]:
                    for z in zs:solid(q,[x-.065,x+.065],[z,z],co,lw=.91)
                solid(ay,[x,x],[diff.min(),diff.max()],co,s,lw=1.17)
                point(ay,x,diff[0,0],co,m,5.,open=j==1,zorder=4)
                heights=np.array([sum(z['status']==key for z in data)for key in ('fewer','more','sensitive','unchanged')])
                assert heights.sum()==N[g]
                frac=100*heights/N[g]
                az.bar(x,frac[2],.30,color=hue(co,.21),ec=co,lw=.94)
                if heights[0]:az.bar(x,frac[0],.30,bottom=frac[2],color=co,ec=co,lw=.86)
                if heights[1]:az.bar(x,frac[1],.30,bottom=frac[2]+frac[0],color=WHITE,ec=co,lw=.86)
                az.annotate(str(int(sum(heights[:3]))),(x,float(sum(frac[:3]))),xytext=(0,3.25),
                            textcoords='offset points',va='bottom',ha='center',fontsize=8.2,color=co,fontweight='bold')
                assert -frac[0]-frac[2]-1.e-9<=diff.min()<=diff.max()<=frac[1]+frac[2]+1.e-9
        for n,q in enumerate([ax,ay,az]):
            p.data('abcdef'[2*n+i],allrows)
            ref(q,0,INK,ls='-' if n==2 else ':',lw=.85)
            cats(q,[g+'   '+str(N[g])for g in COHORTS])
            axes(q,lab+' reconstruction',('Mean error shift (MN m)','Failure shift (pp)','Affected paths (%)')[n])
            nice(q,5)
            lo,hi=q.get_ylim()
            if n==2:q.set_ylim(0.,max(1.,hi*1.113))
            fix_ticks(q)
            if n==2:
                handles=[swatch('Spectral',hue(BLUE,.21),BLUE),swatch('Finite',hue(RED,.21),RED)]
                if any(r['status']=='fewer'for r in allrows):handles.append(swatch('Always fewer',RED))
                if any(r['status']=='more'for r in allrows):handles.append(swatch('Always more',WHITE,INK))
                above(q,handles,handlelength=1.26,columnspacing=.85)
            else:above(q,method_handles(False))
    p.finish()
if __name__=='__main__':main({'47':overview,'S128':origins,'S129':paired_shifts})

