from group import *
import math
from fractions import Fraction
STUDIES=('J','Z')
INPUTS_MATCH=[('N','N1'),('O','N1'),('N','O1'),('O','O1'),('N','N3'),('N','N3O1')]
TERMS=('zero','original','section','reaction','separate','matched')
RULE_LABELS=['Zero','Fixed','Sect.','React.','Add','Joint']
def inline(ax,items,**kw):
    opts=dict(handlelength=1.4,columnspacing=.82,handletextpad=.36,fontsize=8.1)
    opts.update(kw);above(ax,items,**opts)
def cohorts(ax):
    inline(ax,[key(g+'   '+str(N[g])+' paths',*CODES[g],open=g!='Z')for g in STUDIES])
def sety(axes_list,vals,spacing=.5,unit0=1.):
    mx=max(vals);lo=min(0,min(vals))
    ceil=spacing*math.ceil(mx/spacing)
    if ceil==mx:ceil+=spacing/2
    for ax in axes_list:
        ax.set_ylim(min(-unit0,lo-.045*ceil),ceil+.14*spacing)
        nice(ax,5,integer=unit0>=1)
        fix_ticks(ax)
def plate(p,pad=(42,23,10,32)):
    n=len(STUDIES)
    return np.array(p.layout(3,n,pad=pad),dtype=object).reshape(3,n)
def letters(x):return 'abcdef'[x::len(STUDIES)][:3]
def dotline(ax,x,y,cl,m,line,open=False,sz=4.15):
    return curve(ax,x,y,cl,m,line,open,lw=1.08,size=sz,mew=.85)
def common_keys(ax,group,**kwargs):
    inline(ax,method_handles(),**kwargs)
    ax.set_xlabel(group+'    Archive / target')
def shape_score(r):return Fraction(r['minimum_fraction'])
def exactworst(r):return Fraction(r['worst_fraction'])
def bounds(x):return np.percentile(x,[5,50,95])
def shifts():
    p=Work('S130',509. if len(STUDIES)==2 else 339.)
    a,b,*axs=p.layout(1+len(STUDIES),2,pad=(41,22.5,9,33))

    cases=[];brief=[];periods=[];classes={-2:'Must L',-1:'May L',0:'Defer',1:'May H',2:'Must H'}
    for group in STUDIES:
        raw=p.csv('rotor/'+group+'/shifts')
        assert len(raw)==5*N[group]
        cases.append([v for v in raw if float(v['ell'])>0])
        for j,e in enumerate([0.,*LENGTHS]):
            r=select(raw,ell=e);assert len(r)==N[group]
            lo,med,hi=bounds(col(r,'change'))
            brief.append(dict(group=group,ell=e,paths=N[group],q05=lo,median=med,q95=hi,lowest=min(col(r,'change')),
                             highest=max(col(r,'change')),decreases=sum(col(r,'change')<0)))
        for t in cases[-1]:
            periods.append({k:t[k]for k in ('group','tag','ell','N_time','O_time','separation')})
    ref(a,0.,BORDER,ls=':',lw=.88)
    for j,g in enumerate(STUDIES):
        cc,m,ls=CODES[g]
        r=select(brief,group=g);x=np.arange(5)+off(j,len(STUDIES),.22)
        low,med,high=(col(r,k)for k in ['q05','median','q95'])
        for xx,y0,y1 in zip(x,low,high):
            solid(a,[xx,xx],[y0,y1],cc,ls,lw=1.05)
            for v in [y0,y1]:solid(a,[xx-.047,xx+.047],[v,v],cc,lw=.9)
        dots(a,x,med,cc,m,j==0,4.6,mew=.93)
        s=col(select(periods,group=g),'separation');radii=np.unique(s)
        alive=np.asarray([100*(s>v).mean()for v in radii])
        b.step(np.log10(1+radii/.05),alive,where='post',color=cc,ls=ls,lw=1.15)
        at=np.unique(np.linspace(0,len(radii)-1,9,dtype=int))
        dots(b,np.log10(1+radii[at]/.05),alive[at],cc,m,j==0,3.43)
    cohorts(a);cohorts(b)
    xlabels(a,['Fixed','7.5','10','22.5','30'])
    axes(a,'Equivalent length (m)','Peak shift (MN m)',xr=(-.42,4.42))
    nice(a,5);fix_ticks(a)
    ticks=np.array([0,.05,.2,1,5,30,180])
    fit_ticks(b,np.log10(1+ticks/.05),['%g'%v for v in ticks])
    axes(b,'Time separation (s)','Requests beyond (%)',xr=(-.095,np.log10(1+270/.05)+.055))
    nice(b,5);fix_ticks(b)
    p.data('a',brief);p.data('b',periods)
    vals=[float(t[k])for r in cases for t in r for k in ('at_old','at_new')]
    least=math.floor(min(vals));most=math.ceil(max(vals))
    states=sorted({int(t[k])for r in cases for t in r for k in ('N_state','O_state')})
    assert set([-2,-1,1,2]).issubset(states)
    for j,(g,r)in enumerate(zip(STUDIES,cases)):
        ax=axs[j];m=axs[j+len(STUDIES)];tag='cdef'[j];t2='cdef'[j+len(STUDIES)]
        x=col(r,'at_old');y=col(r,'at_new');d=col(r,'change')
        assert (x<=d+1.e-10).all()and(d<=y+1.e-10).all()
        pos=(x<0)&(d>0);neg=(y>0)&(d<0);flip=pos|neg
        assert np.array_equal(col(r,'sign_reversal',int),pos)and np.array_equal(col(r,'opposite',int),neg)
        ax.add_patch(Rectangle((least,0),-least,most,edgecolor='none',facecolor=FAINT,lw=0,zorder=0))
        ref(ax,0.,GREY,ls=':',lw=.70);ref(ax,0.,GREY,True,':',.70)
        abline(ax,[least,most],[least,most])
        dots(ax,x[~flip],y[~flip],hue(GREY,.76),'o',True,2.96,mew=.64)
        dots(ax,x[pos],y[pos],TEAL,'^',False,4.38)
        dots(ax,x[neg],y[neg],PLUM,'v',True,4.24,mew=.95)
        inline(ax,[sample('Other',GREY,'o',True),sample('Rise  '+str(sum(pos)),TEAL,'^'),sample('Fall  '+str(sum(neg)),PLUM,'v',True)])
        note(ax,.968,.121,g+'   '+str(len(r))+' requests',INK,8.28,'right',b=True)
        ax.set_xlim(least-.28,most+.28);ax.set_ylim(least-.28,most+.28)
        nice(ax,5);nice(ax,5,'x');fix_ticks(ax);fix_ticks(ax,'x')
        axes(ax,'Shift at N peak (MN m)','Shift at O peak (MN m)')
        p.data(tag,r)
        matrix=[];n=len(states)
        for u,l in enumerate(states):
            for v,h in enumerate(states):
                rr=select(r,N_state=l,O_state=h)
                count=len(rr);change=int(l!=h);rev=int(l*h<0)
                clr=PALE if not change else FAWN if rev else MINT
                if not count:clr=LIGHT
                m.add_patch(Rectangle((v-.486,u-.478),.972,.956,facecolor=clr,edgecolor='none',zorder=2))
                label(m,v,u,str(count),INK if count else GREY,9.36 if count else 8.0,'center',b=count>0)
                matrix.append(dict(group=g,from_N=l,to_O=h,requests=count,crossing=rev,change=change,
                        tags=' '.join(t['tag']+'@'+t['ell']for t in rr)))
        assert sum(r0['requests']for r0 in matrix)==len(r)
        xlabels(m,[classes[z]for z in states]);m.set_yticks(range(n),[classes[z]for z in states]);m.grid(False)
        m.set_xlim(-.5,n-.5);m.set_ylim(n-.5,-.5)
        m.set_xlabel('Allowed action in O');m.set_ylabel('Allowed action in N',labelpad=1.8)
        z=m.get_position();m.set_position([z.x0+6./W,z.y0,z.width-6./W,z.height])
        for sp in m.spines.values():sp.set_visible(False)
        m.tick_params(length=0,pad=3)
        inline(m,[swatch(g+'   Same',PALE,BLUE),swatch('Obligation',MINT,TEAL),swatch('Crossing',FAWN,RED)],handlelength=.94)
        p.data(t2,matrix)
    p.finish()
def state(row):
    return row['old']+'/'+row['target'].replace('N3O1','Mix')
def matched_counts(work,ax,group,slot):

    raw = work.csv('rotor/'+group+'/decomposition')
    single_rows = []
    for name,txt,cc,m,s in MODES:
        part=select(raw,method=name)
        assert len(set(r['tag'] for r in part))==len(part)==N[group]
        for r in part:
            u,v,w,z=(int(r[k])for k in ('NN','NO','ON','OO'))
            assert u+z-v-w==int(r['interaction'])
            single_rows.append(dict(**r,matched=u+z,crossed=v+w))
    grid=[]
    for a in range(3):
        for b in range(3):
            matches=select(single_rows,matched=a,crossed=b)
            vals=[len(select(matches,method=name))for name,*other in MODES]
            count=vals[0]+vals[1]
            face=LIGHT if not count else MINT if a<b else FAWN if a>b else PALE
            ax.add_patch(Rectangle((b-.49,a-.474),.98,.948,facecolor=face,edgecolor='none',zorder=2))
            label(ax,b,a,'%d / %d'%tuple(vals),INK if count else GREY,9.10 if count else 8.05,'center',b=count>0)
            grid.append(dict(group=group,matched=a,crossed=b,interaction=a-b,
                spectrum_paths=vals[0],finite_paths=vals[1],spectrum_ids=' '.join(
                t['tag']for t in matches if t['method']=='spectrum'),finite_ids=' '.join(
                t['tag']for t in matches if t['method']=='finite')))
    assert sum(t['spectrum_paths']for t in grid)==sum(t['finite_paths']for t in grid)==N[group]
    ax.set_xticks([0,1,2]);ax.set_yticks([0,1,2]);ax.grid(False)
    ax.set_xlim(-.5,2.5);ax.set_ylim(2.5,-.5)
    ax.set_xlabel(group+'    Crossed failures');ax.set_ylabel('Matched failures')
    for sp in ax.spines.values():sp.set_visible(False)
    ax.tick_params(length=0,pad=3)
    inline(ax,[swatch('Fewer',MINT,TEAL),swatch('Same',PALE,BLUE),swatch('More',FAWN,RED)],
           columnspacing=.84,handlelength=1.13)
    work.data(slot,grid)
    work.data(slot+'_paths',single_rows)

def whole():
    p=Work('S131',539.)
    chart=np.array(p.layout(4,2,pad=(40,21,8,32)),dtype=object).reshape(4,2)
    top=[];effect=[]
    for j,g in enumerate(STUDIES):
        a,b,c,xy=chart[:,j]
        f1,f2,f3=letters(j)
        scores=p.csv('rotor/'+g+'/summary')
        classes=p.csv('rotor/'+g+'/classes')
        transitions=p.csv('rotor/'+g+'/transitions')
        rows=[];floors=[];route=[];labels=[]
        for arm,target in INPUTS_MATCH:
            for q,(method,_,cc,m,s) in enumerate(MODES):
                r=single(scores,method=method,old=arm,target=target)
                assert int(r['paths'])==N[g]
                rows.append(dict(**r,order=len(labels)))
                top.append(int(r['bad_paths']))
            labels.append(state(r))
            for scheme in ORDER:
                r=single(classes,scheme=scheme,old=arm,target=target)
                floors.append(dict(**r,order=len(labels)-1))
        X=np.arange(len(labels))
        for z in (a,):
            for k in [0,3]:band(z,k-.40,k+.40,LIGHT,True)
            ref(z,3.5,BORDER,True,':',.72)
            cats(z,labels)
        for i,(name,txt,cc,m,s)in enumerate(MODES):
            r=select(rows,method=name)
            assert list(col(r,'order',int))==list(X)
            dotline(a,X+off(i,2,.12),col(r,'bad_paths'),cc,m,s,i>0)
        common_keys(a,g);a.set_ylabel('Failed paths')
        cats(c,labels)
        for i,scheme in enumerate(ORDER):
            r=select(floors,scheme=scheme)
            r0=int(single(r,order=0)['min_paths'])
            for t in r:
                q=int(t['order']);value=int(t['min_paths'])
                tint=PALE if value==r0 else MINT if value<r0 else FAWN
                c.add_patch(Rectangle((q-.482,i-.47),.964,.94,facecolor=tint,edgecolor='none',zorder=2))
                label(c,q,i,str(value),INK,9.10,'center',b=True)
        c.set_yticks(range(4),OLABS)
        c.set_xlim(-.5,len(X)-.5);c.set_ylim(3.5,-.5);c.grid(False)
        for sp in c.spines.values():sp.set_visible(False)
        c.tick_params(length=0,pad=3)
        c.set_xlabel(g+'    Archive / target')
        inline(c,[swatch('Fewer',MINT,TEAL),swatch('Same',PALE,BLUE),swatch('More',FAWN,RED)],
               columnspacing=.84,handlelength=1.13)
        for q,(left,right)in enumerate([(('N','N1'),t)for t in INPUTS_MATCH[1:5]]+[(('N','N3'),('N','N3O1'))]):
            for name,txt,cc,m,ls in MODES:
                row=single(transitions,unit='paths',method=name,old1=left[0],target1=left[1],old2=right[0],target2=right[1])
                up=int(row['added']);down=int(row['rescued'])
                assert up-down==int(row['net'])
                route.append(dict(**row,pos=q))
                effect.extend([up,-down])
        ref(b,0,INK,ls=':',lw=.9);band(b,3.53,4.46,LIGHT,True)
        for i,(name,txt,cc,m,s)in enumerate(MODES):
            r=select(route,method=name);x=col(r,'pos')+off(i,2,.26)
            for t,up,down in zip(x,col(r,'added'),col(r,'rescued')):
                if up:solid(b,[t,t],[0,up],cc,lw=1.46)
                if down:solid(b,[t,t],[0,-down],cc,lw=1.46)
                if up+down==0:point(b,t,0,cc,m,3.9,i>0)
                if up:point(b,t,up,cc,m,4.08,i>0)
                if down:point(b,t,-down,cc,m,4.08,i>0)
        cats(b,labels[1:])
        b.set_xlabel(g+'    Destination');b.set_ylabel('Lost (+) / restored (−)')
        inline(b,method_handles(False))
        p.data(f1,rows);p.data(f2,route);p.data(f3,floors)
        matched_counts(p,xy,g,'gh'[j])
    for k,z in enumerate(chart[:2]):
        values=[top,effect][k]
        low=min(0,min(values));hi=max(0,max(values))
        if k==1:low=min(-1,low);hi=max(1,hi)
        pad=max(.47,.08*(hi-low))
        for ax in z:
            ax.set_ylim(low-pad,hi+pad)
            nice(ax,5,integer=True);fix_ticks(ax)
    p.finish()

SHAPE=('constant','anchored','affine','monotone')
SHAPE_LABELS=['Constant','Anchored','Affine','Monotone']
def prediction():
    p=Work('S136',519.)
    chart=plate(p,pad=(41,23,9,34))
    top=[];end=[];je=[];both=[]
    for j,g in enumerate(STUDIES):
        a,b,c=chart[:,j];f1,f2,f3=letters(j)
        paths=p.csv('transmission/'+g+'/paths')
        stats=p.csv('transmission/'+g+'/comparisons')
        labels=[];points=[];hits=[];pairs=[]
        for i,(rule,txt,cc,m,ls)in enumerate(MODES):
            sel=select(paths,method=rule)
            get=lambda k:sorted(select(sel,rule=k),key=lambda r:r['tag'])
            for q,t in enumerate(TERMS):
                r=get(t);assert len(r)==N[g]
                lo,v,hi=bounds(col(r,'worst'))
                points.append(dict(method=rule,group=g,rule=t,paths=len(r),q05=lo,median=v,q95=hi,maximum=max(col(r,'worst'))))
                top.append(hi)
                x=q+off(i,2,.26)
                solid(a,[x,x],[lo,hi],cc,ls,lw=1.1)
                for y in [lo,hi]:solid(a,[x-.052,x+.052],[y,y],cc,lw=.9)
                point(a,x,v,cc,m,4.3,i==1)
            sep=get('separate');mat=get('matched')
            for left,right in zip(sep,mat):
                assert left['tag']==right['tag']
                xv=exactworst(left);yv=exactworst(right)
                both.append((float(xv),float(yv)))
                pairs.append(dict(group=g,method=rule,tag=left['tag'],separate=float(xv),matched=float(yv),
                         effect=int(xv>yv)-int(xv<yv),separate_fraction=str(xv),matched_fraction=str(yv)))
            rr=select(pairs,method=rule)
            dots(b,col(rr,'separate'),col(rr,'matched'),cc,m,True if i else False,3.58,mew=.8)
            for q,fam in enumerate(SHAPE):
                row=single(stats,method=rule,rule='matched',family=fam);assert int(row['paths'])==N[g]
                n=int(row['smaller'])
                assert n==sum(int(r[fam])<0 for r in mat)
                assert n+int(row['same'])+int(row['larger'])==len(mat)
                hits.append(dict(**row,share=100*n/len(mat)))
                end.append(n)
                x=q+off(i,2,.35)
                c.bar(x,n,.302,color=cc if i==0 else FAWN,edgecolor=cc,linewidth=.88,zorder=3)
                labels.append((c,x,n,cc))
        je+=labels
        for ax in (a,b):inline(ax,method_handles(False))
        inline(c,[swatch('Spectral',BLUE,BLUE),swatch('Finite memory',FAWN,RED)])
        cats(a,RULE_LABELS);a.set_xlabel(g+'    Peak shift rule')
        a.set_ylabel('Worst shift error (MN m)')
        cats(c,SHAPE_LABELS);c.set_xlabel(g+'    Class fitted to targets')
        c.set_ylabel('Paths below minimum')
        b.set_xlabel(g+'    Separate error (MN m)');b.set_ylabel('Joint error (MN m)')
        p.data(f1,points);p.data(f2,pairs);p.data(f3,hits)
        p.data(f1+'_path_errors',paths)
    sety(chart[0],top,1.,.12)
    u=max(x for x,y in both);v=max(y for x,y in both)
    gap=max(1,max(end))*.044
    for ax in chart[1]:
        ax.set_xlim(-u*.03,u*1.055);ax.set_ylim(-v*.045,v*1.08)
        abline(ax,[0,v*1.08],[0,v*1.08])
        for k in ['x','y']:nice(ax,5,k);fix_ticks(ax,k)
    for ax in chart[2]:
        ax.set_ylim(0,max(end)+gap*3)
        nice(ax,5,integer=True);fix_ticks(ax)
    for ax,x,n,cc in je:label(ax,x,n+gap*.99,str(n),cc,8.,'center')
    p.finish()

def guide(ax,labels,group,cap,ordn,pad=.9):
    ref(ax,0,INK,ls=':',lw=.86)
    cats(ax,labels);ax.set_xlabel(group+'    '+cap);ax.set_ylabel(ordn)
    inline(ax,method_handles(False),columnspacing=pad)
def legs(ax,x,y,cc,m,hollow,draw_zero=False):
    if y or draw_zero:
        if y:solid(ax,[x,x],[0,y],cc,lw=1.25)
        point(ax,x,y,cc,m,4.14,hollow,mew=.92)
def increments():
    p=Work('S137',520.)
    chart=plate(p,pad=(41,23,9,35))
    ym=[[],[0],[0]]
    for j,g in enumerate(STUDIES):
        a,b,c=chart[:,j];f1,f2,f3=letters(j)
        summary=p.csv('common_time/'+g+'/summary')
        effects=p.csv('common_time/'+g+'/changes')
        share=p.csv('common_time/'+g+'/classes')
        details=select(p.csv('transmission/'+g+'/interaction'),ell='all')
        diagnostic=[];pairs=[];actions=[]
        for i,(method,txt,cc,m,ls)in enumerate(MODES):
            case=single(details,method=method)
            freq=[int(single(share,method=method,matched_sync=str(q),mixed_sync=str(r))['requests'])
                for q,r in [(1,1),(1,0),(0,1),(0,0)]]
            total=sum(freq);assert total==4*N[g]and freq[0]==int(case['common'])
            for q,(f,n)in enumerate(zip(['both','NN+OO only','NO+ON only','neither','point bound','excludes zero'],
                    freq+[int(case[k])for k in ['point','excludes_zero']])):
                diagnostic.append(dict(group=g,method=method,feature=f,count=n,total=total,percent=100.*n/total))
                ym[0].append(100.*n/total)
                legs(a,q+off(i,2,.28),100.*n/total,cc,m,i>0,True)
            for q,t in enumerate(TERMS[:-1]):
                r=single(effects,method=method,rule=t)
                up=int(r['shift_improves_peak_worsens']);down=int(r['shift_worsens_peak_improves'])
                assert up+down<=total
                pairs.append(dict(**r,opposed=up+down))
                x=q+off(i,2,.28)
                legs(b,x,up,cc,m,i>0,not down);legs(b,x,-down,cc,m,i>0)
                ym[1].extend([up,-down])
                r=single(summary,method=method,rule=t,target='O1')
                up=int(r['new_bad_paths']);down=int(r['rescued_paths'])
                assert up-down==int(r['matched_paths'])-int(r['bad_paths'])
                actions.append(r)
                legs(c,x,up,cc,m,i>0,not down);legs(c,x,-down,cc,m,i>0)
                ym[2].extend([up,-down])
        inline(a,method_handles(False))
        cats(a,['Both','Pair','Mix','None','Exact','Sign'])
        a.set_xlabel(g+'    Joint times and bounds');a.set_ylabel('Requests (%)')
        band(a,3.52,5.48,FAINT,True)
        ref(a,3.51,BORDER,True,':',.9)
        guide(b,RULE_LABELS[:-1],g,'Rule replaced by joint','Opposing gains (requests)')
        guide(c,RULE_LABELS[:-1],g,'Rule replaced by joint','Lost (+) or restored (−) paths')
        for ax in (b,c):band(ax,3.54,4.46,FAINT,True)
        p.data(f1,diagnostic);p.data(f1+'_signs',share);p.data(f2,pairs);p.data(f3,actions)
    for k,vec in enumerate(ym):
        hi=max(max(vec),1);lo=min(min(vec),0)
        for ax in chart[k]:
            pad=max(.39,.084*(hi-lo))
            ax.set_ylim(lo-pad,hi+pad)
            nice(ax,5,integer=True);fix_ticks(ax)
    p.finish()

def monotone():
    p=Work('S138',518.)
    chart=plate(p,pad=(41,23,9,35))
    allx=[];ally=[];cases=[];cases2=[]
    for j,g in enumerate(STUDIES):
        a,b,c=chart[:,j];f1,f2,f3=letters(j)
        paths=p.csv('transmission/'+g+'/paths')
        corners=p.csv('transmission/'+g+'/corners')
        fits=select(p.csv('transmission/'+g+'/bounds'),family='monotone')
        tags=sorted({r['tag']for r in fits});assert len(tags)==N[g]==len(fits)
        bycase={(r['tag'],r['method'],float(r['ell'])):r for r in corners}
        lookup={(r['tag'],r['method'],r['rule']):exactworst(r)for r in paths}
        witness={r['tag']:r for r in fits}
        dd=[];left=[];up=[]
        for tag in tags:
            mm=shape_score(witness[tag])
            values=[lookup[tag,name,'matched']for name,*_ in MODES]
            zero=lookup[tag,'spectrum','zero'];assert zero==lookup[tag,'finite','zero']
            xs=mm-max(values);ys=min(values)-zero
            assert xs+ys<=0
            left.append(xs);up.append(ys)
            dd.append(dict(group=g,tag=tag,minimum=float(mm),zero=float(zero),joint_s=float(values[0]),
                           joint_f=float(values[1]),below_monotone=float(xs),above_zero=float(ys),
                           below_monotone_fraction=str(xs),above_zero_fraction=str(ys),class_id=1 if xs>0 else 2 if ys>0 else 0))
        rbest=dd[left.index(max(left))];rworse=dd[up.index(max(up))]
        for r in dd:r.update(example=int(r==rbest)+2*int(r==rworse))
        allx.extend(map(float,left));ally.extend(map(float,up))
        ref(a,0.,BORDER,True,':',.85);ref(a,0.,BORDER,ls=':',lw=.85)
        it=[]
        for q,(name,cc,mk,op)in enumerate([('Other',GREY,'o',True),('Both better',TEAL,'D',False),('Both worse',PLUM,'^',False)]):
            part=select(dd,class_id=q)
            if part:dots(a,col(part,'below_monotone'),col(part,'above_zero'),cc,mk,op,3.26 if q==0 else 4.38,mew=.87)
            it.append(sample(name+'  '+str(len(part)),cc,mk,op,3.9))
        inline(a,it,handlelength=.81,fontsize=7.85)
        a.set_xlabel(g+'    Gain over monotone fit (MN m)');a.set_ylabel('Excess over zero (MN m)')
        p.data(f1,dd)
        for t,ax,who,i,dest in [(f2,b,rbest,True,cases),(f3,c,rworse,False,cases2)]:
            tag=who['tag'];rows=[]
            for q,l in enumerate(LENGTHS,1):
                sr=bycase[tag,'spectrum',l];fr=bycase[tag,'finite',l]
                assert sr['target']==fr['target']
                e=witness[tag]['fitted_'+str(q)]if i else 0.
                rows.append(dict(group=g,tag=tag,ell=l,target=float(sr['target']),reference=float(e),
                    spectrum=float(sr['matched']),finite=float(fr['matched'])))
            custom=key('Target',INK,'s','-',ms=4.1)
            legend2=[custom,key('Fit'if i else'Zero',GREY,'D'if i else None,':',open=True,ms=3.65)]
            x0=np.asarray(LENGTHS,dtype=float)
            for t0,(name,cc,m,ls,op)in enumerate([('reference',GREY,'D'if i else None,':',True),('target',INK,'s','-',False)]+[
                            (name,cc,m,ls,index==1)for index,(name,txt,cc,m,ls)in enumerate(MODES)]):
                y=col(rows,name);dest.extend(y)
                x=x0
                if name=='reference'and not i:ref(ax,0,GREY,ls=':',lw=1.1)
                else:dotline(ax,x,y,cc,m,ls,op,[5.6,5.2,3.9,4.0][t0])
            ax.set_xlim(6,31.5);ax.set_xticks(LENGTHS,['%g'%l for l in LENGTHS])
            ax.set_ylabel('Peak shift (MN m)');ax.set_xlabel(g+tag[-3:]+'    Equivalent length (m)')
            inline(ax,legend2+method_handles(),columnspacing=.73,handlelength=1.12,fontsize=7.85)
            p.data(t,rows)
    def bounds0(vec):
        low=min(0,min(vec));high=max(0,max(vec));pad=max(1.e-7,high-low)*.1
        return low-pad,high+pad
    for ax in chart[0]:
        xl,yl=bounds0(allx),bounds0(ally)
        ax.set_xlim(xl);ax.set_ylim(yl)
        ax.add_patch(Polygon([[0,0],[xl[1],-xl[1]],[xl[1],yl[0]],[0,yl[0]]],facecolor=MINT,zorder=0,lw=0))
        ax.add_patch(Polygon([[0,0],[-yl[1],yl[1]],[xl[0],yl[1]],[xl[0],0]],facecolor=FAWN,zorder=0,lw=0))
        diag=[max(xl[0],-yl[1]),min(xl[1],-yl[0])]
        abline(ax,diag,[-v for v in diag])
        nice(ax,5,'x');fix_ticks(ax,'x')
    for q,values in enumerate((cases,cases2),1):
        assert len(values)==32
        for j,ax in enumerate(chart[q]):ax.set_ylim(bounds0(values[j*16:(j+1)*16]))
    for ax in chart.ravel():nice(ax,5);fix_ticks(ax)
    p.finish()

if __name__=='__main__':main({'S130':shifts,'S131':whole,'S136':prediction,'S137':increments,'S138':monotone})
