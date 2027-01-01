from group import *
from peaks import SPARSE,SHORT,splitx
PRED=['keep','ratio','linear_M','gaussian_M','linear_MR','gaussian_MR','linear_MR_sync','gaussian_MR_sync',
      'linear','gaussian','spectrum_scaled','finite_scaled','matrix_scaled','spectrum','finite','matrix','centered','finite_centered']
SHORTP=['Old','Ratio','L1','G1','L2','G2','L3','G3','L25','G25','S scaled','F scaled','M scaled','Spectral',
        'Finite','Matrix','S anchor','F anchor']
assert len(PRED)==len(SHORTP)==18
def by_prediction(ax):
    two_level(ax,SHORTP)
    ax.set_ylim(len(SHORTP)-.30,-.70)
    for k in (1.5,9.5,12.5):ref(ax,k,BORDER,ls='-',lw=.52,z=1.)
    ax.tick_params(axis='y',labelsize=8.1,length=0,pad=4.)
    for lab,m in zip(ax.get_yticklabels(),PRED):
        if m in ('spectrum','finite'):lab.set_fontweight('bold')
def compare():
    p=Work('S114',573)
    a,b=[p.at(txt,(W+1)/2*j,0,(W-1)/2,137,pad=(41,22,12,30))for j,txt in enumerate('ab')]
    c,d,e,f=[p.at(txt,(W+1)/2*(j%2),138+(j//2)*218,(W-1)/2,217,pad=(44,21,10,30),grid=None)for j,txt in enumerate('cdef')]
    reg=p.csv('bench/regularization');scores=select(p.csv('bench/scores'),cohort=EVAL);guard=p.csv('bench/calibration')
    assert set(r['method']for r in scores)==set(PRED)
    for kind,ax,tag,n in [('linear',a,'a','Linear'),('gaussian',b,'b','Gaussian')]:
        hd=[];rows=[]
        for i,(dim,sig) in enumerate(zip([1,2,3,25],['_M','_MR','_MR_sync',''])):
            v=by(select(reg,model=kind+sig),'reg')
            assert len(v)==9 and (col(v,'features')==dim).all() and col(v,'selected').sum()==1
            rows.extend(v);x=col(v,'reg');y=100*col(v,'MAE')
            co,m,style=CLRS[i]
            curve(ax,x,y,co,m,style,size=3.6,open=True,markevery=[i, i+4])
            j=int(np.argmax(col(v,'selected')))
            assert y[j]==min(y)
            choice = format(x[j], '.3g')
            hd.append(key(str(dim)+' ('+choice+')',co,m,style,open=True,ms=3.4))
        axes(ax,'Ridge penalty',n+' relative MAE (%)')
        loglevels(ax,[-5,-3,-1,1,3],'x')
        nice(ax,4);fix_ticks(ax)
        above(ax,hd,columnspacing=.67,handlelength=1.12,handletextpad=.31,fontsize=8.1)
        p.data(tag,rows)
    y=np.arange(len(PRED))
    for ax in (c,d,e,f):by_prediction(ax)
    entries=[single(scores,method=v,policy='none')for v in PRED]
    cal=[single(guard,name=v)for v in PRED]
    left=100*col(cal,'left');right=100*col(cal,'right')
    for ax,lo,hi,C in [(c,col(entries,'MAE_worst'),col(entries,'q95_worst'),BLUE),(d,left,right,PLUM)]:
        for i0,x1,x2 in zip(y,lo,hi):
            solid(ax,[x1,x2],[i0,i0],BORDER,lw=.82)
        dots(ax,lo,y,C,'o',size=3.86)
        dots(ax,hi,y,GREY,'D',size=3.72,open=True)
        nice(ax,5,'x');fix_ticks(ax,'x')
    ref(d,0,GREY,True,':',.69)
    c.set_xlabel('Worst absolute error (MN m)');d.set_xlabel('Normalised width (%)')
    above(c,[sample('Mean',BLUE),sample('95th percentile',GREY,'D',True)])
    above(d,[sample('Lower',PLUM),sample('Upper',GREY,'D',True)])
    p.data('c',entries);p.data('d',cal)
    for j,(name,clr,mk)in enumerate([('none',GREY,'D'),('decision',GOLD,'v'),('joint',TEAL,'o')]):
        r=[single(scores,method=m,policy=name)for m in PRED]
        z=[t for t in r if int(t['available'])]
        for row,v in zip(cal,r):
            assert bool(row[name])==bool(int(v['available']))
            if name=='joint':assert int(v['available'])==(float(row['left'])<float(row['right']))

        v=[]
        for t in z:
            counts=[int(u['bad_paths']) for u in scores
                    if u['method']==t['method'] and int(u['available'])
                    and abs(int(u['bad_paths'])-int(t['bad_paths']))<=1]
            offset=0.
            if len(counts)>1:
                assert len(counts)==2
                keys=[u['policy'] for u in scores
                      if u['method']==t['method'] and int(u['available'])
                      and abs(int(u['bad_paths'])-int(t['bad_paths']))<=1]
                offset=(-.255,.255)[keys.index(name)]
            v.append(PRED.index(t['method'])+offset)
        dots(e,col(z,'bad_paths'),v,clr,mk,open=j==0,size=3.12)
    for j,(ax,xname)in enumerate([(e,'Failed paths'),(f,'Failed paths at rank 38')]):
        ax.set_xlabel(xname)
        if j==0:
            above(ax,[sample('Zero',GREY,'D',True),sample('Rank 38',GOLD,'v'),sample('Joint',TEAL)],
                  handlelength=1.2,columnspacing=.9,handletextpad=.3)
        else:
            r=[single(scores,method=v,policy='decision')for v in PRED]
            x=col(r,'wrong_paths');extra=col(r,'defer_only_paths')
            assert np.array_equal(x+extra,col(r,'bad_paths'))
            ax.barh(y,x,.6,color=RED);ax.barh(y,extra,.6,left=x,color=GOLD)
            above(ax,[swatch('Wrong',RED),swatch('Omission only',GOLD)])
            p.data('f',r)
        nice(ax,5,'x',True);fix_ticks(ax,'x')
    p.data('e',scores);p.finish()

def recovery():
    p=Work('S115',486)
    a,b,c,d,e,f=p.layout(3,2,pad=(43,22,12,31))
    h=p.csv('compression/design')
    work=p.csv('compression/'+EVAL+'_work')
    rec=p.csv('compression/'+EVAL+'_scores')
    calibrate=p.csv('compression/guards')
    pos=np.arange(len(SPARSE))
    data=[single(h,design=t)for t in SPARSE]
    sig=[single(work,archive=t)for t in SPARSE]
    for i,r in enumerate(data):
        t=np.array([int(x) for x in r['ticks'].split()])*.05
        assert len(t)==len(set(t))==int(r['n_block'])
        cl,mk,sty=CLRS[0 if i<4 else 3 if i<8 else 1]
        dots(a,t,np.repeat(i,len(t)),cl,mk,open=i<4,size=3.06)
    two_level(a,SHORT);a.tick_params(axis='y',length=0);axes(a,'Time in block (s)',None,xt=[0,5,10,15,20,25],xr=(-.7,25.7))
    above(a,[sample('Six',GREY,'o',True),sample('Seven',TEAL,'D'),sample('Twenty-five',PLUM,'s')],columnspacing=.68,handlelength=1.)
    p.data('a',data)
    tr=np.sqrt(col(data,'trace_MNm2')/501.)
    actual=col(sig,'rms_R_mean')
    for j,(vals,cl,mk,st)in enumerate([(tr,GREY,'D',':'),(actual,TEAL,'o','-')]):
        dots(b,pos+off(j,2,.241),vals,cl,mk,open=not j,size=4.12)
    above(b,[sample('Training scale',GREY,'D',True),sample('Mean RMS',TEAL)])
    splitx(b);axes(b,None,'Reaction error (MN m)');b.set_ylim(bottom=0)
    p.data('b',[dict(design=z,train_MNm=t,observed_MNm=r)for z,t,r in zip(SPARSE,tr,actual)])
    p.data('b_metrics',sig)
    for i,(m,nm,cl,mk,st) in enumerate(MODES):
        q=[single(calibrate,method=m,archive=t)for t in SPARSE]
        w=[single(rec,method=m,archive=t,width='fixed')for t in SPARSE]
        xm=[single(rec,method=m,archive=t,width='decision')for t in SPARSE]
        v=pos+off(i,2,.32)
        diff=100*(col(q,'right')-col(q,'left'))
        assert np.array_equal(diff>0,[bool(row['joint'])for row in q])
        c.bar(v,diff,.294,color=cl,edgecolor=cl,lw=.39)
        d.bar(v,col(w,'lost'),.29,color=cl);d.bar(v,-col(w,'gained'),.29,color=WHITE,lw=.89,edgecolor=cl)
        ax=e if not i else f
        u=col(xm,'wrong_paths');v0=col(xm,'defer_only_paths')
        assert np.array_equal(u+v0,col(xm,'bad_paths'))
        ax.bar(pos,u,.64,color=RED)
        ax.bar(pos,v0,.64,color=GOLD,bottom=u)
        splitx(ax);axes(ax,None,('Spectral'if not i else 'Finite memory')+'   failures')
        above(ax,[swatch('Wrong',RED),swatch('Omission only',GOLD)])
        nice(ax,5,integer=True);fix_ticks(ax)
        p.data('e'if not i else'f',xm)
    splitx(c);axes(c,None,'Margin (percentage points)');ref(c,0,INK,ls='-')
    above(c,[swatch('Spectral',BLUE),swatch('Finite memory',RED)])
    splitx(d);axes(d,None,'Lost or recovered paths');ref(d,0,INK,ls='-')
    above(d,[swatch('Spectral',BLUE),swatch('Finite',RED),swatch('Recovered',WHITE,INK)],columnspacing=.86,handlelength=1.32)
    nice(d,5,integer=True);fix_ticks(d);fix_ticks(c);fix_ticks(b)
    p.data('c',[r for r in calibrate if r['archive']in SPARSE])
    p.data('d',[r for r in rec if r['archive']in SPARSE and r['width']=='fixed'])
    p.finish()
if __name__=='__main__':main({'S114':compare,'S115':recovery})

