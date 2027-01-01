from pathlib import Path
from itertools import combinations,product,combinations_with_replacement
import sys,os,csv,argparse
import numpy as np
HOME=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HOME/'control'))
from cover import conflicts as build_edges,independent_lower,exact,attain
from transfer import nm
from common import table,save_json,OUT,readrows
C=230000000
B=11500000
SUPPORTS=(7.5,10.,22.5,30.)

def count_optima(x,low,high):
    n,k=low.shape
    assert high.shape==(n,k) and x.shape==(n,)and np.all(np.isfinite(x))
    state=np.array(list(product([-1,0,1],repeat=k)),dtype=np.int8)
    scores,idx=np.unique(x,return_inverse=True)
    m=len(scores)

    loss=((low[:,None,:]>state[None,:,:])|(high[:,None,:]<state[None,:,:])).any(axis=2)
    group=np.zeros((m,len(state)),dtype=int)
    np.add.at(group,idx,loss.astype(int))
    eligible=(state[None,:,:]<=state[:,None,:]).all(axis=2)
    def step(fun,allowed):
        prior=[np.flatnonzero(r) for r in allowed]
        acc=fun.copy()
        counts=[[1]*len(state)]
        for i in range(1,m):
            val=np.where(allowed,acc[i-1,None,:],n+1).min(axis=1)
            acc[i]+=val
            counts.append([sum(counts[i-1][q]for q in pool if acc[i-1,q]==val[j]) for j,pool in enumerate(prior)])
        return acc,counts
    fore,wf=step(group,eligible)
    back,wb=step(group[::-1],eligible.T)
    optimum=int(fore[-1].min())
    upto=fore+back[::-1]-group
    assert (upto.min(axis=1)==optimum).all()
    ways=sum(wf[-1][i]for i,r in enumerate(fore[-1])if r==optimum)
    ever=[]
    for r,i in enumerate(idx):
        good=np.flatnonzero(upto[i]==optimum)
        through=[wf[i][v]*wb[m-i-1][v]for v in good]
        assert sum(through)==ways
        ever.append(sum(a for a,v in zip(through,good) if loss[r,v]))
    assert sum(ever)==ways*optimum
    return optimum,ways,ever

def brute(x,L,H):
    levels,idx=np.unique(x,return_inverse=True);n,k=L.shape
    options=list(combinations_with_replacement([-1,0,1],len(levels)))
    best=n+1;count=0
    for a in product(options,repeat=k):
        z=np.array(a).T[idx]
        e=((z<L)|(z>H)).any(axis=1)
        m=int(e.sum())
        if m<best:best=m;count=0;ever=np.zeros(n,int)
        if m==best:count+=1;ever+=e
    return (best,count,ever.tolist()),len(options)**k

def unit(out):
    rng=np.random.default_rng(214480)
    totals=ties=zero=impossible=multiple=0
    for i in range(135):
        n=int(rng.integers(1,8));k=i%3+1
        x=rng.integers(4,size=n)
        if i==0:
            n=2;x=np.array([1,2]);L=H=np.array([[1],[-1]])
        else:
            a=rng.integers(-1,2,(2,n,k))
            L=a.min(0);H=a.max(0)
            if i%7==0:L[0,0]=1;H[0,0]=-1
        val,N=brute(x,L,H);totals+=N
        assert count_optima(x,L,H)==val
        m,w,b=val
        if i==0:assert m==1 and b==[1,1] and w==2
        ties+=int(len(np.unique(x))<n)
        zero+=int(not m);impossible+=int((H<L).any())
        multiple+=int(any(0<t<w for t in b))
    assert min(ties,zero,impossible,multiple)>0
    result=dict(seed=214480,tests=i+1,policies=totals,ties=ties,feasible=zero,empty_interval=impossible,variable=multiple)
    save_json(out/'tests.json',result)
    print(result,flush=True)

def graph_check(edges,n,m,ways,ever):


    for i in range(n):
        inc=set(edges)|{(i,i)}
        assert (len(exact(n,inc)[0])==m)==bool(ever[i])
        if (i,i)in edges:assert ever[i]==ways
        else:
            exc=set(edges)|{(a,a)for pair in edges if i in pair for a in pair if a!=i}
            assert (len(exact(n,exc)[0])==m)==(ever[i]<ways)

def subsets(data,phase,ref='joint',check=True):
    tags=sorted({r['tag']for r in data})
    if phase=='small':tags=tags[:10]
    n=len(tags)
    assert n==dict(small=10,development=39,evaluation=100)[phase]
    grid={(r['tag'],float(r['ell'])):r for r in data if r['method']=='keep'}
    desc={};order=[]
    for tag in tags:
        row=[grid[tag,e]for e in SUPPORTS]
        T=[nm(r['old'])for r in row];assert len(set(T))==1
        order.append(T[0]);band=[]
        for r in row:
            lo,hi=(nm(r['standard']),)*2 if ref=='standard'else(nm(r['lo']),nm(r['hi']))
            assert lo<=hi
            band.append([int(hi>=C+B)-int(hi<C),int(lo>C)-int(lo<=C-B)])
        desc[tag]=band
    order=np.array(order);bounds=np.array([desc[k]for k in tags])
    ranks={v:i+1 for i,v in enumerate(sorted(set(order)))}
    report=[];detail=[]
    for k in range(1,len(SUPPORTS)+1):
        for seq in combinations(range(len(SUPPORTS)),k):
            key=' '.join('%g'%SUPPORTS[i]for i in seq)
            L,H=bounds[:,seq,0],bounds[:,seq,1]
            m,ways,ever=count_optima(order,L,H)
            score=np.repeat(order[:,None],k,axis=1)
            links=build_edges(score,L,H,False)
            cover,calls=exact(n,links)
            selected,fail=attain(score,L,H,False,cover)
            witness=independent_lower(n,links)
            assert len(witness)<=len(cover)==m and fail==cover
            if check:graph_check(links,n,m,ways,ever)
            req=opt=0
            for j,times in enumerate(ever):
                assert 0<=times<=ways
                assert (times==ways and j in fail)or(times==0 and j not in fail)or 0<times<ways
                cls='all'if times==ways else 'none'if not times else 'some'
                detail.append(dict(phase=phase,reference=ref,supports=key,tag=tags[j],old_Nm=order[j],rank=ranks[order[j]],
                                   minimum=m,patterns=ways,failed_patterns=times,failed=cls))
                req+=int(times==ways);opt+=int(0<times<ways)
            report.append(dict(phase=phase,reference=ref,supports=key,size=k,n=n,distinct=len(ranks),edges=len(links),
                       matching=len(witness),minimum=m,patterns=ways,always=req,sometimes=opt,never=n-req-opt))
    return report,detail
def quantify(phase,out):
    out.mkdir(exist_ok=True,parents=True)
    if phase=='unit':unit(out);return
    folder=phase if phase=='evaluation'else 'development'
    src=readrows(OUT/('replication/'+folder+'/predictions.csv'))
    summaries=[];details=[]
    for ref in ('joint','standard'):
        r,d=subsets(src,phase,ref)
        summaries+=r;details+=d
        if phase=='evaluation':
            fixed=readrows(OUT/'ordered_floor/evaluation/summary.csv')
            key=[x for x in fixed if x['reference']==ref and x['cut']=='230' and x['method']=='keep' and x['score']=='raw']
            assert len(key)==1 and int(key[0]['minimum'])==r[-1]['minimum']
        print(phase,r[-1],flush=True)
    table(out/(phase+'_sets.csv'),summaries)
    table(out/(phase+'_paths.csv'),details)




from replication import *
ALL='7.5 10 22.5 30'
TINT={7.5:(GOLD,'v'),10.:(BLUE,'o'),22.5:(RED,'^'),30.:(PLUM,'s')}
SCOPE='confirmation/design/'
def score_frame(p):
    obs=p.read(SCOPE+'ordered.csv')
    src=p.read('replication/evaluation/predictions.csv')
    summary,full=subsets(src,'evaluation',check=False)
    assert len(obs)==400 and int(summary[-1]['minimum'])==23
    detail={r['tag']:r for r in full if r['supports']==ALL}
    assert len(detail)==100
    return obs,summary,full,detail
def row_info(x):
    return int(x['least']),int(x['greatest'])
def identity_patterns(rows,paths,edges,ordered_tags):








    pairs=[(q['first'],q['last'])for q in edges if q['disjoint']=='1']
    fixed={tag for tag,r in paths.items()if r['failed']=='all'}
    variable={tag for tag,r in paths.items()if r['failed']=='some'}
    branch=[(x,y)for x,y in pairs if x in variable and y in variable]
    assert len(pairs)==23 and len(fixed)==20 and len(branch)==3
    assert {t for pair in branch for t in pair}==variable and len(variable)==6
    assert all(((a in fixed)+(b in fixed)==1)or(a,b)in branch for a,b in pairs)
    n=len(paths)
    order={tag:k for k,tag in enumerate(ordered_tags)}
    table0=[]
    for ell in SUP:
        g=sorted(select(rows,ell=ell),key=lambda s:order[s['tag']])
        assert [s['tag']for s in g]==ordered_tags and (np.diff(col(g,'old'))>0).all()
        table0.append((col(g,'least',int),col(g,'greatest',int)))
    return_rows=[];pop={tag:0 for tag in paths}
    for chosen in product(*branch):
        failure=fixed.union(chosen);assert len(failure)==23
        keep=np.array([t not in failure for t in ordered_tags])
        cover=all(r['first']in failure or r['last']in failure for r in edges)
        counts=[]
        for low,high in table0:

            L,M,H=[np.r_[0,np.cumsum(keep&((s<low)|(s>high)))]for s in (-1,0,1)]
            count=sum(np.count_nonzero((M[i:]-M[i]+H[-1]-H[i:])==0)
                      for i in range(n+1)if L[i]==0)
            counts.append(count)
        ways=int(np.prod(counts,dtype=object))
        assert (ways>0)==cover
        return_rows.append(dict(choices=' '.join(chosen),failed=' '.join(sorted(failure)),cover=int(cover),
                     count_7_5=counts[0],count_10=counts[1],count_22_5=counts[2],count_30=counts[3],total=ways))
        for tag in failure:pop[tag]+=ways
    assert sum(s['total']for s in return_rows)==13600
    assert all(pop[tag]==int(r['failed_patterns'])for tag,r in paths.items())
    return return_rows
def evidence():
    p=Plate(23,476);u=W/2
    rows,summary,det,paths=score_frame(p)
    ost=sorted(paths,key=lambda k:paths[k]['rank'])
    aids=sorted([s for s in summary if s['size']==1],key=lambda x:float(x['supports']))
    rank={t:i+1 for i,t in enumerate(ost)}
    for j,(e,ident)in enumerate(zip(SUP,'abcd')):
        ax=p.at(ident,(j%2)*u,(j//2)*174,u,173,(41,22,12,31))
        q=sorted(select(rows,ell=e),key=lambda k:rank[k['tag']])
        assert len(q)==100
        inc=build_edges(col(q,'old')[:,None],col(q,'least',int)[:,None],col(q,'greatest',int)[:,None],False)
        assert len(inc)==aids[j]['edges']
        nodes={k for pair in inc for k in pair}
        for t,r in enumerate(q):
            r.update(rank=t+1,inversion=int(t in nodes),one_support_floor=aids[j]['minimum'])
        ax.axhspan(218.5,241.5,facecolor=LIGHT,zorder=-5,lw=0)
        ref(ax,230,INK,False,'--',.72)
        curve(ax,[180,342],[180,342],BORDER,None,':',lw=.94)
        selected=[single(q,tag=k)for k in ('jt015','jt009')]
        for name,flag,co,mark in [('Other',0,BLUE,'o'),('Conflict',1,PLUM,'s')]:
            r=[v for v in q if v['inversion']==flag]
            ax.vlines(col(r,'old'),col(r,'L'),col(r,'H'),color=co,lw=.9,zorder=2)
            curve(ax,col(r,'old'),(col(r,'L')+col(r,'H'))/2,co,mark,None,open=flag==0,size=3.55,markeredgewidth=.62,zorder=3+flag)
        curve(ax,col(selected,'old'),(col(selected,'L')+col(selected,'H'))/2,RED,'D','-',lw=1.08,size=4.85,zorder=6)
        above(ax,[sample('Other',BLUE,'o',True,3.5),sample('In conflict',PLUM,'s',False,3.5),key('015 to 009',RED,'D','-',ms=3.8)],handlelength=1.24)
        axlabel='%g m'%e
        note(ax,.048,.91,axlabel,INK,9.,b=True)
        note(ax,.954,.105,'Minimum   '+str(aids[j]['minimum']),PLUM,8.6,'right',b=True)
        axes(ax,'Old peak (MN m)','New peak (MN m)',[190,230,270,310],[190,230,270,310],(180,342),(180,342))
        p.data(ident,q)
    a=p.at('e',0,348,W,128,(53,23,10,30),None)
    decision=[(-1,TEAL,'v','Low'),(0,GREY,'o','Defer'),(1,RED,'^','High')]
    ranks=np.arange(1,101)
    for j in (0,2):a.axhspan(j-.49,j+.49,color=LIGHT,lw=0,zorder=-1)
    for i,e in enumerate(SUP):
        s=sorted(select(rows,ell=e),key=lambda r:r['rank'])
        assert np.array_equal(ranks,col(s,'rank'))
        assert np.all(np.diff(col(s,'action'))>=0)
        for act,co,mk,lab in decision:
            t=select(s,action=act)
            if t:curve(a,col(t,'rank'),np.full(len(t),i),co,mk,None,size=2.95,markeredgewidth=.56)
        marked=select(s,violates='1')
        for t in marked:
            a.add_patch(Rectangle((t['rank']-.45,i-.262),.9,.524,fill=False,ec=PLUM,lw=.78))
    out=[paths[t]for t in ost]
    for k,col0,marker in [('all',BLUE,'o'),('some',GOLD,'D'),('none',BORDER,'o')]:
        hits=[t for t in out if t['failed']==k]
        if hits:curve(a,col(hits,'rank'),np.full(len(hits),4.38),col0,marker,None,open=k!='some',size=3.32 if k!='none'else 2.15,markeredgewidth=.66)
    a.axhline(3.72,c=EDGE,lw=.74)
    axes(a,'Path rank by increasing old peak','',[1]+list(range(10,101,10)),[0,1,2,3,4.38],(.2,100.8),(5.0,-.5),grid=None)
    a.set_yticklabels(['7.5 m','10 m','22.5 m','30 m','All four'])
    above(a,[sample(t,c,m,False,3.5)for _,c,m,t in decision]+[swatch('Violation',WHITE,PLUM),sample('Always',BLUE,'o',True),sample('Sometimes',GOLD,'D'),sample('Never',BORDER,'o',True)],handlelength=1.1,columnspacing=1.27)
    p.data('e',[dict(r,failed_in=paths[r['tag']]['failed']) for r in rows])
    p.data('e_paths',out);p.data('e_subsets',summary)
    p.data('e_combinations',identity_patterns(rows,paths,p.read(SCOPE+'conflicts.csv'),ost))
    p.finish()
def witness_figure():
    p=Plate('S64',451);u=W/2
    rows,summary,detail,paths=score_frame(p)
    edges=p.read(SCOPE+'conflicts.csv')
    subset=sorted([dict(row) for row in select(edges,disjoint='1')],key=lambda r:(float(r['ell']),float(r['old1'])))
    assert len(subset)==23 and len({r[z]for r in subset for z in ('first','last')})==2*len(subset)
    for j,r in enumerate(subset):
        r.update(pair=j+1,order_gap=float(r['old2'])-float(r['old1']),new_gap=float(r['H1'])-float(r['L2']))
        assert r['order_gap']>0 and r['new_gap']>=11.5
    a=p.at('a',0,0,243,247,(60,23,10,31),'x')
    b=p.at('b',243,0,W-243,247,(27,23,11,31),'x')
    labs=[r['first'][2:]+' / '+r['last'][2:]for r in subset]
    for j,ax in enumerate((a,b)):
        yy=np.arange(len(subset))
        ax.set_ylim(len(yy)-.34,-.66);ax.set_yticks(yy)
        ax.set_yticklabels(labs if not j else [str(i+1)for i in yy])
        for i in yy[::2]:ax.axhspan(i-.5,i+.5,facecolor=LIGHT,lw=0,zorder=-1)
    for i,(e,(co,mk))in enumerate(TINT.items()):
        s=select(subset,ell=e)
        curve(a,col(s,'order_gap'),col(s,'pair')-1,co,mk,None,size=3.85,open=i in (0,3),zorder=6)
    a.set_xscale('log')
    a.set_xlim(.038,9)
    logticks(a,'x',[.05,.1,.3,1,3,8])
    a.set_xlabel('Old peak gap (MN m)')
    above(a,[sample('%g m'%e,co,mk,i in (0,3),3.66)for i,(e,(co,mk))in enumerate(TINT.items())],handlelength=.9,columnspacing=.78,x=.485)
    b.axvspan(218.5,241.5,facecolor=FAWN,lw=0,zorder=-.6)
    b.hlines(yy,col(subset,'L2'),col(subset,'H1'),colors=BORDER,lw=.86)
    ref(b,230,INK,True,'--',.73)
    curve(b,col(subset,'H1'),yy,RED,'^',None,size=3.71)
    curve(b,col(subset,'L2'),yy,TEAL,'v',None,size=3.71,open=True)
    above(b,[sample('First path, upper',RED,'^'),sample('Second path, lower',TEAL,'v',True)])
    b.set_xlabel('New peak (MN m)');xpad(b);visible(b)
    p.data('a',subset);p.data('b',subset)
    c=p.at('c',0,249,274,202,(95,21,13,31),'x')
    d=p.at('d',274,249,W-274,202,(40,21,11,31),None)
    names=[r['supports'].replace(' ',' + ')for r in summary]
    idy=np.arange(len(names))
    c.set_yticks(idy);c.set_yticklabels(names);note(c,-.039,1.056,'Supports (m)',INK,8.35,'right',b=True)
    c.set_ylim(14.78,-.72)
    for j,k in [(0,4),(10,14)]:c.axhspan(j-.5,k-.5,facecolor=LIGHT,lw=0,zorder=-1)
    c.hlines(idy,0,col(summary,'minimum'),colors=PLUM,lw=1.4)
    curve(c,col(summary,'minimum'),idy,PLUM,'s',None,size=4.3)
    curve(c,col(summary,'always'),idy,BLUE,'o',None,size=3.46,open=True,zorder=5)
    c.set_xlim(-.48,24.6)
    c.set_xticks([0,5,10,15,20,23]);c.set_xlabel('Failed paths at the optimum')
    above(c,[sample('Minimum',PLUM,'s'),sample('Always',BLUE,'o',True)],handlelength=1.06)
    p.data('c',summary);p.data('c_patterns',detail)
    coords=[]
    for k in edges:
        coords.append(dict(k,rank_1=paths[k['first']]['rank'],rank_2=paths[k['last']]['rank']))
    for hit,co,mk,sz in [('0',BORDER,'o',2.28),('1',PLUM,'s',3.8)]:
        z=select(coords,disjoint=hit)
        curve(d,col(z,'rank_1'),col(z,'rank_2'),co,mk,None,size=sz,markeredgewidth=.42)
    cap=int(max(max(col(coords,'rank_1')),max(col(coords,'rank_2'))))
    cap=int(5*np.ceil((cap+2)/5))
    xt=np.arange(0,cap+1,15)
    curve(d,[0,cap],[0,cap],GREY,None,':',lw=.88)
    axes(d,'Rank of first path','Rank of second path',xt,xt,(0,cap),(0,cap),grid=None)
    above(d,[sample('Other pair',BORDER,'o'),sample('Disjoint pair',PLUM,'s')])
    p.data('d',coords)
    p.finish()

def count_map(ax,rows,cuts):
    vals=[]
    for i,m in enumerate(METH):
        for j,c in enumerate(cuts):
            r=single(rows,method=m,cut=c)
            z=int(r['minimum'])
            co=(hue(BLUE,.12+.46*np.sqrt(z/30.))if z<=30 else hue(BLUE,.86+.14*z/70.))if z else LIGHT
            ax.add_patch(Rectangle((j-.493,i-.482),.986,.964,color=co,lw=0))
            if z:label(ax,j,i,str(z),WHITE if z>30 else INK,8.05,'center',b=(j==6 or j==14))
            else:curve(ax,[j],[i],BORDER,'o',None,size=1.45,markeredgewidth=.25)
            vals.append(r)
    ax.add_patch(Rectangle((5.502,-.485),.996,10.97,ec=RED,fill=False,lw=.78,zorder=5))
    ax.axvline(13.5,color=INK,lw=.75)
    ax.set_yticks(range(len(METH)));ax.set_yticklabels(NAMES)
    ax.set_xticks(range(len(cuts)));ax.set_xticklabels([t if t!='family'else 'All'for t in cuts])
    for n,l in enumerate(ax.get_xticklabels()):
        if n in (6,14):l.set_weight('bold')
        if n==6:l.set_color(RED)
    ax.set_xlim(-.5,len(cuts)-.5);ax.set_ylim(len(METH)-.5,-.5)
    ax.spines[['left','bottom']].set_visible(False)
    ax.tick_params(length=0)
    ax.set_xlabel('Threshold (MN m)')
    return vals

def order_map():
    p=Plate('S65',481);marg=(80,18,15,28)
    a=p.at('a',0,0,W,157,marg,None);b=p.at('b',0,158,W,157,marg,None)
    u=W/2;c=p.at('c',0,317,u,164,(78,22,10,32),'x')
    d=p.at('d',u,317,u,164,(78,22,10,32),'x')
    src=p.read('ordered_floor/evaluation/summary.csv')
    items=select(src,reference='joint')
    cut=[str(t)for t in sorted({int(r['cut'])for r in items if r['cut']!='family'})]+['family']
    raw=select(items,score='raw');common=select(items,score='normalized',order='common')
    norm=select(items,score='normalized',order='support')
    for ax,code,data,tx in [(a,'a',raw,'Peak score by support'),(b,'b',common,'Common normalized score')]:
        vals=count_map(ax,data,cut);p.data(code,vals)
        above(ax,[swatch(tx,BLUE),sample('Zero',BORDER,'o',False,2.35),swatch('230 MN m',WHITE,RED)],y=1.014,handlelength=1.9)
    result=[];versus=[]
    for axis in [c,d]:
        group_rows(axis,NAMES)
    for j,met in enumerate(METH):
        values=[]
        for k,limit in enumerate(cut):
            r,t,e=[single(q,method=met,cut=limit) for q in (raw,norm,common)]
            new=int(t['minimum'])-int(r['minimum'])
            old=int(e['minimum'])-int(t['minimum'])
            result.append(dict(method=met,cut=limit,raw=r['minimum'],normalized=t['minimum'],common=e['minimum'],
                     after_scaling=new,after_sharing=old))
            if limit!='family':values.append([new,old])
        val=np.array(values)
        assert len(values)==14 and np.min(val[:,1])>=0
        for idx,(co,mk)in enumerate([(GOLD,'^'),(PLUM,'s')]):
            x0,x1=np.min(val[:,idx]),np.max(val[:,idx])
            center=j+(idx-.5)*.39
            c.hlines(center,x0,x1,color=co,lw=1.03)
            curve(c,sorted(set(val[:,idx])),[center]*len(set(val[:,idx])),co,mk,None,size=2.96,open=idx==0,markeredgewidth=.65)
        q=single(raw,method=met,cut='family')
        versus.append(q)
        x0,x1=int(q['matching']),int(q['minimum'])
        d.hlines(j,x0,x1,color=BORDER,lw=1.35)
        curve(d,[x1],[j],PLUM,'s',None,size=4.7)
        curve(d,[x0],[j],BLUE,'o',None,size=3.7,open=True)
    ref(c,vert=True,ls=':',lw=.63)
    c.set_xlim(-3.8,21.8);c.set_xticks([-2,0,5,10,15,20]);c.set_xlabel('Change in minimum failures')
    above(c,[sample('Normalize',GOLD,'^',True),sample('Share',PLUM,'s')],columnspacing=1.,handlelength=1.)
    d.set_xlim(-2.7,59);d.set_xticks([0,10,20,30,40,50]);d.set_xlabel('Failed paths for all thresholds')
    above(d,[sample('Disjoint pairs',BLUE,'o',True),sample('Minimum',PLUM,'s')],columnspacing=.9,handlelength=1.)
    p.data('c',result);p.data('d',versus)
    p.finish()


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--phase',choices=['unit','small','development','evaluation'])
    parser.add_argument('--out',type=Path)
    args=parser.parse_args()
    assert __debug__
    if args.phase:
        assert args.out is not None
        quantify(args.phase,args.out)
    else:
        evidence()
        witness_figure()
        order_map()

