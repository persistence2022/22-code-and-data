from group import *
from fractions import Fraction

def subset_plot():
    p=Work('S147',494)
    a=p.at('a',0,0,W,160,pad=(71,3,8,6),grid=None)
    b=p.at('b',0,162,W/2-1,163,pad=(53,23,10,33),grid=None)
    c=p.at('c',W/2+1,162,W/2-1,163,pad=(53,23,10,33),grid=None)
    d=p.at('d',0,329,W/2-1,164,pad=(40,23,10,33))
    e=p.at('e',W/2+1,329,W/2-1,164,pad=(44,23,10,33))
    cert=lambda name:p.read('certificates/'+name+'.csv')
    parts,req,proof=cert('subsets'),cert('partition'),cert('compulsory_groups')
    masks=[sum(1<<j for j in use) for k in range(1,5) for use in combinations(range(4),k)]
    table=[]
    for j,m in enumerate(masks):
        f=[single(parts,scheme=u,mask=m)for u in ORDER]
        assert len({(r['spectrum'],r['finite'],r['lengths']) for r in f})==1
        bits=[bool(m>>i&1) for i in range(4)]
        assert list(map(float,f[0]['lengths'].split()))==[x for x,t in zip(LENGTHS,bits)if t]
        vals=[int(r['minimum'])for r in f]+[int(f[0][u[0]])for u in METHODS]
        table.append(dict(column=j+1,mask=m,lengths=f[0]['lengths'],**dict(zip(ORDER+('spectrum','finite'),vals))))
        if j in range(4,10) or j==14:
            a.add_patch(Rectangle((j-.48,-.50),.96,4,linewidth=0,facecolor=FAINT))
        for i,(co,mk,ls) in enumerate(SUP):
            if bits[i]:point(a,j,i,co,mk,5.2)
            else:point(a,j,i,'#B9C8D1','o',1.6)
        for k,num in enumerate(vals):
            yy=k+4.18+(.18 if k>=4 else 0)
            fill=hue('#2A7590',.02+.46*num/39)
            a.add_patch(Rectangle((j-.482,yy-.477),.964,.954,facecolor=fill,lw=0))
            label(a,j,yy,str(num),INK,8.85,ha='center',b=(m==15))
    for x in (3.5,9.5,13.5):
        a.axvline(x,color='#778FA0',lw=.64,ls='-',zorder=2)
    a.set_xlim(-.5,14.5)
    a.set_ylim(9.90,-.54)
    a.set_xticks([])
    a.set_yticks([0,1,2,3,4.18,5.18,6.18,7.18,8.36,9.36],
                 ['7.5 m','10 m','22.5 m','30 m',*OLABS,'Spectral','Finite memory'])
    for t,co in zip(a.get_yticklabels(),[v[0]for v in SUP]+[INK]*4+[BLUE,RED]):
        t.set_color(co);t.set_fontweight('bold')
    attach(a,'both')
    p.data('a',table)


    signals={r['tag']:r for r in p.csv('Z/signals')}
    readings={(r['tag'],r['ell']):r for r in p.csv('Z/obligations')}
    pairs=[]
    used=set()
    for row in select(proof,scheme='MR'):
        order,e0=row['conflicts'].split('@')
        i,j=order.split('<=')
        assert i not in used and j not in used and i!=j and int(row['multiplicity'])==1
        used.update((i,j))
        dm,dr=[float(Fraction(signals[j][t])-Fraction(signals[i][t]))for t in ('M','R')]
        h,l=readings[i,e0],readings[j,e0]
        assert dm>0 and dr>0 and h['lower']=='1' and l['upper']=='-1'
        assert float(h['hi'])>=241.5 and float(l['lo'])<=218.5
        pairs.append(dict(first=i,second=j,ell=float(e0),section=dm,reaction=dr,first_max=float(h['hi']),second_min=float(l['lo'])))
    pairs=sorted(pairs,key=lambda q:(q['ell'],q['first']))
    assert len(used)==20 and Counter(q['ell']for q in pairs)=={22.5:6,30.:4}
    yy=np.arange(10)
    labels=[r['first'][-3:]+' / '+r['second'][-3:] for r in pairs]
    for ax in (b,c):
        ax.set_ylim(9.62,-.62)
        ax.set_yticks(yy,labels)
        ax.tick_params(axis='y',labelsize=8.1,length=0,pad=3.5)
        ref(ax,5.5,GREY,False,'--',.65)
        for ix in yy:
            ax.axhline(ix,linewidth=.45,color='#D9E4EA',zorder=.6)
    b.set_xscale('log')
    b.hlines(yy,np.minimum(col(pairs,'section'),col(pairs,'reaction')),
             np.maximum(col(pairs,'section'),col(pairs,'reaction')),color='#8AA0AF',lw=1.1)
    for h,mk,co in [('section','o',BLUE),('reaction','s',PLUM)]:
        raw=col(pairs,h)
        dots(b,raw,yy,co,mk,size=4.25,open=h=='reaction')
    axes(b,'Old peak difference (MN m)','',xr=(.17,44),grid=None)
    standard(b,xt=[.2,.5,1,2,5,10,20,40])
    above(b,[sample('Section',BLUE,'o'),sample('Reaction',PLUM,'s',True)])
    p.data('b',[dict(pair=j+1,**q)for j,q in enumerate(pairs)])
    band(c,218.5,241.5,'#E9F0F4',True)
    c.hlines(yy,col(pairs,'second_min'),col(pairs,'first_max'),color='#96ACB9',lw=.92)
    dots(c,col(pairs,'first_max'),yy,RED,'^',size=4.58)
    dots(c,col(pairs,'second_min'),yy,TEAL,'v',size=4.58)
    for v in (218.5,241.5):
        ref(c,v,GREY,True,':',.72)
    axes(c,'Peak after change (MN m)','',xt=[200,218.5,241.5,260],xr=(195,264.7),grid=None)
    standard(c,xt=[200,218.5,241.5,260])
    above(c,[sample('Second, low',TEAL,'v'),sample('First, high',RED,'^')])
    p.data('c',[dict(r,first_low=readings[r['first'],format(r['ell'],'g')]['lo'],
                  second_high=readings[r['second'],format(r['ell'],'g')]['hi']) for r in pairs])

    minima=[]
    for j,sch in enumerate(ORDER):
        row=single(req,scheme=sch)
        z,y0,y1=int(row['deferrable_min']),int(row['required_min']),int(table[-1][sch])
        assert not z and 0<y0<y1
        minima.append(dict(scheme=sch,required=y0,deferrable=z,joint=y1))
        d.plot([j,j],[y0,y1],color='#9DB5C2',lw=1.6,zorder=2)
        for y,k,co,mk in [(y0,-1,TEAL,'^'),(y1,1,PLUM,'s')]:
            point(d,j,y,co,mk,5.0)
            label(d,j+.141,y,str(y),co,8.7,b=True)
    cats(d,OLABS)
    axes(d,'Information in the comparator','Minimum failed paths',yt=[0,10,20,30,40],xr=(-.4,3.57),yr=(-.4,43))
    above(d,[sample('Required only',TEAL,'^'),sample('All requests',PLUM,'s')])
    p.data('d',minima)



    rows=by(select(cert('bounds'),scheme='MR',method='spectrum'),'b',int)
    attain=single(cert('attained'),method='spectrum',scheme='MR')
    peak=Fraction(attain['upper'])
    assert peak==max(Fraction(r['combined']) for r in rows)
    ab=np.arange(19)
    assert np.array_equal(col(rows,'b',int),ab)
    assert all(int(r['minimum'])==31 and int(r['m'])==18 for r in rows)
    handles=[]
    for j,(tag1,tag2,name,co,mk,style) in enumerate([
            ('count_only','ordinary','Count only',GREY,'o','--'),
            ('bound','combined','Both bounds',BLUE,'^','-')]):
        assert all(Fraction(r[tag2])==Fraction(sum(math.comb(int(r[tag1])+int(r['b']),k) for k in range(int(r['b'])+1)),2**(int(r[tag1])+int(r['b'])))for r in rows)
        x2=np.array([float(Fraction(v[tag2])) for v in rows])
        for ax,val in ((e,x2),):
            solid(ax,ab,val,co,style,lw=1.1,zorder=j+2)
            chosen=np.arange(1-j,19,2)
            if j:chosen=np.sort(np.r_[chosen,5])
            else:chosen=chosen[chosen!=5]
            dots(ax,ab[chosen],val[chosen],co,mk,open=not j,size=3.85,zorder=4)
        handles.append(key(name,co,mk,style,open=not j))
    ref(e,.025,INK,False,':',.95)
    e.set_yscale('log')
    e.set_yticks([.0001,.001,.01,.1],['0.0001','0.001','0.01','0.1'])
    e.yaxis.set_minor_locator(NullLocator())
    axes(e,'Predictor alone fails (paths)','Upper bound on paired tail',
         xt=[0,3,5,7,9,12,15,18],xr=(-.58,18.54),yr=(.000082,.122))
    label(e,int(attain['b']),.0102,format(float(peak),'.4f'),BLUE,8.45,b=True,ha='center')
    above(e,handles+[key('0.025',INK,None,':')],columnspacing=.73,handletextpad=.33,handlelength=1.22)
    p.data('e',[dict(b=r['b'],ordinary=float(Fraction(r['ordinary'])),combined=float(Fraction(r['combined'])),
            attains=int(int(r['b'])==int(attain['b']))) for r in rows])
    p.data('e_limits',rows)
    p.data('e_witness',[attain])
    p.finish()

if __name__=='__main__':
    main({'S147':subset_plot})

