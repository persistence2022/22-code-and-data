from group import *
import zipfile
def native(p,case):
    curves=[]
    for i,(path,part)in enumerate([('prospective','L10_both/'),('extensions/interior',''),('prospective','L22p5_both/')]):
        archive=INPUTS/path/'evaluation'/(case+('_L16p25_both'if i==1 else '')+'.zip')
        key='inputs/'+archive.relative_to(INPUTS).as_posix()
        if key not in p.sources:p.sources[key]={'location':key,'sha256':digest(archive)}
        with zipfile.ZipFile(archive)as z,z.open(part+'sim.out')as b:
            for _ in range(6):next(b)
            labels=next(b).decode('ascii').split()
            units=next(b).decode('ascii').split()
            idx=labels.index('M1N1MKye')
            assert (labels[0],units[0],units[idx])==('Time','(s)','(N*m)')
            data=np.loadtxt(b,dtype=float,usecols=[0,idx])
        assert data.shape==(160001,2)and np.isfinite(data).all()
        assert np.array_equal(data[:,0],np.arange(len(data))/400)
        y=data[48000:156001,1];curves.append(y)
    left,mid,right=curves
    mix=(left+right)/2
    upper=(abs(left)+abs(right))/2
    return [left,mid,right,mix,upper]
def make(p,case,reports):
    arr=native(p,case)
    y=np.array(arr)
    index=abs(y).argmax(1);v=abs(y).max(1)
    r=single(reports,tag=case,reference='native')
    assert tuple(v)==tuple(float(r[k+'_Nm'])for k in ['left','target','right','history_mix','common'])
    assert int(r['target_ties'])==int(r['mix_ties'])==1

    assert index[3]==index[4]and v[3]==v[4]
    assert np.all(abs(y[:3])<=v[:3,None])
    assert 2*float(r['alignment_loss_Nm'])==v[0]+v[2]-2*v[4]
    assert float(r['held_Nm'])==abs(y[1,index[3]])-v[3]
    assert float(r['gain_Nm'])==v[1]-abs(y[1,index[3]])
    return y/1.e6,index,v/1.e6

def midway():
    p=Work('S140',516.)
    panels=p.layout(3,2,pad=(43,23,9,35))
    reference=p.csv('Z/interior/decomposition')
    common=[r for r in select(p.csv('Z/interior/sets'),reference='three')if r['forbidden']]
    lost_high=single(common,lost_direction=1)
    lost_defer=single(common,lost_defer=1)
    assert len(common)==2 and lost_high['tag']=='zt070'and lost_defer['tag']=='zt045'
    for j,(chosen,level)in enumerate([(lost_high,230.),(lost_defer,218.5)]):
        tag=chosen['tag'];a,b,c=panels[j::2]
        y,ix,v=make(p,tag,reference)

        xpos=np.arange(3)
        ref(a,level,GOLD,ls='-.',lw=.94)
        rows=select(reference,tag=tag);assert len(rows)==3
        handles=[]
        for k,(r,name,cc,m) in enumerate([('standard','Standard',GREY,'D'),('refined','Refined',BLUE,'o'),('native','Dense',TEAL,'^')]):
            row=single(rows,reference=r)
            data=[float(row[k0+'_Nm'])/1.e6 for k0 in ['left','target','right']]
            xx=xpos+off(k,3,.095)
            dots(a,xx,data,cc,m,k==0,4.53)
            handles.append(sample(name,cc,m,k==0))
        above(a,handles,columnspacing=.89,handletextpad=.29,handlelength=.98)
        cats(a,['10','16.25','22.5'])
        a.set_xlabel('Z'+tag[-3:]+'    Equivalent length (m)')
        a.set_ylabel('Section peak (MN m)');nice(a,5);fix_ticks(a)
        p.data('ab'[j],rows);p.data('ab'[j]+'_actions',[chosen])

        r0=[]
        order=[0,2,3,1];names=['Left','Right','Mix','Target']
        for h0,z in enumerate(order):
            k=ix[z]
            u=.5*(v[0]-abs(y[0,k]));w=.5*(v[2]-abs(y[2,k]))
            assert abs((u+w)-((v[0]+v[2])*.5-y[4,k]))<1.e-12
            row=dict(tag=tag,at=names[h0],k=int(k),time=120.+k/400.,left=y[0,k],target=y[1,k],right=y[2,k],
                          mix=y[3,k],left_loss=u,right_loss=w,loss=u+w)
            r0.append(row)
            b.bar(h0,u,.60,facecolor=PALE,edgecolor=BLUE,lw=.77,zorder=3)
            b.bar(h0,w,.60,bottom=u,facecolor=RED,edgecolor=RED,lw=.77,zorder=3)
        m0=col(r0,'loss');assert m0.argmin()==2
        assert abs(m0[2]-float(single(rows,reference='native')['alignment_loss_Nm'])/1.e6)<1.e-10
        b.set_ylim(0,max(m0)*1.18)
        for k,yl in enumerate(m0):label(b,k,yl+.065*max(m0),'%.4f'%yl,INK,8.05,'center')
        above(b,[swatch('10 m',PALE,BLUE),swatch('22.5 m',RED,RED)])
        xlabels(b,['%.4f'%t0 for t0 in col(r0,'time')])
        b.set_xlim(-.54,3.54);b.set_xlabel('Candidate instant (s)');b.set_ylabel('Joint loss (MN m)')
        nice(b,5,integer=True);fix_ticks(b)
        p.data('cd'[j],r0)

        ref(c,level,GOLD,ls='-.',lw=.94)
        ids=np.arange(ix[3]-24,ix[3]+41)
        mid=abs(y[1,ids]);mixed=abs(y[3,ids])
        time=2.5*(ids-ix[3])
        for curve0,hue0,mk,lt,at in [(mixed,PLUM,'D','--',3),(mid,INK,'o','-',1)]:
            solid(c,time,curve0,hue0,lt,lw=1.16)
            point(c,2.5*(ix[at]-ix[3]),v[at],hue0,mk,4.6,at==3,mew=.93)
        ticks=ids%20==0
        dots(c,time[ticks],mixed[ticks],GREY,'s',True,4.06,mew=.82)
        axes(c,'Time from mixed peak (ms)','Magnitude (MN m)',xr=(time[0]-2,time[-1]+2),xt=[-50,0,50,100])
        above(c,[key('Mix',PLUM,'D','--',open=True),key('Target',INK,'o','-'),sample('Mix at 50 ms',GREY,'s',True)],columnspacing=.87,handletextpad=.34,handlelength=1.33)
        low=min(min(mid),min(mixed));high=max(level,max(mixed),max(mid))
        c.set_ylim(low-.075*(high-low),high+.097*(high-low));nice(c,5);fix_ticks(c)
        sampled=max(abs(y[3,::20]))
        assert abs(sampled-1.e-6*float(single(rows,reference='refined')['history_mix_Nm']))<1.e-9
        note(c,.495,.196,'Mix at 2.5 ms    %.4f'%v[3],PLUM,8.2,'center')
        note(c,.495,.086,'Mix at 50 ms    %.4f'%sampled,GREY,8.2,'center')
        p.data('ef'[j],[dict(tag=tag,tick=k,time_s=120+k/400.,ms=t,left=y[0,k],right=y[2,k],target=y[1,k],mixed=y[3,k],
                    retained_50_ms=int(k%20==0),screen_MNm=level)for t,k in zip(time,ids)])
    p.finish()
if __name__=='__main__':main({'S140':midway})

