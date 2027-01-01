from group import *
def rank_plot():
    p=Work('S146',500)
    axes0=p.layout(3,2,pad=(41,24,10,33))
    cases=p.read('attainment/cases.csv')
    outcomes=p.read('attainment/outcomes.csv')
    width=p.csv('localization/W/levels')
    n=len(outcomes)//2
    assert n==sum(int(r['highest'])for r in width)
    failures=sorted({(r['tag'],float(r['ell'])) for r in outcomes if int(r['target_found'])==0})
    assert len(failures)==3 and len(cases)==60
    for i,(tag,ell) in enumerate(failures):
        assert ell==30
        for j,(method,name,c,m,ls) in enumerate(MODES):
            a=axes0[2*i+j]
            letter=chr(97+2*i+j)
            meta=single(outcomes,tag=tag,ell=ell,method=method)
            rows=by(select(cases,tag=tag,ell=ell,method=method),'rank',int)
            threshold=int(meta['level_Nm'])/1e6
            level=single(width,tag=tag,ell=ell,highest=1)
            assert int(level['threshold_Nm'])==int(meta['level_Nm'])
            assert int(level['qualifying'])==int(meta['total'])
            assert [int(r['rank'])for r in rows]==list(range(1,11))
            rank=np.arange(1,11)
            predicted=col(rows,'predicted_excess_MNm')
            actual=col(rows,'target_excess_MNm')
            assert np.all(np.diff(predicted)<=0)
            assert np.allclose(predicted,col(rows,'prediction_MNm')-threshold,rtol=0,atol=1e-12)
            assert np.allclose(actual,col(rows,'target_Nm')/1.e6-threshold,rtol=0,atol=1e-12)
            assert int(meta['first'])==min(rank[actual>=0])
            assert (np.max(actual[:5])>=0)==int(meta['target_found'])
            assert (predicted[0]>=0)==int(meta['forecast_reaches'])
            assert np.array_equal(actual>=0,col(rows,'attained',int))
            assert np.array_equal(rank<=5,col(rows,'top_five',int))
            p.data(letter,rows)
            p.data(letter+'_request',[meta])
            band(a,.5,5.5,'#EAF1F6',True)
            ref(a,0,INK,False,'-',.86)
            ref(a,5.5,GREY,True,':',.73)

            solid(a,rank,predicted,c,ls,lw=1.13,zorder=2.6)
            dots(a,rank[actual<0],actual[actual<0],GREY,'o',open=True,size=4.05,zorder=4)
            dots(a,rank[actual>=0],actual[actual>=0],TEAL,'D',size=4.8,zorder=4)
            items=[key(name,c,None,ls),sample('Below',GREY,'o',True),sample('Attained',TEAL,'D')]
            above(a,items,x=.51,columnspacing=1.02,fontsize=8.35,handletextpad=.34,handlelength=1.55)
            limits=[(-9.8,2.89),(-6.94,1.85),(-12.8,2.92)][i]
            ticks=[[-8,-6,-4,-2,0,2],[-6,-4,-2,0,1],[-12,-9,-6,-3,0]][i]
            axes(a,'Time rank for W'+tag[-3:]+' (%g MN m)'%threshold,'Magnitude − level (MN m)',xt=list(rank),yt=ticks,xr=(.5,10.5),yr=limits)
            if letter=='c':
                assert -.1<actual[1]<0
                a.plot([2,2,2.45],[.18,.99,.99],color=GREY,lw=.63)
                note(a,.212,.903,'−'+format(-actual[1]*1000,'.2f')+' kN m',GREY,b=True)
    p.finish()
if __name__=='__main__':main({'S146':rank_plot})

