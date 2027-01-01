from panel import *
def branches():
    p=Work('S141',349)
    ax=p.layout(pad=(43,24,10,32))
    grid=select(p.csv('regions/grid'),family='P4')
    cells=select(p.csv('regions/cells'),family='P4',cell='point')
    bands=select(p.csv('regions/components'),family='P4')
    switches=select(p.csv('regions/switch'),family='P4')
    proof=select(p.csv('regions/widths'),family='P4')
    data=[(9.97,11.235,[10,10.3,10.6,10.9,11.2],[.8,.9,1.,1.1,1.2],(.783,1.218),[0,.05,.1,.15,.2]),
          (20.96,23.64,[21,21.5,22,22.5,23,23.5],[.7,.8,.9,1.,1.1,1.2,1.3,1.4],(.676,1.437),[0,.1,.2,.3,.4])]
    for j,(s,t,v,yy,yl,gg) in enumerate(data):
        l,r=ax[j],ax[2+j]
        a=single(switches,branch=j+1)
        at=float(a['balance_m']);sub=select(proof,branch=j+1)
        for label0,val in [('balance_m',at),('width_MNm',float(a['critical_MNm']))]:
            target=single(sub,quantity=label0)
            assert float(target['lower'])<=val<=float(target['upper'])
        xl=float(a['from_m']);xr=float(a['to_m'])
        table0=[]
        def add(x,hi,lo,what):
            if s<=x<=t:
                spans=int(xl<=x<=xr)
                table0.append(dict(ell_m=x,positive_MNm=hi,negative_MNm=lo,source=what,spans=spans,
                          larger_MNm=max(hi-1,1-lo)if spans else '',smaller_MNm=min(hi-1,1-lo)if spans else ''))
        for g in grid:add(float(g['ell_m']),float(g['positive_MNm']),float(g['negative_MNm']),'scan')
        for c in cells:add(float(c['sample_m']),float(c['positive_MNm']),float(c['negative_MNm']),'boundary')
        add(at,float(a['positive_MNm']),float(a['negative_MNm']),'balance')
        q=by(table0,'ell_m')
        zone(l)
        for k,(colour,m,ls) in zip(['positive_MNm','negative_MNm'],DUAL):
            solid(l,col(q,'ell_m'),col(q,k),colour,ls,lw=1.28)
        for u in (xl,xr):
            point(l,u,1.,INK,'o',4.0,True,zorder=6)
        axes(l,'Equivalent length (m)','Peak moment (MN m)',xr=(s,t),yr=yl);standard(l,v,yy)
        above(l,[key('Positive',PLUM),key('Negative',TEAL,None,'--'),swatch('Band',LIGHT,BORDER)],handlelength=1.42,columnspacing=.94)
        bars=[k for k in bands if k['condition']=='conflict' and float(k['from_m'])>=s and float(k['to_m'])<=t]
        assert len(bars)==2-j
        u=[k for k in q if k['spans']]
        assert float(u[0]['ell_m'])==xl and float(u[-1]['ell_m'])==xr
        for b in bars:band(r,float(b['from_m']),float(b['to_m']),'#F6EBE6',True)
        ref(r,.1,INK,False,':',1.)
        for k,colour,ls in [('larger_MNm',BLUE,'-'),('smaller_MNm','#974b12','--')]:
            xs=col(u,'ell_m');z=col(u,k)
            assert z.min()>-1e-9 and z.max()<=gg[-1]
            solid(r,xs,z,colour,ls,lw=1.13)
        point(r,at,float(a['critical_MNm']),INK,'D',4.3,True,zorder=6)
        axes(r,'Equivalent length (m)','Distance from screen (MN m)',xr=(s,t),yr=(-gg[-1]*.035,gg[-1]*1.036))
        standard(r,v,gg)
        above(r,[key('Larger',BLUE),key('Smaller','#974b12',None,'--'),swatch('Conflict','#F6EBE6',BORDER)],handlelength=1.35,columnspacing=1.0)
        p.data('ab'[j],q);p.data('cd'[j],u);p.data('cd'[j]+'_regions',bars)
        p.data('cd'[j]+'_proof',sub)
    p.finish()
if __name__=='__main__':main({'S141':branches})
