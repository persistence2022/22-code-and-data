from pathlib import Path
from functools import lru_cache
import sys,argparse,math
from fractions import Fraction as Q
from check_schedule import row,limits,inner,SCHEMES
from dyadic import C,D,PI,raw,U
from common import table,OUT,save_json,readrows,read_json,utc

def cosrad(q):
    assert abs(q).below(2)
    t=D(1);p=t
    for j in range(1,39):
        t=-t*(q**2)/((2*j)*(2*j-1))
        p+=t
    assert 2**78*U<math.factorial(78)
    return p+raw(-1,1)
def bands(root):
    comp=read_json(root/'sampling/certificates.json')
    assert not comp['trial']
    sols=comp['upper']
    gaps=['0']+[r['noise_MNm']for r in comp['lower']]
    data=[]
    for n in range(4,9):
        valid=[x for x in sols if x['n']==n]
        s=max(valid,key=lambda r:Q(r['threshold_eta_lower']))
        a=gaps[n-4];b=s['threshold_eta_lower']

        assert Q(a)<Q(b)
        data.append(dict(min_samples=n,start_inclusive_MNm=a,stop_exclusive_MNm=b,
             schedule=s['name'],tick_times_s=' '.join(map(str,s['seconds'])),
             minimum_scope='fixed schedules, reaction only, M exact'))
    return data
def thresholds(root):
    b=limits(root/'enclosure/bounds.csv')
    def h(f,ell):return b['f='+str(f),'magnitude_'+ell]
    main=h('3/13','22.5')
    assert h('3/13','30').below(main)
    for e in ('22.5','30'):assert (D(2).sqrt()*h('3/26',e)).below(h('3/13',e))
    width=D('.1')

    edge=width/(2*main)
    assert (D('1.05')*D('.898')+edge*D('.794')).below(1)
    rec=[]
    for p in range(2,31):
        m=PI/(2*p)
        a=cosrad(m);s=cosrad(PI/2-m)
        coeff=s/(4*a)
        top=main/a
        assumptions=[]
        for e in ['22.5','30']:
            assert h('3/26',e).below(coeff*main)
            assumptions.append(h('3/26',e)/(coeff*main))
        limit=width/(2*top)
        rec.append(dict(pairs=p,readings=p*2,axis_gap_rad=(PI/p).decimal()[1],
                   gain_low=top.decimal()[0],gain_high=top.decimal()[1],
                   threshold_low_MNm=limit.decimal()[0],threshold_high_MNm=limit.decimal()[1],
                   ratio_max=max(v.decimal()[1]for v in assumptions),grid_exact=(130%p==0)))


    v=D('.005')/cosrad(PI/6);fc=1-(2*PI/520)**2/2
    high=(D('1.05')+main*v)*fc
    other=D('1.05')-main*v
    assert high.above('1.1')and other.below(1)and (D('1.05')*D('.898')+v*D('.794')).below(1)
    report=dict(full_threshold_MNm=edge.decimal(),pair3_high_lower=high.decimal()[0],
              pair3_other_upper=other.decimal()[1],pairs=len(rec),continuous_threshold_open=True)
    return report,rec
def seven(root):



    b=limits(root/'enclosure/bounds.csv')
    ticks=list(range(0,445,74))
    digits=['0.097453','0.216531','0.902537','0.799578']
    vals=[D(k)for k in digits]
    readings=[abs(inner(row(3*t),vals))for t in ticks]
    assert all(v.below(1)for v in readings)
    u=(vals[0]**2+vals[1]**2).sqrt();v=(vals[2]**2+vals[3]**2).sqrt()
    fc=1-(2*PI/520)**2/2
    h=b['f=3/13','magnitude_22.5'];k=b['f=3/26','magnitude_22.5']
    e=D('.005')
    p=(D('1.05')+e*h*v)*fc-e*k*u
    q=D('1.05')-e*h*v+e*k*u
    cost=((D('.898')*D('1.05')+D('.794')*e*v)**2+(D('1.089')*e*u)**2).sqrt()
    assert p.above('1.102')and q.below('.998')and cost.below(1)
    return dict(ticks=ticks,uv=digits,max_noise_ratio=max(t.decimal()[1]for t in readings),
         high_lower=p.decimal()[0],other_upper=q.decimal()[1],norm_upper=cost.decimal()[1])
def run(dest):
    folder=Path(dest)/'calculations';out=folder/'sampling'
    rec,grid=thresholds(folder)
    table(out/'pair_law.csv',grid)
    table(out/'bands.csv',bands(folder))
    rec.update(uniform7=seven(folder),utc=utc())
    save_json(out/'barriers.json',rec)
    print(rec)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--results',type=Path,default=OUT)
    run(p.parse_args().results)

