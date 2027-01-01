from pathlib import Path
import argparse,math
from functools import lru_cache
from fractions import Fraction as F
from dyadic import D,C,PI,U,raw
from support_envelope import bound,TAGS,LENGTHS,physical,midpoint
from check_schedule import cs,limits
from common import OUT,np,digest,save_json,utc,table
from phase_beam import transfer
from scipy.optimize import brentq

N=520
GAMMA=1-2*(PI/N)**2
def project(be):


    h=bound(be);g,k=map(lambda t:abs(physical(be,t,'22.5')),TAGS)
    a=D('.05')/GAMMA
    m=a
    u=a/g;v=a/k
    assert u.below('.701')and v.below('.00576')
    vals=[]
    for t in TAGS:
        vals.extend(be['f='+t,'inverse_'+ch]for ch in ('M','R'))
    delta=((vals[0]*m+vals[1]*u)**2+(vals[2]*m+vals[3]*v)**2).sqrt()
    assert delta.below('.84')
    out=[]
    for ell in LENGTHS:
        top=[]
        for f in TAGS:
            M,R=[C(*[be['f='+f,'top_'+tag+'_MNm_'+part]for part in ('Re','Im')])for tag in ['M','R']]
            top.append(abs(M+physical(be,f,ell)*R))
        assert top[0].above(3)and top[1].above(10)
        centre=((a/top[0])**2+((1+a)/top[1])**2).sqrt()
        assert (delta+centre).below(1)
        out.append(dict(length_m=ell,first_thrust_min=top[0].decimal()[0],second_thrust_min=top[1].decimal()[0],
          section_both_max=m.decimal()[1],first_reaction_max=u.decimal()[1],second_reaction_max=v.decimal()[1],
          half_difference_max=delta.decimal()[1],centre_max=centre.decimal()[1],total_max=(delta+centre).decimal()[1]))
    return out
def kernel(h,k,n):
    a,b=h
    c,s=cs(k,n);d,t=cs(2*k,n)
    return 2*(a.x*c-a.y*s+b.x*d-b.y*t)
def primitive(h,k,n):
    a,b=h
    c,s=cs(k,n);d,t=cs(2*k,n)
    return 2*(a.x*s+a.y*c)+b.x*t+b.y*d
def level(z):
    if z.b<0:return -1
    if z.a>0:return 1
    return 0
def integral(h):


    Z=2**28
    a,b=h
    fn=lambda x:2*((midpoint(a.x)*np.cos(x)-midpoint(a.y)*np.sin(x))+
                    (midpoint(b.x)*np.cos(2*x)-midpoint(b.y)*np.sin(2*x)))
    grid=np.linspace(0,2*np.pi,257)
    flip=np.flatnonzero(fn(grid[1:])*fn(grid[:-1])<0)
    assert len(flip)==4
    roots=[];values=[]
    slope=2*(abs(a)+2*abs(b))
    for j in flip:
        x=brentq(fn,grid[j],grid[j+1])
        t=round(x*Z/(2*np.pi))
        for w in [1,2,4,8,16,32,64]:
            z1=kernel(h,t-w,Z);z2=kernel(h,t+w,Z)
            if level(z1)*level(z2)==-1:break
        else:raise ArithmeticError('No sign bracket')
        assert 0<t-w<t+w<Z and (not roots or roots[-1]['last']<t-w)
        r=(slope*(2*PI*w/Z)**2/2).b
        v=primitive(h,t,Z)+raw(-r,r)
        roots.append(dict(first=t-w,last=t+w,n=Z,left_sign=level(z1),right_sign=level(z2),
             first_l= z1.decimal()[0],first_u=z1.decimal()[1],last_l=z2.decimal()[0],last_u=z2.decimal()[1],
             antiderivative_l=v.decimal()[0],antiderivative_u=v.decimal()[1]))
        values.append(v)
    ans=sum(abs(x-y)for x,y in zip(values,values[1:]+values[:1]))/(2*PI)
    assert ans.above(4*abs(b)/PI)and ans.width()<1e-7


    from scipy.integrate import quad
    points=[np.pi*(r['first']+r['last'])/Z for r in roots]
    val,est=quad(lambda x:abs(float(fn(x))),0,2*np.pi,epsabs=1e-12,epsrel=1e-13,points=points)
    assert abs(val/(2*np.pi)-midpoint(ans))<1e-9
    return ans,roots,val/(2*np.pi),est/(2*np.pi)
def projection_tables(be):
    full=[];knots=[];values=[];other=[];gains={}
    for ell in LENGTHS:
        h=[physical(be,f,ell)for f in TAGS]
        cont,u,num,est=integral(h)
        knots.extend(dict(length_m=ell,**v)for v in u)
        data=[kernel(h,j,N)for j in range(N)]
        for j,z in enumerate(data):
            values.append(dict(length_m=ell,phase=j,first=z.decimal()[0],last=z.decimal()[1]))
        grid=sum(map(abs,data))/N
        gains[ell]=(cont,grid)
        a,b=h
        for scope,t in [('circle',cont),('grid',grid)]:
            row=dict(length_m=ell,target=scope,lower=t.decimal()[0],upper=t.decimal()[1],
               floating_check=num if scope=='circle'else sum(abs(midpoint(z))for z in data)/N,
               quadrature_estimate=est if scope=='circle'else'',
               eta_exact_M_low=(D('.05')/t).decimal()[0],eta_exact_M_high=(D('.05')/t).decimal()[1],
               eta_noisy_M_low=(D('.045')/t).decimal()[0],eta_noisy_M_high=(D('.045')/t).decimal()[1],
               eta_equal_low=(D('.05')/(t+1)).decimal()[0],eta_equal_high=(D('.05')/(t+1)).decimal()[1],
               mixed_clock_lower=(GAMMA*cont).decimal()[0])
            full.append(row)
        for n in [5,8,10,13,20,26,40,52,65,104,130,260,520]:
            p=N//n
            r=[sum(abs(data[(j+k*p)%N])for k in range(n))/n for j in range(p)]
            peak=raw(max(v.a for v in r),max(v.b for v in r))
            assert not peak.b<grid.a
            if n==520:assert peak.contains(grid)or grid.contains(peak)
            other.append(dict(length_m=ell,n=n,period=p,lower=peak.decimal()[0],upper=peak.decimal()[1],
                argmax_candidate=max(range(p),key=lambda j:midpoint(r[j])),
                circle_ceiling=(peak/GAMMA).decimal()[1],
                diameter_exact_M=(D('.01')*peak).decimal()[0]))
    c,g=gains['22.5']
    assert (GAMMA*c).above(11)and g.above(11)
    for ell,(p,q)in gains.items():
        if ell!='22.5':
            assert p.b<c.a and q.b<g.a
    return full,knots,values,other
def design(t):
    return np.stack([np.cos(t),-np.sin(t),np.cos(2*t),-np.sin(2*t)],axis=-1)
def response(h,t):
    z=np.exp(1j*t[...,None]*np.array([1,2]))*np.array(h)
    return np.stack([z[...,0].real,-z[...,0].imag,z[...,1].real,-z[...,1].imag],axis=-1)
def avg_control(trial):


    rng=np.random.default_rng(27121726)
    x=np.arange(N)*2*np.pi/N
    out=[]
    for n in ([5,9,26]if trial else[4,5,8,11,13,20,26,52,104]):
        for run in range(2 if trial else 12):
            if run%2:t=rng.choice(N,n,replace=False)*2*np.pi/N
            else:t=rng.random(n)*2*np.pi
            A=design(t)
            if np.linalg.matrix_rank(A)!=4 or np.linalg.cond(A)>1e4:
                raise ArithmeticError('Archive rank')
            base=np.linalg.pinv(A)
            for w in (0.,.1,2.):
                shift=rng.standard_normal((4,n))/np.sqrt(n)
                B=base+w*(shift-(shift@A)@base)
                left=np.linalg.norm(B@A-np.eye(4))
                assert left<1e-9
                for ell in ([22.5]if trial else[7.5,10,22.5,30]):
                    h=[transfer(f,ell)for f in (3/26,3/13)]
                    target=2*response(h,x)[:,[0,2]].sum(axis=1)
                    signals=np.einsum('ijk,kj->i',response(h,x[:,None]+t[None,:]),B)
                    a=np.max(abs(target-signals))
                    threshold=np.mean(abs(target))
                    upper=np.abs(response(h,x)@B).sum(axis=1).max()
                    assert a<1.e-8
                    if run%2:assert upper+1e-10>=threshold
                    out.append(dict(n=n,run=run,irregular_grid=int(run%2==1),scale=w,length_m=ell,
                        inverse_residual=left,trace_residual=a,discrete_control=threshold,clock_value=upper))
    return out
def unit():
    t=np.arange(26)*np.pi*2/26;A=design(t)
    assert np.max(abs((2/26)*A.T@A-np.eye(4)))<1.e-14
    h=[1+2j,.4-.1j]
    a=response(h,t)@A.T
    b=sum(np.real(w*np.exp(1j*(i+1)*(t[:,None]-t[None,:])))for i,w in enumerate(h))
    assert np.max(abs(a-b))<1.e-14
    for j in range(26):
        assert abs(midpoint(kernel([C(1,2),C(F('0.4'),F('-0.1'))],4*j,26*4))-2*b[j,0])<1.e-14
    assert level(D(-1))==-1 and level(D(1))==1 and level(D(-1,1))==0
    return dict(basis=int(A.size),kernel=int(a.size),signs=3)
def main(root,trial):
    dest=root/'calculations/reduction'
    dest.mkdir(parents=True,exist_ok=True)
    source=root/'calculations/enclosure/bounds.csv'
    rec=dict(start=utc(),unit=unit(),trial=trial,beam=digest(source))
    be=limits(source)
    cost=project(be)
    summary,knots,curves,weights=projection_tables(be)
    control=avg_control(trial)
    for k,data in zip(('feasible','levels','roots','kernel','uniform','averaging'),
                      (cost,summary,knots,curves,weights,control)):
        table(dest/(k+'.csv'),data)
    rec.update(end=utc(),bounds=len(summary),corner_count=len(knots),
        transfer_checks=len(control),max_trace_error=max(q['trace_residual']for q in control),
        max_cost=max(float(q['total_max'])for q in cost))
    save_json(dest/'compression.json',rec)
    print(rec)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser()
    p.add_argument('--unit',action='store_true');p.add_argument('--trial',action='store_true')
    p.add_argument('--results',type=Path,default=OUT)
    a=p.parse_args()
    if a.unit:print(unit())
    else:main(a.results,a.trial)

