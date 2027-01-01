from pathlib import Path
import argparse,math,sys
from fractions import Fraction as Q
from support_envelope import bound,midpoint,limits,upper,lower,TAGS
from phase_law import cosrad
from dyadic import D,C,U,raw,PI
from common import OUT,table,np,readrows,save_json,utc,digest
from phase_beam import transfer,maps,boundary
OMEGA=6*PI/13
CAP=D('.025')

def effective(P,eta,delta):
    a=OMEGA*delta
    if eta.a<0 or eta.b>P.a or delta.a<0 or not a.below(PI/2):
        raise ValueError('Require 0 <= eta < P and a relative phase below pi/2.')
    C=cosrad(a);S=cosrad(PI/2-a)
    if (P*C).b<=eta.a:return P
    E=eta*C+(P**2-eta**2).sqrt()*S
    if (P*C).a<=eta.b:return raw(E.a,P.b)
    return E
def margin(P,eta,b):

    assert b.b<P.a and eta.a>=0
    if eta.a>=b.b:return None
    assert eta.b<b.a
    left=Q(0);right=Q(1)
    assert effective(P,eta,D(right)).above(b)
    for j in range(62):
        q=(left+right)/2
        m=effective(P,eta,D(q))
        if m.above(b):right=q
        elif m.below(b):left=q
        else:


            l1,r1=left,q
            l2,r2=q,right
            for i in range(50):
                x=(l1+r1)/2
                if effective(P,eta,D(x)).below(lower(b)):l1=x
                else:r1=x
                y=(l2+r2)/2
                if effective(P,eta,D(y)).above(upper(b)):r2=y
                else:l2=y
            left,right=l1,r2
            break
    assert effective(P,eta,D(left)).below(b) and effective(P,eta,D(right)).above(b)
    return D(left,right)
def illustration(name,profile,delay,eta):
    w=6*np.pi/13.;P=midpoint(CAP);t=midpoint(delay)
    length=22.5 if name=='four'else midpoint(profile['worst_length_m'])
    f=3/13
    h=transfer(f,length);H=abs(h)
    b=.05/H;a=math.sqrt(P*P-b*b)



    M=1.05-1j*H*a
    old=maps(f)[0][:2,4:6];out=[];y=[]
    for sign in [-1,1]:
        r=(sign*b+1j*a)*h.conjugate()/H
        shifted=r*np.exp(sign*1j*w*t)
        x=np.linalg.solve(old,[M,r])
        c=boundary(f,length)[0][4:6]@x
        assert abs(abs(c)-(1.05+.05*sign))<1.e-10 and np.linalg.norm(x)<1
        y.append(shifted)
        out.append(dict(scope=name,ell_m=length,eta_MNm=eta,offset_ms=sign*t*1000,cap_MNm=P,
             M_real=M.real,M_imag=M.imag,R_real=r.real,R_imag=r.imag,norm=np.linalg.norm(x),
             wave_re=x[0].real,wave_im=x[0].imag,top_re=x[1].real,top_im=x[1].imag,
             computed_peak=abs(c),exact_peak='1' if sign<0 else '1.1'))
    assert abs(abs(y[0]-y[1])/2-float(eta))<1.e-10
    for k in range(2):
        r=.5*(y[0]+y[1])
        out[k].update(same_reading_real=r.real,same_reading_imag=r.imag,err_MNm=abs(y[k]-r))
    return out
def unit():
    g=np.random.default_rng(34504)
    hits=0;room=2.


    for j in range(200):
        v=complex(*g.normal(size=2));u=complex(*g.normal(size=2)) if j%2 else 0j
        p=abs(v)+abs(u)
        xs=np.linspace(0,2*np.pi,111)
        s=g.uniform(-1.,1.,size=len(xs))
        f=lambda x:(v*np.exp(2j*x)+u*np.exp(1j*x)).real/p
        er=abs(np.arcsin(np.clip(f(xs),-1.,1.))-np.arcsin(np.clip(f(xs+s),-1.,1.)))
        assert (er<=(2*abs(s)+1.e-10)).all()
        room=min(room,float((2*abs(s)-er).min()));hits+=len(xs)
    for eta,t in [('.005','0'),('0','.022'),('.002','.05'),('.004','.1'),('.002','1')]:
        h=effective(CAP,D(eta),D(t))
        q=min(np.pi/2,math.asin(float(eta)/.025)+float(t)*6*np.pi/13)
        assert abs(midpoint(h)-.025*np.sin(q))<1.e-12
    return dict(probes=hits,phase_slack=room)
def run(dest,trial):
    start=utc();root=dest/'calculations';out=root/'range'
    t=unit()
    data=bound(limits(root/'enclosure/bounds.csv'))
    changes=[];examples=[];grid=[]
    K=data['second_all']


    maxload=D('.898')*(D('1.05')**2+K**2*CAP**2).sqrt()+D('.794')*CAP
    assert maxload.below(1)
    for scope in ('four','all'):
        checks=[('complete',data['critical_'+scope+'_MNm'])]
        labels=['0','.003','.004','.0043','.0045','.0049','.005','.0053']
        if not trial:
            rows=readrows(out/'gains.csv')
            checks.extend((v['scheme'],D(v['stop_exclusive_MNm']))for v in rows if v['scope']==scope)
        for tag,threshold in checks:
            for lab in labels:
                d=margin(CAP,D(lab),threshold)
                a,b=('','')if d is None else (d*1000).decimal(9)
                row=dict(scope=scope,scheme=tag,cap_MNm='.025',eta_MNm=lab,
                      qualification='sharp' if tag=='complete'else 'sufficient',
                      positive_margin=int(d is not None),delta_ms_low=a,delta_ms_high=b)
                changes.append(row)
                if d is not None and tag=='complete':examples.extend(illustration(scope,data,d,lab))
            for j in range(31 if trial else 201):

                dt=D(Q(j,4000))
                ang=OMEGA*dt
                value=threshold*cosrad(ang)-(CAP**2-threshold**2).sqrt()*cosrad(PI/2-ang)
                grid.append(dict(scope=scope,scheme=tag,delta_ms=j/4,cap_MNm='.025',
                           eta_low_MNm=value.decimal(12)[0],eta_high_MNm=value.decimal(12)[1]))
    table(out/'timing.csv',changes);table(out/'timing_examples.csv',examples)
    table(out/'timing_grid.csv',grid)
    rec=dict(start=start,finish=utc(),trial=trial,input=digest(root/'enclosure/bounds.csv'),
           cap_MNm='.025',load_norm_upper=maxload.decimal()[1],
           thresholds=len(changes),examples=len(examples),**t)
    save_json(out/'clock_check.json',rec);print(rec)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--unit',action='store_true');p.add_argument('--trial',action='store_true')
    p.add_argument('--results',type=Path,default=OUT)
    args=p.parse_args()
    if args.unit:print(unit())
    else:run(args.results,args.trial)
