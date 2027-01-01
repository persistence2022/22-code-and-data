import sys,math,argparse
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path
from dyadic import D,C,PI,U,BITS,raw,hyp,exponential,test as dyadic_tests
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'src'))
from common import table,save_json,utc,OUT
SPAN=20
B=210000*PI*(D(6)**4-D('5.88')**4)/64
F1=Q(3,26)
F2=Q(3,13)

POLES=[D('0.26545533859190','0.26545533859230'),
       D('2.14914697378680','2.14914697378740')]

def product(x,y):
    a=[D(0)]*(len(x)+len(y)-1)
    for j,r in enumerate(x):
        for k,s in enumerate(y):a[j+k]=a[j+k]+r*s
    return a
def disk_upper(p):
    t=sum(q.mag()*(2**j)for j,q in enumerate(p))
    return raw(t,t)
@lru_cache(None)
def material(start,step):
    if start<30:d=[D(6)];t=[D('.06')]
    else:
        f=D(start-30)/D('77.6');fp=D(step)/D('77.6')
        d=[6-3*f,-3*fp];t=[D('.027')-D('.008')*f,-D('.008')*fp]
    mid=[x-y for x,y in zip(d,t)]
    inside=[x-2*y for x,y in zip(d,t)]
    area=product(t,mid)
    rho=[8500*PI*a/1000000 for a in area]
    if start<20:rho[0]=rho[0]+1025*9*PI/1000000
    factor=[x+y for x,y in zip(product(d,d),product(inside,inside))]
    stiff=[210000*PI*k/(16*B)for k in product(area,factor)]

    lower=stiff[0]-2*disk_upper(stiff[1:])
    assert lower.above('.02')
    return rho,stiff,lower

def wave_number(omega,q):

    from scipy.optimize import brentq
    z0=float(q)*2*math.pi
    x=brentq(lambda v:9.80665*v*math.tanh(20*v)-z0*z0,0.,1.,xtol=1.e-15)
    def dispersion(k):
        s,c=hyp(20*k)
        return D('9.80665')*k*s-omega**2*c
    z=Q(str(x));d=Q(1,10**14)
    left,right=D(z-d),D(z+d)
    assert dispersion(left).below(0) and dispersion(right).above(0)
    return D(z-d,z+d)
def modesettings(freq,mode):
    omega=2*PI*freq
    if mode:return C(1),C(-(omega**2)),None,None
    w1,w2=[2*PI*f for f in POLES]
    beta=D('.02')/(w1+w2);alpha=beta*w1*w2
    mod=C(1,omega*beta)
    inertia=C(-(omega**2),omega*alpha)
    k=wave_number(omega,freq)
    amp=D('.25')*1025*18*PI*omega**2/(1000000*hyp(20*k)[0])
    return mod,inertia,k,amp

def advance(Y,z,step,mod,mass,k,amp,n,wavecol):

    rho,st,lo=material(z,step)
    h=D(step);a=h/SPAN
    d=mass*(a*SPAN**4/B)
    v=[d*r for r in rho]
    assert mod.x.contains(1) and mod.x.a>=U

    tmax=max(a.b,(a/lo).b,(raw(d.mag(),d.mag())*disk_upper(rho)).b)
    maxA=raw(tmax,tmax)
    maxF=D(0)
    wet=wavecol>=0 and z<20
    if wet:
        maxF=h*SPAN*amp*exponential(k*(D(z)+2*h))
        si,cs=hyp(k*D(z))
        wave0=k*h
        wave=C(0,-SPAN*h*amp)

    top=max(x.mag()for row in Y for x in row)
    cap=(raw(top,top)+2*maxF)*exponential(2*maxA)
    rad=(cap/(2**n)).b
    err=raw(-rad,rad)
    pad=C(err,err)
    nr=len(Y)
    acc=[row.copy()for row in Y]
    modinv=a/mod
    stinv=st[0].inv()
    history=[Y]
    for j in range(n):
        buf=[]
        for c,(u,r,m,s) in enumerate(history[-1]):
            dtheta=modinv*m
            for i in range(1,min(j+1,len(st))):
                dtheta-=history[-i][c][1]*(j+1-i)*st[i]
            shear=v[0]*u
            for i in range(1,min(j+1,len(v))):
                shear+=v[i]*history[-1-i][c][0]
            if wet and c==wavecol:shear+=wave*cs
            vec=[a*r/(j+1),stinv*dtheta/(j+1),-a*s/(j+1),shear/(j+1)]
            for i,val in enumerate(vec):acc[c][i]+=val
            buf.append(vec)
        if wet:si,cs=cs*wave0/(j+1),si*wave0/(j+1)
        history.append(buf)
    return [[x+pad for x in row]for row in acc],(rad,tmax)
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def solve2(a,b,v):
    den=det(a,b)
    return [det(v,b)/den,det(a,v)/den]
def integrate(freq,mode=False,n=96,refine=1):

    kmod,mass,k,amp=modesettings(freq,mode)
    Y=[[C(0),C(0),C(1),C(0)],[C(0),C(0),C(0),C(1)]]
    if not mode:Y.extend([[C(),C(1),C(),C()],[C()for _ in range(4)],[C()for _ in range(4)]])
    top=0;tmax=0
    for start,end,count in [(0,10,5),(10,20,5),(20,30,5),(30,Q('107.6'),40)]:
        step=Q(end-start,count*refine)
        for i in range(count*refine):
            z=start+i*step
            Y,(r,m)=advance(Y,z,step,kmod,mass,k,amp,n,-1 if mode else 3)
            top=max(top,r);tmax=max(tmax,m)
        if end==10:cut=[p[2]for p in Y]
    tail=[]
    for j,(u,r,m,s)in enumerate(Y):
        d=mass*D('.350')*(SPAN*SPAN/B)*(u+D('2.4')/SPAN*r)
        tail.append([s+SPAN*d-(D('.025')*SPAN if j==4 else 0),m+D('2.4')*d])
    residual=dict(max_tail=raw(top,top),max_Anorm=raw(tmax,tmax))
    if mode:
        den=det(*tail)
        assert den.y.contains(0)
        return den.x,residual

    mv=[solve2(tail[0],tail[1],[-x for x in t]) for t in tail[2:]]
    mech=[cut[j+2]+cut[0]*a+cut[1]*b for j,(a,b)in enumerate(mv)]
    old=[[mech[j],mv[j][0]] for j in (1,2)]
    columns=[solve2(*old,[C(1),C()]),solve2(*old,[C(),C(1)])]
    amp=[sum((y.mod2()for y in col),D(0)).sqrt()for col in columns]

    H=[mech[0]/(D(SPAN)/ell-mv[0][0])for ell in (D('7.5'),D(10),D('22.5'),D(30))]
    return old,H,amp,residual

def add(rows,topic,key,x):
    if type(x)is C:
        add(rows,topic,key+'_Re',x.x)
        add(rows,topic,key+'_Im',x.y)
        return
    x=x if type(x)is D else D(x)
    lo,hi=x.decimal(30)
    assert D(lo,hi).contains(x)
    rows.append(dict(topic=topic,quantity=key,lower=lo,upper=hi,
                     dyadic_lower=x.a,dyadic_upper=x.b,power=bits()))
def bits():return BITS
def proof(data,rows):

    m=D('.995');r=D('.110')
    g0=D('.0423');g1=D('.1101')
    fc=1-(2*PI/520)**2/2
    assert (r/(3*D(3).sqrt()/2)).above(g0) and (r/fc).below(g1)
    assert (m*fc).above('.99')
    add(rows,'normalization','sample_cosine_lower',fc)
    add(rows,'normalization','harmonic_lower_formula',r/(3*D(3).sqrt()/2))
    add(rows,'normalization','harmonic_upper_formula',r/fc)
    add(rows,'normalization','used_lower',g0)
    add(rows,'normalization','used_upper',g1)
    low_h,low_a=data[F1][1:3]
    hi_h,hi_a=data[F2][1:3]
    assert hi_a[0].below('.898') and hi_a[1].below('.794') and low_a[1].below('1.089')
    normhi=[];minhi=[];maxlo=[]
    for j,g in enumerate([g0,g1]):

        lim=((D('.898')*m+D('.794')*g)**2+D('1.089')**2*(2*r*r-g*g)).sqrt()
        assert lim.below('.989')
        add(rows,'realization','norm_endpoint_'+str(j),lim);normhi.append(lim)
    p=[D('5.20'),D('2.75')]
    J=[[z.x,-z.y]for z in hi_h[2:]]
    plus=[]
    for sign in [1,-1]:
        u,v=solve2([J[0][0],J[1][0]],[J[0][1],J[1][1]],[p[0],p[1]*sign])
        rad=(u**2+v**2).sqrt()
        assert rad.below('.990')
        add(rows,'projection','rectangle_'+str(sign),rad);plus.append(rad)
    for j,(k,q) in enumerate([(D('.072'),D('8.70')),(D('.098'),D('3.97'))]):
        lab=['22.5','30'][j]
        assert abs(low_h[j+2]).below(k) and abs(hi_h[j+2]).below(q)
        assert q.above(p[j])
        for key,x in [('p',p[j]),('h1_limit',k),('h2_limit',q)]:add(rows,'decision_'+lab,key,x)
        for i,g in enumerate([g0,g1]):
            lo=(m*m-2*m*p[j]*g+(q*g)**2).sqrt()+2*k*g
            hi=(m+p[j]*g)*fc-2*k*g
            assert hi.above('1.1029') and lo.below('.8953')
            add(rows,'decision_'+lab,'upper_low_'+str(i),lo);maxlo.append(lo)
            add(rows,'decision_'+lab,'lower_high_'+str(i),hi);minhi.append(hi)

    single=[]
    for sign in [1,-1]:
        x=abs(m+hi_h[2]*C(0,r*sign))
        lo=x*fc
        if sign==1:assert lo.above('1.90')
        else:assert x.below('.45')
        add(rows,'single_tone','continuous_'+str(sign),x)
        add(rows,'single_tone','clock_lower_'+str(sign),lo)
        assert (D('.898')*m+D('.794')*r).below(1)
        single.append(x)
    def upper(seq):return max(seq,key=lambda v:v.b).decimal()[1]
    def lower(seq):return min(seq,key=lambda v:v.a).decimal()[0]
    return dict(action='forced high and forced low at one of the two lengths',
                norm_upper=upper(normhi),rectangle_upper=upper(plus),
                high_lower_MNm=lower(minhi),low_upper_MNm=upper(maxlo),
                single_plus_lower_MNm=lower(single[:1]),single_minus_upper_MNm=upper(single[1:]))
def run(dest,trial=False,extended=False):
    assert __debug__
    folder=Path(dest)/'calculations/enclosure'
    if extended:folder=folder/'step_check'
    q=dict(start=utc(),directed=dyadic_tests(),trial=trial)
    rows=[]
    n=80 if trial else (112 if extended else 96)
    mesh=2 if extended else 1
    q.update(order=n,steps=55*mesh)
    for label,x in [('pi',PI),('EI_MNm2',B)]:add(rows,'constants',label,x)
    for j,box in enumerate(POLES):
        name='mode_'+str(j+1)
        y=[]
        for tag,u in zip(['left','right'],[box.a,box.b]):
            detv,res=integrate(raw(u,u),True,n,mesh)
            y.append(detv)
            add(rows,name,'f_Hz_'+tag,raw(u,u));add(rows,name,'det_'+tag,detv)
        assert (y[0]*y[1]).below(0)
        print(name,y)
    data={}
    for f in [F1,F2]:
        old,H,a,rest=integrate(f,n=n,refine=mesh)
        tag='f='+str(f)
        for i,name in enumerate(['wave','top']):
            add(rows,tag,name+'_M_MNm',old[i][0])
            add(rows,tag,name+'_R_MNm',old[i][1])
        for i,ell in enumerate(['7.5','10','22.5','30']):
            add(rows,tag,'transfer_'+ell,H[i])
            add(rows,tag,'magnitude_'+ell,abs(H[i]))
        for j,name in enumerate(['inverse_M','inverse_R']):add(rows,tag,name,a[j])
        for name,x in rest.items():add(rows,tag,name,x)
        data[f]=(old,H,a)
        print('Enclosed',f,H[2:],a)
    q.update(proof(data,rows))
    table(folder/'bounds.csv',rows)
    q.update(finish=utc(),quantities=len(rows))
    print(q)
    save_json(folder/'checks.json',q)
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--trial',action='store_true')
    p.add_argument('--results',type=Path,default=OUT)
    args=p.parse_args()
    first=run(args.results,args.trial)
    if not args.trial:
        second=run(args.results,False,True)
        for x,y in zip(first,second,strict=True):
            assert (x['topic'],x['quantity'])==(y['topic'],y['quantity'])
            if x['quantity'] in ('max_tail','max_Anorm'):continue
            assert max(x['dyadic_lower'],y['dyadic_lower'])<=min(x['dyadic_upper'],y['dyadic_upper'])
        print('Overlapping enclosures',len(first)-4)
