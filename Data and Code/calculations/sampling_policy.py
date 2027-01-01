from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import argparse,itertools,sys
from dyadic import D,C,U,raw,PI
import check_schedule as proof
from common import read_json,save_json,OUT,np,digest
from support_envelope import bound,constants,gain,physical,TAGS,LENGTHS
from time_error import OMEGA,cosrad,effective
T=10**8
@lru_cache(None)
def sine_table(n):
    assert n>=520 and n%4==0
    a=[]
    for k in range(n):
        x,y=proof.cs(k,n)
        u,v=proof.cs(2*k%n,n)
        vec=[]
        for z in [x,-y,u,-v]:
            m=(z.a*T+U//2)//U
            assert (m-1)*U<=z.a*T<=z.b*T<=(m+1)*U and abs(m)<=T
            vec.append(m)
        a.append(vec)
    return np.array(a,dtype=np.int64)
@lru_cache(None)
def map_data(ticks):
    A=tuple(proof.row(t*3)for t in ticks)
    sub=tuple((ix,proof.inverse([A[k]for k in ix])[0])
                for ix in itertools.combinations(range(len(ticks)),4))
    return A,sub
def peak_supremum(cols,n,continuous):

    B=sine_table(n)
    coef=[];unc=0
    for col in cols:
        init=[];err=0
        for v in col:
            m=((v.a+v.b)*T+U)//(2*U)
            init.append(m)


            err+=max(abs(v.a*T-m*U),abs(v.b*T-m*U))*T+abs(m)*U
        unc=max(unc,err)
        coef.append(init)

    large=max(sum(abs(z)for z in c)*T for c in coef)>=2**63
    if large:
        full=int(max(max(abs(sum(a*int(b)for a,b in zip(c,t)))for t in B)for c in coef))
    else:full=int(np.max(np.abs(B@np.array(coef,dtype=np.int64).T)))
    center=D(Q(full,T*T))
    d=D(Q(unc,U*T*T))
    lo=center-d


    factor=1-2*(PI/n)**2 if continuous else D(1)
    high=(center+d)/factor
    return lo,high
def vertices(ticks,y,noise):

    A,sub=map_data(ticks)
    assert len(y)==len(A) and noise.a>=0
    tops=tuple(tuple(q+s*noise for s in (-1,1))for q in y)
    signs=tuple(itertools.product(range(2),repeat=4))if noise.b>0 else [(0,0,0,0)]
    keep=[];worst=0
    for ix,inv in sub:
        for sig in signs:
            b=[tops[i][sg]for i,sg in zip(ix,sig)]
            col=[proof.inner(t,b)for t in inv]
            residual=[abs(proof.inner(r,col)-yj)for r,yj in zip(A,y)]
            if any(v.above(noise)for v in residual):continue
            keep.append(col);worst=max(worst,max(v.b for v in residual))
    if not keep:raise ValueError('The recorded decimals and specified errors are incompatible.')
    return keep,raw(worst,worst)
def with_clock(y,eta,P,delta):






    if delta.a<0 or not (delta*OMEGA).below(PI/2) or P.a<=0 or eta.a<0 or eta.b>=P.a:
        raise ValueError('Check peak, additive error and relative delay.')
    a=delta*OMEGA
    c=cosrad(a);s=cosrad(PI/2-a)
    def lower_at(z):
        if z.a>P.b:raise ValueError('Reaction incompatible with peak cap.')
        if (z+P*c).a<=0:return -P.b
        v=raw(min(z.a,P.a),min(z.a,P.a))
        t=P**2-v**2
        return (v*c-raw(max(0,t.a),max(0,t.b)).sqrt()*s).a
    centers=[];rad=0
    for yi in y:
        lo=lower_at(yi-eta);up=-lower_at(-yi-eta)
        assert up>=lo
        k=(lo+up)//2
        centers.append(raw(k,k));rad=max(rad,k-lo,up-k)
    if rad>effective(P,eta,delta).b+D('1.e-22').b:raise ArithmeticError('Clock range unresolved.')
    return centers,raw(rad,rad)

@lru_cache(None)
def validated_rows(ticks):
    return proof.test_schedule(ticks,None,'report',obtain_rows=True)

class Rule:
    def __init__(self,root=OUT,name='six',lengths=None):
        folder=Path(root)/'calculations'
        summary=read_json(folder/'sampling/certificates.json')
        source=folder/'enclosure/bounds.csv'
        assert summary['beam']==digest(source)
        if name not in proof.SCHEMES:raise ValueError('Unknown clock')
        self.ticks=tuple(proof.SCHEMES[name])
        requested=LENGTHS if lengths is None else tuple(lengths)
        if not requested or len(set(map(Q,requested)))!=len(requested):
            raise ValueError('Supply distinct lengths in metres.')
        if any(Q(v)<Q('7.5')or Q(v)>30 for v in requested):
            raise ValueError('The covered interval is 7.5 through 30 m.')
        b=proof.limits(source)
        profile=bound(b)
        rows=validated_rows(self.ticks)
        self.models={}
        for value in requested:
            present=next((e for e in LENGTHS if Q(e)==Q(value)),None)
            if present is not None:
                h=[physical(b,f,present)for f in TAGS]
            else:
                h=[k/(20/D(value)-a)for k,a in [constants(b,f)for f in TAGS]]
            norm=max((D(r['first_upper'])*abs(h[0])+D(r['second_upper'])*abs(h[1])
               for r in rows if r['outcome']=='retained'),key=lambda x:x.b)
            self.models[str(value)]=(h,raw(norm.b,norm.b))


        scope='four'if all(Q(v)in map(Q,LENGTHS)for v in requested)else 'all'
        self.max_eta=D('.05')/gain(profile,b,scope,rows)
    def score(self,M,y,eta,target='continuous',cap=None,delay='0'):
        if target not in ('continuous','clock') or len(M)!=4 or len(y)!=len(self.ticks):
            raise ValueError('Check target, two complex coefficients and reading count.')
        noise=D(eta)
        if noise.a<0:raise ValueError('Use a nonnegative error.')
        M=[C(*M[:2]),C(*M[2:])]
        y=[D(t)for t in y]
        if cap is not None:y,noise=with_clock(y,noise,D(cap),D(delay))
        elif D(delay).mag()!=0:raise ValueError('Supply a valid continuous reaction cap for clock uncertainty.')
        if not noise.b<self.max_eta.a:raise ValueError('Select a schedule proved at this error bound.')
        pts,over=vertices(self.ticks,y,noise)
        if (over-noise).b>D('1e-15').b:raise ArithmeticError('Increase interval precision.')
        out=[]
        for ell,(H,k)in self.models.items():
            rows=[]
            for r in pts:
                a=M[0]+H[0]*C(*r[:2])
                b=M[1]+H[1]*C(*r[2:])
                rows.append([a.x,a.y,b.x,b.y])


            uncertainty=k*(noise+over)
            for n in ([2080,8320,33280]if target=='continuous'else [520]):
                L,Hsup=peak_supremum(rows,n,target=='continuous')
                lo=L-uncertainty
                if Hsup.below(1):action='low'
                elif lo.above(1):action='high'
                elif lo.above('.9')and Hsup.below('1.1'):action='defer'
                else:continue
                out.append(dict(ell_m=ell,action=action,lower_MNm=lo.decimal()[0],upper_MNm=Hsup.decimal()[1],
                         diameter_guard_MNm=uncertainty.decimal()[1],grid=n,possible_vertices=len(pts)))
                break
            else:raise ArithmeticError('Tighter numerical enclosure needed for this request.')
        return out
def command():
    p=argparse.ArgumentParser(description='Decision from a small noisy reaction archive in the two-frequency experiment.\n\nThe input is a known complex section trace and signed reaction samples in MN m,\ngiven as decimals. All four preset supports or a specified length in the closed range\nuse one archive. Decisions enclose\nthe whole admissible reaction polytope, including coefficients outside the\nload budget. An exact reaction peak, if available, may be discarded.\n')
    p.add_argument('--results',type=Path,default=OUT)
    p.add_argument('record',type=Path)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    if args.output.exists():raise FileExistsError('Choose a fresh output file.')
    x=read_json(args.record)
    if not __debug__:raise RuntimeError('Run with assertions enabled.')
    r=Rule(args.results,x['schedule'],x.get('lengths_m'))
    if tuple(x['ticks_50ms'])!=r.ticks:raise ValueError('Unexpected tick sequence.')
    save_json(args.output,r.score(x['section_MNm'],x['reaction_MNm'],x['eta_MNm'],x['target'],
               x.get('reaction_cap_MNm'),x.get('relative_delay_s','0')))
if __name__=='__main__':command()

