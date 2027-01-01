from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import sys,argparse,itertools,math
from joint_archive import basis,CHOICES
from check_schedule import inverse,inner,limits
from support_envelope import LENGTHS,TAGS,physical
from dyadic import D,U
from common import read_json,save_json,OUT,np

K=200000000
I=10**11
N=520
RULES=('clock','continuous')
def rat(v):
    if type(v)not in (str,int,float):raise ValueError('Use a signed decimal number')
    return Q(str(v))
def outward(r,t=K):
    z=((r.a+r.b)*t+U)//(2*U)
    if not ((z-1)*U<=r.a*t<=r.b*t<=(z+1)*U):raise ArithmeticError('Increase interval precision')
    return z
def ints(r,t=K):return round(r*t)
def ceil(m,n):return (m+n-1)//n
def axis(c,t=K):
    return [[outward(x,t)for x in b]for b in c]
@lru_cache(None)
def lattice(n):return tuple(basis(j,n)for j in range(n))
@lru_cache(None)
def lattice_int(n):return axis(lattice(n))

def section(Y,E,n):
    if len(Y)!=N:raise ValueError('Expected 520 chronological section samples')
    m=[None]*N
    for i,y in enumerate(Y):m[3*i%N]=y
    if n==N:return [z*K for z in m],Q(E,K)
    assert n%N==0
    d=n//N

    a=[round(Q(2*sum(x*y for x,y in zip(c,m)),N*K))for c in zip(*lattice_int(N))]
    projection=[sum(x*y for x,y in zip(c,a))for c in lattice_int(n)]
    residual=[v*K-u for v,u in zip(m,projection[::d])]
    result=[]
    for j,p in enumerate(projection):
        i,t=divmod(j,d)
        result.append(p+((d-t)*residual[i]+t*residual[(i+1)%N])//d)
    return result,section_error(E,max(map(abs,m)),sum(map(abs,a)))
def section_error(E,m,coef):
    control=2*E+ceil(2*m,K)+1
    curv=Q(10*control,K)
    step=Q(6284,1000*N)
    return Q(E,K)+curv*step**2/8+Q(2*coef+1,K*K)

@lru_cache(None)
def active(label):
    n,ticks=CHOICES[label]
    A=[basis(3*t%n,n) for t in ticks]
    families=[];corners=[]
    for chosen in itertools.combinations(range(len(ticks)),4):
        B,den=inverse([A[j]for j in chosen])
        assert not den.contains(0)
        families.append((chosen,axis(B,I)))
        for sign in itertools.product((-1,1),repeat=3):
            x=[inner(r,(1,)+sign)for r in B]
            if any(abs(inner(a,x)).above(1)for a in A):continue
            u=(x[0]**2+x[1]**2).sqrt()
            v=(x[2]**2+x[3]**2).sqrt()
            corners.append((u,v))
            assert (2*(u+v)).below(5)
    assert corners
    return axis(A),families,corners
def possible(label,report,eta):
    obs,indices,_=active(label)
    if len(report)!=len(obs):raise ValueError('Wrong number of reaction observations')
    max_y=max(map(abs,report))
    e=ceil(4*(max_y+eta),I)+1
    points=set();samples=list(zip(obs,report))
    for ids,C in indices:
        for y in itertools.product(*[(report[j]-eta,report[j]+eta)for j in ids]):
            x=tuple(sum(s*b for s,b in zip(y,r))//I for r in C)
            tol=(eta+4*e)*K+sum(map(abs,x))
            if all(abs(a*x[0]+b*x[1]+c*x[2]+d*x[3]-u*K)<=tol for (a,b,c,d),u in samples):
                points.add(x)
    if not points:raise ValueError('No reaction vertices in the specified error envelope')
    R=max(sum(map(abs,x))for x in points)

    sep=Q(2*eta+4*e,K)+Q(2*R,K*K)
    assert Q(R,K)<=5*(Q(max_y+eta+4*e,K)+Q(2*R,K*K))
    return sorted(points),e,R,sep
def transfer_row(r,H):
    a,b,c,d=r
    p,q=H
    return [a*p.x+b*p.y,-a*p.y+b*p.x,c*q.x+d*q.y,-c*q.y+d*q.x]
def dot_peak(A,p,base,R):

    bound=max(max(map(abs,c))for c in A)*R+max(map(abs,base))
    if bound>=2**63 or R>=2**63 or any(abs(x)>=2**63 for c in A for x in c):
        v=max(abs(b+sum(x*y for x,y in zip(row,q)))for b,row in zip(base,A)for q in p)
        return v,'integer'
    X=np.array(A,dtype=np.int64);Y=np.array(p,dtype=np.int64);B=np.array(base,dtype=np.int64)
    return int(np.abs(X@Y.T+B[:,None]).max()),'int64'
def output(L,H):
    if H<1:return 'low'
    if L>1:return 'high'
    if L>Q('.9')and H<Q('1.1'):return 'defer'
    raise ArithmeticError('Increase precision or obtain more accurate records')
def uniform():
    maxval=20*K+1;E=K//200+1
    e=ceil(4*(maxval+E),I)+1
    R=101*K
    assert Q(R,K)>5*Q(maxval+E+4*e,K)/(1-Q(10,K))
    maxcoef=4*(2*maxval+ceil(2*maxval,K)+1)
    S=section_error(E,maxval,maxcoef)
    sep=Q(2*E+4*e,K)+Q(2*R,K*K)
    factor=1-2*Q(3142,1000*4*N)**2

    rem=2*(S+Q(R,K*K))+sep*Q('8.997')+Q(20*e,K)
    clearance=Q('1.1')*factor-1-rem
    assert clearance>0
    return dict(max_member_MNm='20',max_norm_MNm=101,projection_err_MNm=float(S),
        reading_separation_MNm=float(sep),combined_width_MNm=float(rem),minimum_clearance_MNm=float(clearance))
class Joint:
    def __init__(self,label,root=OUT):
        if label not in CHOICES:raise ValueError('Unknown reaction schedule')
        self.code=label
        n,self.ticks=CHOICES[label]
        self.step=26000//n
        self.calculated={}
        self.geometry=limits(Path(root)/'calculations/enclosure/bounds.csv')
        self.supports={}
        for ell in LENGTHS:
            transfer=[physical(self.geometry,f,ell)for f in TAGS]
            h,g=map(abs,transfer)
            k=max((h*u+g*v for u,v in active(label)[2]),key=lambda r:r.b)
            assert (h+g).below(10)and k.below('8.997')
            self.supports[ell]=transfer,Q(k.b,U)
    def weights(self,ell,n):
        k=ell,n
        if k not in self.calculated:
            b=self.supports[ell][0]
            self.calculated[k]=axis(transfer_row(r,b)for r in lattice(n))
        return self.calculated[k]
    def solve(self,section_values,reactions,xi,eta,target):
        a,b=map(rat,(xi,eta))
        if min(a,b)<0 or max(a,b)>Q('.005'):raise ValueError('Each error must be between 0 and 0.005 MN m')
        if target not in RULES:raise ValueError('Expected clock or continuous')
        x=[ints(rat(v))for v in section_values]
        y=[ints(rat(v))for v in reactions]
        s=math.ceil(a*K)+1;e=math.ceil(b*K)+1
        n=4*N if target=='continuous'else N
        if len(x)!=N:raise ValueError('Use the 520 chronological readings at 50 ms')
        p,err,R,sep=possible(self.code,y,e)
        grid,S=section(x,s,n)
        guar=uniform()if max(map(abs,x+y))<=20*K+1 else None
        factor=1-2*Q(3142,1000*n)**2 if n!=N else Q(1)
        out=[]
        for ell,(_,g)in self.supports.items():
            raw,engine=dot_peak(self.weights(ell,n),p,grid,R)
            val=Q(raw,K*K)
            eps=S+Q(R,K*K)

            L=max(Q(0),val-eps-g*sep)
            H=(val+eps+Q(20*err,K))/factor
            assert L<=H
            noun=output(L,H)
            out.append(dict(ell_m=ell,action=noun,lower_MNm=D(L).decimal()[0],upper_MNm=D(H).decimal()[1],
                support_gain_upper=D(g).decimal()[1],target=target,vertices=len(p),phase_grid=n,
                kernel=engine,projection_MNm=D(S).decimal()[1],report_MNm=D(sep).decimal()[1],
                covered_uniformly=guar is not None))
        return out
    def read(self,r):
        if (r['schedule']!=self.code or self.step!=r['reaction_step_ms']or
             list(self.ticks)!=r['reaction_ticks']or r['section_step_ms']!=50):
            raise ValueError('Incompatible recording clock')
        return self.solve(r['section_MNm'],r['reaction_MNm'],r['xi_MNm'],r['eta_MNm'],r['target'])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use unoptimised Python')
    p=argparse.ArgumentParser(description='Read a pair of signed bending moment channels.')
    p.add_argument('record',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--results',type=Path,default=OUT)
    args=p.parse_args()
    if args.out.exists():raise FileExistsError('Choose a new output')
    doc=read_json(args.record)
    rows=Joint(doc['schedule'],args.results).read(doc)
    save_json(args.out,rows)
