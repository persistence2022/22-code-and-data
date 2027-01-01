from common import np,CONFIG,read_json,maxabs
from continuous_beam import maps,direct
from numpy.linalg import norm,solve
from scipy.linalg import block_diag
from functools import lru_cache
import math
CFG=read_json(CONFIG/'records.json')
P0=CFG['p_nom'];F=tuple(CFG['frequencies_hz']);PERIOD=CFG['period_s']
def asreal(a):return np.r_[a.real,a.imag]
def ascomplex(a):return a[:len(a)//2]+1j*a[len(a)//2:]
def blocks(a):return np.block([[a.real,-a.imag],[a.imag,a.real]])
def harmonic(freq):
    k=np.rint(PERIOD*np.array(freq)).astype(int)
    if min(k)<=0 or not np.allclose(k,PERIOD*np.array(freq),atol=1e-12,rtol=0)or len(np.unique(k))!=len(k):
        raise ValueError('The frequency library must be commensurate and unique')
    return k
def wave(c,k,n):
    y=np.zeros(n//2+1,dtype=complex)
    assert n>2*max(k)
    y[k]=np.asarray(c)*(.5*n)
    return np.fft.irfft(y,n)
def ephase(k,t):return np.exp(1j*t*k)
def abs_peak(c,k,n=16384):

    y=wave(c,k,n);i=int(np.argmax(abs(y)))
    lo=float(abs(y[i]));up=lo+.5*(np.pi/n)**2*np.dot(abs(c),k*k)
    return lo,up,2*np.pi*i/n,1 if y[i]>=0 else -1
def fourier(g,x):
    return np.sum(g*x.reshape(g.shape),axis=1)
def row(g,chi):return (g*chi[:,None]).ravel()
def times(k,times,sgn):
    return np.exp(1j*np.outer(times,k))*np.asarray(sgn)[:,None]
class Beam:
    def __init__(self,basis='P4',f=F,mt=350.,damp=1.):
        self.family=basis;self.f=tuple(f);self.n=int(basis[1:]);self.k=harmonic(f)
        col=slice(0,self.n)if basis.startswith('P') else slice(4,4+self.n);self.col=col
        self.mt=mt;self.damp=damp;self.J=len(f);self.schemes={}
        self.old=[];self.S=[];self.B=[];self.T=[]
        C=np.diag([10.,1.])
        for fq in f:
            A,c,L,H=maps(fq,mt,damp)
            u=solve(L[:,2:4],L[:,:2])
            self.S.append(C@u[::-1]@C);self.B.append(C@H@C);self.T.append((c[:2]-c[2:4]@u)@C)
            self.old.append(A[:,col])
        self.old=np.array(self.old);self.S=np.array(self.S);self.B=np.array(self.B);self.T=np.array(self.T)
        self.R=self.old[:,[2,1],:]
    def matrix(self,archive):
        if archive not in self.schemes:
            A=self.old[:,['mrv'.index(s)for s in archive],:]
            self.schemes[archive]=(A,block_diag(*A))
        return self.schemes[archive]
    @lru_cache(1024)
    def target(self,p):
        Z=self.S+p*self.B
        corr=np.einsum('ji,jik->jk',self.T,np.linalg.inv(Z))
        port=np.c_[np.ones(self.J),corr[:,::-1]]
        g=np.einsum('ji,jik->jk',port,self.old)
        return g,port
    def direct(self,p):return np.stack([direct(f,p,self.mt,self.damp)[1][self.col]for f in self.f])
    @lru_cache(2048)
    def curvature(self,a,b):

        d=.5*(b-a);mid=.5*(a+b);Z=self.S+mid*self.B
        M=solve(Z,self.B);V=np.linalg.inv(Z);Id=np.eye(2)
        rad=d*norm(M,ord=2,axis=(-2,-1))
        if max(rad)>=1.:return np.full((2,self.J),np.inf)
        Y=solve(Id[None,:,:]-d*d*(M@M),V)
        P=np.einsum('ji,jik->jk',self.T,M@M)
        Q=norm(np.einsum('ji,jik->jk',P,M),axis=1)
        def bound(Y):
            return d*d*(norm(np.einsum('ji,jik->jk',P,Y),axis=1)+d*Q*norm(Y,ord=2,axis=(1,2))/(1-rad))
        return bound(Y@self.R),bound(Y)
@lru_cache(48)
def system(basis,f=F,mt=350.,damp=1.):return Beam(basis,f,mt,damp)
def validate_beam():
    out=[]
    for basis in CFG['family']:
        for fs in [F,tuple(CFG['alternative_hz'])]:
            v=system(basis,fs);a,b=P0*.99,P0*1.01
            C1,C2=v.curvature(a,b)
            for t in np.linspace(0,1,21):
                p=float(a+(b-a)*t);g,y=v.target(p)
                err=maxabs(v.direct(p)-g)
                assert err<1e-8
                errs=[]
                for i,c in enumerate((C1,C2)):
                    row_i=[g,y][i]
                    rel=norm(row_i-((1-t)*v.target(a)[i]+t*v.target(b)[i]),axis=1)/(c+1e-16)
                    assert max(rel)<1.00001
                    errs.append(max(rel))
                out.append(dict(basis=basis,library='base'if fs==F else 'alternate',p=p,direct_max_abs=err,load_chord_ratio=errs[0],port_chord_ratio=errs[1]))
    return out
if __name__=='__main__':
    out=validate_beam();print(len(out),max(r['direct_max_abs']for r in out))
