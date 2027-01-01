import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from functools import lru_cache
from pathlib import Path
import math,sys,csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.linalg import block_diag
from numpy.linalg import solve,norm

ROOT=Path(__file__).resolve().parent
def section(z,wet,stem):
    f=(z-30)/77.6 if stem else 0.
    D=6-3*f; t=.027-.008*f if stem else .06
    area=np.pi*t*(D-t)
    EI=210e3*np.pi*((D/2)**4-(D/2-t)**4)/4
    rho=(8500*area+(1025*9*np.pi if wet else 0.))*1e-6
    return EI,rho
EI=section(0,True,False)[0]
H0=EI/10*np.array([[.01,-.035],[-.035,1.]])
def integrate(freq,mt,alpha,beta,mode=False,rtol=5e-12):

    w=2*np.pi*freq
    mass=-w*w+1j*w*alpha
    stiff=1+1j*w*beta
    n=4 if mode else 11
    state=np.eye(4,n,dtype=complex)
    k=brentq(lambda v:9.80665*v*np.tanh(20*v)-w*w,1e-13,2*w*w/9.80665+1,xtol=1e-15) if w else 0.
    pts=[0,20,30,107.6] if mode else [0,2.5,7.5,10,12.5,17.5,20,30,107.6]
    cut=None
    for a,b in zip(pts,pts[1:]):
        wet=a<20;stem=a>=30
        def rhs(z,Y):
            y=Y.reshape(4,n)
            ei,rho=section(z,wet,stem)
            ans=np.empty_like(y)
            ans[0]=y[1];ans[1]=y[2]/(stiff*ei)
            ans[2]=-y[3];ans[3]=mass*rho*y[0]
            if not mode:
                if wet and w:ans[3,8]-=.25j*1025*2*np.pi*9*w*w*np.cosh(k*z)/(np.sinh(20*k)*1.e6)
                if stem:ans[3,10]-=.00025
            return ans.ravel()
        sol=solve_ivp(rhs,(a,b),state.ravel(),method='DOP853',t_eval=[b],atol=rtol*1e-6,rtol=rtol)
        assert sol.success
        state=sol.y[:,-1].reshape(4,n)
        if b in [2.5,7.5,12.5,17.5]:
            state[3,4+[2.5,7.5,12.5,17.5].index(b)]-=.1
        if b==10:cut=state[2].copy()

    tail=state[[3,2]]+mass*mt/1.e3*np.outer([1.,2.4],state[0]+2.4*state[1])
    if mode:return np.linalg.det(tail[:,2:4]).real
    tail[0,9]-=.025
    return cut,tail
@lru_cache(maxsize=None)
def modes(mt):
    fun=lambda f:integrate(f,mt,0.,0.,True)
    return np.array([brentq(fun,.13,.46,xtol=1e-13),brentq(fun,1.1,3.4,xtol=1e-13)])
@lru_cache(maxsize=400)
def maps(freq,mt=350.,damp=1.,fixed=(),rtol=5e-12):
    if fixed:alpha,beta=fixed
    else:
        w=modes(mt)*(2*np.pi)
        beta=.02*damp/w.sum();alpha=beta*w.prod()
    cut,tail=integrate(freq,mt,alpha,beta,rtol=rtol)
    reaction=solve(tail[:,2:4],-tail[:,4:])
    old=np.vstack([cut[4:]+cut[2:4]@reaction,reaction[0],10*reaction[1]])
    H=H0*(1+.04j*2*np.pi*freq)
    return old,cut,tail,H
def direct(freq,p,mt=350.,damp=1.,fixed=(),rtol=5e-12):
    old,cut,tail,H=maps(freq,mt,damp,fixed,rtol)
    base=np.c_[-p*H,np.array([[0,1],[1,0]])]
    B=np.vstack([tail[:,:4],base])
    state=solve(B,-np.vstack([tail[:,4:],np.zeros((2,7))]))
    return old,cut[:4]@state+cut[4:]
def dynamic(f,basis,scheme,p,mt=350.,damp=1.,fixed=(),rtol=5e-12):
    n=int(basis[1]); j=0 if basis[0]=='P' else 4
    rows=['mrv'.index(s) for s in scheme]if scheme!='oracle'else []
    aa=[];gg=[]
    for freq in f:
        old,new=direct(freq,p,mt,damp,fixed,rtol)
        aa.append(old[rows,j:j+n] if rows else np.eye(n));gg.append(new[j:j+n])
    return block_diag(*aa),np.concatenate(gg)
def read(fn):
    with Path(fn).open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def write(fn,data):
    fn=Path(fn);fn.parent.mkdir(parents=True,exist_ok=True)
    with fn.open('w',encoding='utf-8-sig',newline='')as fp:
        dst=csv.DictWriter(fp,fieldnames=list(dict.fromkeys(k for v in data for k in v)))
        dst.writeheader();dst.writerows(data)
def smoke():
    a,b=direct(0,.9)
    np.testing.assert_allclose(a[:,:4],[[0,0,.25,.75],[.25,.75,1.25,1.75],[1]*4],atol=1e-12)
    np.testing.assert_allclose(a[0],b,atol=1e-12)
    print(modes(350.))
    a,b=direct(.24,.9)
    print(a[:,:4]);print(b)
    np.testing.assert_allclose(b[0],1.44616974-1.64789426j,rtol=6.e-5)
if __name__=='__main__':smoke()
