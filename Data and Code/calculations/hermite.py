import numpy as np
from scipy.linalg import eigh, solve
from scipy.optimize import brentq
from functools import lru_cache
from numpy.polynomial.legendre import leggauss

DIAMETER=6.
WALL=.06
E=210000.
B0=E*np.pi*(DIAMETER**4-(DIAMETER-2*WALL)**4)/64.
MASS=.350
TOP=107.6
def basis(x,h):
    N=np.array([1.-3*x*x+2*x**3,h*x*(1-x)**2,x*x*(3-2*x),h*x*x*(x-1)])
    C=np.array([12*x-6,h*(6*x-4),6-12*x,h*(6*x-2)])/h**2
    return N,C

@lru_cache(None)
def structure(refine):
    a=int(refine);assert a>=1
    z=np.r_[np.linspace(0.,30.,12*a+1),np.linspace(30.,TOP,32*a+1)[1:]]
    j=int(np.flatnonzero(z==10.)[0]);k=len(z)*2
    assert j==4*a
    g,w=leggauss(6)
    K=np.zeros((k,k));M=K.copy()
    P=np.zeros((k,7),dtype=complex)

    for i in range(4):P[2*a*(1+2*i),i]=.1
    P[-2,5]=.025
    wave=[]
    part=[]
    for i,(start,end)in enumerate(zip(z[:-1],z[1:])):
        h=end-start;sub=slice(2*i,2*i+4)
        for u,weight in zip(g,w):
            x=.5*(u+1);zc=start+h*x;dm=.5*h*weight
            N,C=basis(x,h)
            if zc>30:
                r=(zc-30.)/77.6
                d,t=6.-3.*r,.027-.008*r
                P[sub,6]+=.00025*dm*N
            else:
                d,t=DIAMETER,WALL
            inside=d-2*t
            mass=8500.*np.pi*(d*d-inside**2)/4.
            EI=E*np.pi*(d**4-inside**4)/64.
            if zc<20:
                mass+=1025.*np.pi*d**2/4.
                wave.append((zc,sub,dm*N))
            K[sub,sub]+=EI*dm*np.outer(C,C)
            M[sub,sub]+=mass*1.e-6*dm*np.outer(N,N)
        if i==j:



            Kc=np.zeros(4);Mc=Kc.copy()
            for u,wt in zip(g,w):
                N,C=basis((u+1)/2,h)
                Kc+=B0*C[1]*C*wt*h/2.
                Mc+=mass*1.e-6*N[1]*N*wt*h/2.
            part=[sub,Kc,Mc]
    off=np.array([1.,2.4])
    M[-2:,-2:]+=MASS*np.outer(off,off)

    f=np.sqrt(eigh(K[2:,2:],M[2:,2:],eigvals_only=True,subset_by_index=[0,1]))/(2*np.pi)
    return K,M,P,wave,part,f

def row(freq,refine,lengths=(7.5,10.,22.5,30.),fixed_poles=None):
    K,M,P,wave,(cut,Kc,Mc),f=structure(refine)
    w=2*np.pi*freq
    if fixed_poles is not None:f=np.asarray(fixed_poles)
    poles=2*np.pi*f
    beta=.02/poles.sum();alpha=beta*poles.prod()
    s=1.+1j*w*beta
    m=-w*w+1j*w*alpha
    J=s*K+m*M
    rhs=P.copy();V=np.zeros_like(rhs)
    if w:
        kw=brentq(lambda x:x*np.tanh(x)-20*w*w/9.80665,0.,1.e3,xtol=1.e-14)/20.
        for z,idx,N in wave:
            pressure=.25j*(1025.*np.pi*18)*w*w*np.cosh(kw*z)/(1.e6*np.sinh(kw*20))
            rhs[idx,4]+=pressure*N
            if idx.start>=cut.start:V[idx,4]+=pressure*N
    out={}
    for ell in [0.,*lengths]:
        A=J.copy()
        if ell:A[1,1]+=B0/ell
        q=1 if ell else 2
        u=np.zeros_like(rhs)
        sub=A[q:,q:]
        u[q:]=solve(sub,rhs[q:],assume_a='gen')
        reaction=rhs[1]-J[1]@u
        moment=V[cut.start+1]-(s*Kc+m*Mc)@u[cut]
        res=float(np.linalg.norm(sub@u[q:]-rhs[q:])/(np.linalg.norm(sub,np.inf)*np.linalg.norm(u[q:])+np.linalg.norm(rhs[q:])))
        if ell:
            lateral=np.max(abs(reaction-B0/ell*u[1]))/max(1.,np.max(abs(reaction)))
        else:lateral=0.
        out[ell]=(moment,reaction,res,float(lateral))
    return f,out

def unit():
    assert abs(B0-210.e3*np.pi*((3.)**4-(2.94)**4)/4)<1.e-9
    poles,state=row(0.,1)
    for e,(m,r,res,misfit)in state.items():
        assert np.max(abs(m[:4]-np.array([0.,0.,.25,.75])))<2.e-7
        assert np.max(abs(r[:4]-np.array([.25,.75,1.25,1.75])))<2.e-7
        assert abs(m[5]-.025*(TOP-10.))<2.e-7
        assert abs(r[5]-.025*TOP)<2.e-7
        assert abs(m[6]-.00025*77.6*(20.+77.6/2.))<2.e-7
        assert res<1.e-13 and misfit<1.e-8
    return dict(static_conditions=5,poles_Hz=poles.tolist())
if __name__=='__main__':print(unit())

