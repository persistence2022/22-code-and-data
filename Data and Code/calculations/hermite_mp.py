from functools import lru_cache
import mpmath as mp
import numpy as np

@lru_cache(None)
def grid(a,dps):
    assert a>=1 and int(a)==a and mp.mp.dps==dps
    q=mp.mpf
    z=[q(i)*q('2.5')/a for i in range(12*a+1)]+[30+q('77.6')*i/(32*a) for i in range(1,32*a+1)]
    n=len(z)*2

    K=[[q(0) for j in range(7)]for i in range(n)]
    M=[[q(0)]*7 for i in range(n)]
    P=[[q(0)]*7 for i in range(n)]
    for i in range(4):P[2*a*(1+2*i)][i]=q('.1')
    P[-2][5]=q('.025')
    g,w=mp.gauss_quadrature(6,'legendre')
    wave=[];cut=None
    for i,(za,zb)in enumerate(zip(z[:-1],z[1:])):
        h=zb-za
        e=[[q(0)]*4 for _ in range(4)]
        m=[[q(0)]*4 for _ in range(4)]
        for v,weight in zip(g,w):
            x=(v+1)/2;dz=weight*h/2
            Z=za+h*x
            N=[1-3*x*x+2*x**3,h*x*(1-x)**2,x*x*(3-2*x),h*x*x*(x-1)]
            C=[(12*x-6)/h**2,(6*x-4)/h,(6-12*x)/h**2,(6*x-2)/h]
            if za>=30:
                r=(Z-30)/q('77.6')
                d,t=6-3*r,q('.027')-q('.008')*r
                for j in range(4):P[2*i+j][6]+=dz*N[j]/4000
            else:d,t=q(6),q('.06')
            B=210000*mp.pi*(d**4-(d-2*t)**4)/64
            if i==0:B0=B
            mass=8500*mp.pi*t*(d-t)
            if za<20:
                mass+=1025*mp.pi*d*d/4
                wave.append((Z,2*i,[dz*y for y in N]))
            for j in range(4):
                for k in range(j+1):
                    e[j][k]+=dz*B*C[j]*C[k]
                    m[j][k]+=dz*mass*N[j]*N[k]/1000000
        for j in range(4):
            for k in range(j+1):
                K[2*i+j][3+k-j]+=e[j][k]
                M[2*i+j][3+k-j]+=m[j][k]
                if j!=k:
                    K[2*i+k][3+j-k]+=e[j][k]
                    M[2*i+k][3+j-k]+=m[j][k]
        if za==10:
            cut=(2*i,[e[max(1,k)][min(1,k)]for k in range(4)],
                [m[max(1,k)][min(1,k)]for k in range(4)])
    offset=[q(1),q('2.4')]
    for i in range(2):
        for j in range(2):M[n-2+i][3+j-i]+=q('.35')*offset[i]*offset[j]
    assert cut[0]==8*a
    return B0,K,M,P,wave,cut

def solve_beam(freq,a,poles,lens=(0.,7.5,10.,22.5,30.),dps=38):
    with mp.workdps(dps):
        q=mp.mpf
        B0,K,M,P,wave,(c,Kc,Mc)=grid(a,dps)
        w=2*mp.pi*q(str(freq))
        f1,f2=[2*mp.pi*q(str(x)) for x in poles]
        cb=q('.02')/(f1+f2)
        dk=1+1j*w*cb;dm=-w*w+1j*w*cb*f1*f2
        D=[[dk*k+dm*m for k,m in zip(kk,mm)]for kk,mm in zip(K,M)]
        C=[dk*k+dm*m for k,m in zip(Kc,Mc)]
        F=[v.copy()for v in P];n=len(F)
        load_cut=[q(0)]*7
        if w:
            u=20*w*w/q('9.80665')
            kw=mp.findroot(lambda x:x*mp.tanh(x)-u,max(mp.sqrt(u),u))/20
            a0=1j*1025*18*mp.pi*w*w/(4000000*mp.sinh(20*kw))
            for z,i,N in wave:
                p=a0*mp.cosh(z*kw)
                for j,y in enumerate(N):F[i+j][4]+=p*y
                if i==c:load_cut[4]+=p*N[1]

        original_D=[row.copy()for row in D]
        original_F=[row.copy()for row in F]
        for i in range(n-1,1,-1):
            for j in range(max(1,i-3),i):
                factor=D[j][3+i-j]/D[i][3]
                for k in range(max(1,i-3),i):D[j][3+k-j]-=factor*D[i][3+k-i]
                for k in range(7):F[j][k]-=factor*F[i][k]
        out={}
        for ell in lens:
            u=[[q(0)]*7 for i in range(n)]
            if ell:u[1]=[v/(D[1][3]+B0/q(str(ell))) for v in F[1]]
            for i in range(2,n):
                r=F[i].copy()
                for j in range(max(1,i-3),i):
                    aij=D[i][3+j-i]
                    for k in range(7):r[k]-=aij*u[j][k]
                u[i]=[y/D[i][3]for y in r]
            moment=[load_cut[k]-sum(C[j]*u[c+j][k]for j in range(4))for k in range(7)]
            reaction=[original_F[1][k]-sum(original_D[1][j+2]*u[j][k]for j in range(1,5))for k in range(7)]

            vmax=q(0)
            for i in range(1 if ell else 2,n):
                r=original_F[i].copy()
                for j in range(max(1,i-3),min(n,i+4)):
                    aij=original_D[i][3+j-i]
                    for k in range(7):r[k]-=aij*u[j][k]
                if i==1:
                    for k in range(7):r[k]-=B0/q(str(ell))*u[1][k]
                vmax=max(vmax,max(map(abs,r)))
            out[ell]=(np.array(moment,complex),np.array(reaction,complex),float(vmax))
        return out

