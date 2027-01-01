from common import INPUTS,CONFIG,read_json,Path,np,maxabs,rms
from functools import lru_cache
C=read_json(CONFIG/'paired.json')
P=C['physics'];REF=INPUTS/'model'/'OpenFAST'/P
D=45.;W=30.;HEIGHT=(15.001,30.001)
H0=np.array([D,1.]);R=5.;RI=5.-0.055341;RHO=1025.
AEXT=RHO*np.pi*R**2;AIN=RHO*np.pi*RI**2;JIN=AIN*RI**2/4.
EI0=2.e11*np.pi*(R**4-RI**4)/4
def deck():
    t=(REF/(P+'_SubDyn.dat')).read_text(encoding='utf-8-sig').splitlines()
    assert t[8].split()[:2]==['3','FEMMod']
    joints=np.array([float(v.split()[3])+W for v in t[25:44]])
    mat=np.array([[float(q) for q in l.split()[:6]]for l in t[80:89]])
    links=np.array([[int(q) for q in l.split()[:5]]for l in t[58:76]])-1
    assert np.array_equal(links[:,1],np.arange(18)) and np.array_equal(links[:,2],np.arange(1,19))
    assert np.allclose(joints[[0,7,13,18]],[0,*HEIGHT,D],atol=1.e-12,rtol=0.)
    assert np.all(mat[:,4]==2*R) and abs(R-mat[0,5]-RI)<1e-12
    p=mat[links[:,3]];q=mat[links[:,4]]
    E=p[:,1];G=p[:,2];ri=R-(p[:,5]+q[:,5])/2.
    area=np.pi*(R**2-ri**2)
    I=np.pi*(R**4-ri**4)/4.
    nu=E/(2*G)-1;r=(ri/R)**2
    shear=6*(1.+nu)**2*(1.+r)**2/((1+r)**2*(7+14*nu+8*nu**2)+4*r*(5+10*nu+4*nu**2))
    return joints,E*I,shear*area*G
Z,EI,GA=deck()
def partial_compliance(s,ell=0.):

    s=np.asarray(s,dtype=float)
    if ell<0 or np.any((s<0)|(s>D)):raise ValueError((s,ell))
    a=Z[:-1];u=np.clip(s[...,None]-a,0.,np.diff(Z))
    J0=u/EI;J1=(a*u+.5*u*u)/EI;J2=(a*a*u+a*u*u+u**3/3)/EI
    sol=np.empty(s.shape+(2,2))
    sol[...,1,1]=J0.sum(-1)
    sol[...,1,0]=(D*J0-J1).sum(-1)
    sol[...,0,1]=(s[...,None]*J0-J1).sum(-1)
    sol[...,0,0]=(s[...,None]*(D*J0-J1)-D*J1+J2+u/GA).sum(-1)
    return sol+ell/EI0*(np.stack([s,np.ones_like(s)],axis=-1)[...,None]*H0)
@lru_cache(maxsize=32)
def stiff(ell):return np.linalg.inv(partial_compliance(D,ell))
def shapes(s,ell):return partial_compliance(s,ell)@stiff(ell)
def kernel(s,h,ell):

    s=np.asarray(s,dtype=float)
    free=np.stack([np.maximum(s-h,0.),(s>h).astype(float)],axis=-1)
    return free-shapes(s,ell)@np.array([D-h,1.])
def reaction_kernel(s):





    s=np.asarray(s,dtype=float)
    return np.stack([s,np.ones_like(s)],axis=-1)-shapes(s,0.)@H0
def gaussgrid(edges,n):
    x,w=np.polynomial.legendre.leggauss(n)
    e=np.unique(edges);e=np.sort(e[(e>=0.)&(e<=W)])
    jac=np.diff(e)/2.
    return ((e[:-1,None]+(1+x)*jac[:,None]).ravel(),(w*jac[:,None]).ravel())
@lru_cache(maxsize=128)
def coefficients(ell,h,n=6):



    if not (0<=h<=D and ell>=0 and n>0):raise ValueError('geometry')
    arm=np.array([D-h,1.]);K=stiff(0.)
    gamma=0. if ell==0 else arm@K@H0/(EI0/ell+H0@K@H0)
    b=arm@stiff(ell)
    assert np.allclose(b,(arm-gamma*H0)@K,rtol=1.e-11,atol=.0002)
    grid,w=gaussgrid(np.r_[Z,0.,W,h],n)
    beta=kernel(grid,h,ell)
    def integral(ref):
        G=shapes(grid,ref)
        tr=(w*beta[:,0])@G[:,0,:]
        rot=(w*beta[:,1])@G[:,1,:]
        return np.stack([tr*AEXT,tr*AIN,rot*JIN])
    return gamma,b,integral(0.),integral(ell)
def take(y,keys,sl=slice(None)):
    return np.stack([y[key][sl]for key in keys],axis=0)
def kin(y,sl=slice(None)):
    return (take(y,['IntfTDXss','IntfRDYss'],sl),take(y,['IntfTAXss','IntfRAYss'],sl))
def pieces(m,r,q,a,q1,a1,ell,h,n=6):

    gamma,b,J0,J1=coefficients(ell,h,n)
    add=J0@a-J1@a1
    return np.vstack((m,-gamma*r,b[:,None]*(q1-q),add))
def reconstruct(parts,ca=1.,fill=1.,rotary=True):

    weights=np.array([1.,1.,1.,1.,ca,fill,fill*int(rotary)])
    return weights@parts
def direct_theta(a,z,sl,height):

    q,_=kin(a,sl);q1,_=kin(z,sl)
    return np.array([D-height,1.])@stiff(0.)@(q1-q-H0[:,None]*z['M3N1RDye'][sl])
def summary_blocks(f):

    lines=Path(f).read_text(encoding='utf8').splitlines()
    def matrix(k):
        j=next(i for i,t in enumerate(lines) if t.startswith(k+':'))
        n=int(lines[j].split('#')[1].split('x')[0])
        return np.array([np.fromstring(v.split('[')[1].split(']')[0],sep=',') for v in lines[j+1:j+1+n]])
    axes=[0,4];Zsd=matrix('Nodes')[:,3]+W;dof=matrix('DOF___L')[0].astype(int)-1
    m=np.zeros((len(Zsd)*6,2))
    m[dof]=matrix('PhiR')[:,axes]
    m[-6]=[1,0];m[-2]=[0,1]
    out=m.reshape(len(Zsd),6,2)[:,axes]
    return matrix('KBBt')[np.ix_(axes,axes)],matrix('MBBt')[np.ix_(axes,axes)],Zsd,out
def module_check():
    records=[]
    for ell in [0.,*C['ell_m']]:
        K=stiff(ell)
        assert (np.linalg.eigvalsh(K)>0).all()
        assert maxabs(shapes(D,ell)-np.eye(2))<1e-11
        a=np.linalg.norm(K-K.T)/np.linalg.norm(K)
        assert a<1e-12
        for h in HEIGHT:
            x=coefficients(ell,h,4);y=coefficients(ell,h,9)
            err=max(maxabs(x[j]-y[j])/max(maxabs(y[j]),1e-13) for j in (2,3))
            assert err<1e-10
            grid=np.linspace(0,D,201)
            e1=maxabs(kernel(grid,h,ell)-kernel(grid,h,0.)+x[0]*reaction_kernel(grid))
            assert e1<1.e-10
            records.append(dict(ell_m=ell,height_m=h,symmetry_rel=a,quadrature_rel=err,
                                release_identity_abs=e1,release=x[0],b_x=x[1][0],b_phi=x[1][1]))
    return records
if __name__=='__main__':print(module_check())
