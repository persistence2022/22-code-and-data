import sys,argparse,math
from pathlib import Path
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent/'src'))
from common import OUT,table,save_json,env,digest,CONFIG,utc,np
from continuous_beam import modes,maps,EI
from record_model import F,system
from numpy.linalg import norm,solve
import hermite
from hermite_mp import solve_beam
import mpmath
from functools import lru_cache
L=(7.5,10.,22.5,30.)
ALL=(0.,)+L
AUG=tuple(sorted((*F,3/26,3/13)))
def header(fq,ell):return dict(f_Hz=fq,ell_m=ell)
@lru_cache(None)
def port(fq,damp=1.,mt=350.):
    _,cut,top,_=maps(fq,mt,damp)
    col=solve(top[:,2:4],top[:,1])
    s=col[0]/EI
    t=(cut[1]-cut[2:4]@col)/EI
    if fq in F:
        B=system('W3',(float(fq),),mt,damp)
        np.testing.assert_allclose([s,t],[B.S[0,1,1]/EI,B.T[0,1]/EI],rtol=2.e-12,atol=1.e-14)
    return s,t
def transfer(fq,ell,damp=1.,mt=350.):
    s,t=port(fq,damp,mt)
    return ell*t/(1+ell*s)
@lru_cache(None)
def boundary(fq,ell,damp=1.,mt=350.,tol=5e-12):
    old,cut,tail,_=maps(fq,mt,damp,rtol=tol)
    D=np.vstack((tail[:,:4],[1.,0.,0.,0.],[0.,1.,-ell/EI,0.]))
    rhs=-np.vstack((tail[:,4:],np.zeros((2,7))))
    x=solve(D,rhs)
    g=cut[:4]@x+cut[4:]
    h=transfer(fq,ell,damp,mt)
    proj=old[0]+h*old[1]
    rel=norm(g-proj)/max(1.,norm(g))
    res=norm(D@x-rhs)/(norm(D)*norm(x)+norm(rhs))
    return g,x[2],rel,res
def unit():
    stat=hermite.unit()
    assert abs(EI-hermite.B0)<1.e-8
    for ell in ALL:
        m,r,err,res=boundary(0.,ell)
        np.testing.assert_allclose(m.real[:4],[0,0,.25,.75],rtol=0.,atol=1.e-11)
        np.testing.assert_allclose(r.real[:4],[.25,.75,1.25,1.75],rtol=0.,atol=1.e-11)
        assert abs(transfer(0.,ell))<1.e-10
        assert err<1.e-10 and res<1.e-12
    for fq in AUG:
        for ell in ALL:
            g,r,err,res=boundary(fq,ell)
            assert err<1.e-10 and res<1.e-12
    fs=modes(350.)
    hi=solve_beam(0.,1,fs)
    for ell in ALL:
        for j in range(2):
            assert norm(hi[ell][j]-boundary(0.,ell)[j])<1.e-11
    stat.update(EI_MNm2=EI,continuous_modes_Hz=fs.tolist(),dynamic_conditions=len(AUG)*len(ALL))
    return stat
def row_error(ref,vals):
    return norm(ref-vals)/max(1.,norm(ref))
def main(dest,trial=False):
    out=Path(dest)/'calculations/beam'
    report=dict(start=utc(),mpmath=mpmath.__version__,trial=trial,environment=env(),static=unit())
    fs=modes(350.)
    arows=[];freqonly=[];audit=[];magnitudes=[];checks=[]
    for freq in ([3/26,3/13,.24]if trial else AUG):
        s,t=port(freq)
        for ell in ALL:
            g,r,e,b=boundary(freq,ell)
            g2,r2,_,_=boundary(freq,ell,tol=1.e-13)
            h=transfer(freq,ell)
            x=header(freq,ell)
            assert abs(1.+ell*s)>1.e-4
            freqonly.append(dict(x,k_MNm_per_rad='fixed' if ell==0 else EI/ell,
                     s_real_inv_m=s.real,s_imag_inv_m=s.imag,t_real_inv_m=t.real,t_imag_inv_m=t.imag,
                     h_re=h.real,h_im=h.imag,abs_h=abs(h),denominator=abs(1+ell*s),
                     port_relative=e,boundary_residual=b,ode_m_error=row_error(g2,g),ode_r_error=row_error(r2,r)))
            for j in range(7):
                arows.append(dict(x,family='P4'if j<4 else 'W3',load=(j%4)+1,
                     M_re_MNm=g[j].real,M_im_MNm=g[j].imag,R_re_MNm=r[j].real,R_im_MNm=r[j].imag))
            assert max(row_error(g2,g),row_error(r2,r))<2.e-10
        print('Direct rows',freq)
        mats={}
        for level in ([1,2]if trial else [1,2,4,8]):

            if level<=4:
                for key,poles in [('double_discrete',None),('double_common',fs)]:
                    f,output=hermite.row(freq,level,fixed_poles=poles)
                    for ell,(m,r,res,misfit)in output.items():
                        g,tgt,_,_=boundary(freq,ell)
                        rec=dict(header(freq,ell),refinement=level,elements=level*44,solver=key,f1_Hz=f[0],f2_Hz=f[1],
                            err_M=row_error(g,m),err_R=row_error(tgt,r),scaled_residual=res,base_residual=misfit,
                            max_abs_equilibrium='',max_diff_high='')
                        audit.append(rec)
                        mats[(level,ell,key)]=(m,r,rec)
                        assert res<1.e-12 and misfit<1.e-8 and max(rec['err_M'],rec['err_R'])<2.e-5
            output=solve_beam(freq,level,fs)
            for ell,(m,r,res)in output.items():
                g,tgt,_,_=boundary(freq,ell)
                rec=dict(header(freq,ell),refinement=level,elements=level*44,solver='hp_common',f1_Hz=fs[0],f2_Hz=fs[1],
                          err_M=row_error(g,m),err_R=row_error(tgt,r),scaled_residual='',base_residual='',
                          max_abs_equilibrium=res,max_diff_high='')
                audit.append(rec)
                mats[(level,ell,'hp_common')]=(m,r,rec)
                if level<=4:
                    p,q,tmp=mats[(level,ell,'double_common')]
                    tmp['max_diff_high']=max(row_error(m,p),row_error(r,q))
                assert res<1.e-23
                if level==8:assert max(rec['err_M'],rec['err_R'])<2.e-9
                for j,tag in enumerate(['M','R']):
                    vec=(m,r)[j]
                    for i in range(7):
                        magnitudes.append(dict(header(freq,ell),level=level,type=tag,load=i+1,
                                      real_MNm=vec[i].real,imag_MNm=vec[i].imag))
            if freq in (.24,3/13) and level==max([1,2]if trial else[1,2,4,8]):
                high=solve_beam(freq,level,fs,dps=58)
                diff=max(float(np.max(abs(high[ell][j]-output[ell][j])))for ell in ALL for j in range(2))
                report.setdefault('precision_38_vs_58_MNm',{})[str(freq)]=diff
                assert diff<1.e-13
        if not trial:
            for ell in ALL:
                for j,tag in enumerate(['M','R']):
                    vals=[mats[(k,ell,'hp_common')][j]for k in (1,2,4,8)]
                    norms=[norm(b-a)for a,b in zip(vals[:-1],vals[1:])]

                    e=[math.log(a/b,2.)for a,b in zip(norms[:-1],norms[1:])]
                    ref=boundary(freq,ell)[j]
                    checks.append(dict(header(freq,ell),target=tag,D12_MNm=norms[0],D24_MNm=norms[1],D48_MNm=norms[2],
                                       p124=e[0],p248=e[1],extrapolated_error=row_error(ref,vals[-1]+(vals[-1]-vals[-2])/15)))
                    assert 3.7<e[1]<4.3
        print('Finite elements',freq)
    for label,rows in [('transfers',freqonly),('load_rows',arows),('convergence',audit),('high_precision',magnitudes),('order',checks)]:
        if rows:table(out/(label+'.csv'),rows)
    report.update(finished=utc(),rows=len(audit),max_port=max(t['port_relative']for t in freqonly),
            high_precision_finest=max(max(t['err_M'],t['err_R'])for t in audit if t['refinement']==(2 if trial else 8)))
    save_json(out/'validation.json',report);print(report)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--trial',action='store_true')
    p.add_argument('--results',type=Path,default=OUT)
    q=p.parse_args()
    main(q.results,q.trial)

