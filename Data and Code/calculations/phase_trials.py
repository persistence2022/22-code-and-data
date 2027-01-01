import argparse,itertools,time,sys
from pathlib import Path
from phase_beam import F,L,port,transfer,boundary,maps,system
from policy_trials import peaktime,inputs,vec,pair,FREQ
from schedule_cover import basis
from common import table,save_json,OUT,read_json,utc,np
from numpy.linalg import norm
from scipy.optimize import brentq
CASES=[('W3',1.28,.45,.25),('P4',.518,.24,.30)]
def threshold_points(m,r,s,t,level):
    p=m*s+r*t
    coef=[abs(p)**2-level**2*abs(s)**2,2*(m*p.real-level**2*s.real),m*m-level**2]
    pts=np.roots(coef)
    return [float(v.real)for v in pts if abs(v.imag)<1.e-10 and 0.<v.real<40]
def phase_cases(out):
    load=[];sweep=[];act=[];breaks=[];traces=[];sens=[];inputsizes=[]
    for fam,m,b,g in CASES:
        A=system(fam,(.24,)).old[0,:2]
        j=0 if fam=='P4'else 4
        for sign in (1,-1):
            r=b+sign*1j*g
            cmd=np.array([m,r])
            u=np.linalg.lstsq(A,cmd,rcond=None)[0]
            u2=A.conj().T@np.linalg.solve(A@A.conj().T,cmd)
            assert norm(u)<.98 and norm(u-u2)<1.e-10
            assert norm(A@u-cmd)<1.e-12
            for i,v in enumerate(u):
                load.append(dict(family=fam,sign=sign,index=i+1,real=v.real,imag=v.imag,load_norm=norm(u),moment_MNm=m,
                                 reaction_re_MNm=b,reaction_im_MNm=sign*g,residual=norm(A@u-cmd)))
            for l in L:
                h=transfer(.24,l);c=m+h*r
                d=boundary(.24,l)[0][j:j+len(u)]@u
                phase=2*np.pi*np.arange(500)*6/500
                z=np.exp(1j*phase)
                new=abs((c*z).real);R=abs((r*z).real)
                act.append(dict(family=fam,sign=sign,ell_m=l,norm=norm(u),old_M_MNm=m,old_R_MNm=abs(r),old_R_clock_MNm=max(R),
                              signed_at_zero_MNm=b,changed_real=c.real,changed_imag=c.imag,continuous_MNm=abs(c),clock_MNm=max(new),
                              old_instant_MNm=abs(c.real),clock_peak_s=float(new.argmax()/20),port_error=abs(d-c)))
                assert abs(c-d)<1.e-10
                if l==22.5:
                    assert (max(new)>1.1 if sign==1 else abs(c)<.9)
                    for i,v0 in enumerate(z):
                        traces.append(dict(family=fam,sign=sign,t_s=i/20,M_MNm=(m*v0).real,R_MNm=(r*v0).real,
                                       changed_MNm=(c*v0).real))
            s,t=port(.24)
            for q in [.9,1.,1.1]:
                for x in threshold_points(m,r,s,t,q):
                    fun=lambda ell:abs(m+transfer(.24,ell)*r)-q
                    x2=brentq(fun,max(0.,x-1.e-3),x+1.e-3,xtol=1.e-13)
                    assert abs(x-x2)<1.e-9 and abs(fun(x))<1.e-10
                    breaks.append(dict(family=fam,sign=sign,threshold_MNm=q,ell_m=x,local_check_m=x2))
        for ell in np.linspace(0.,40.,1601):
            h=transfer(.24,ell)
            p,q=[abs(m+h*(b+1j*sgn*g))for sgn in (1,-1)]
            err=abs(p*p-q*q+4*m*g*h.imag)
            assert err<1.e-12
            sweep.append(dict(family=fam,ell_m=ell,h_re=h.real,h_im=h.imag,positive_MNm=p,negative_MNm=q,
                              square_gap=p*p-q*q,formula=-4*m*g*h.imag,error=err))
        for f in F:
            a=system(fam,(f,)).old[0,:2];u=np.linalg.pinv(a)
            cost=max(norm(u@[m,b+1j*sgn*g])for sgn in (1,-1))
            for l in L:
                h=transfer(f,l)
                inputsizes.append(dict(family=fam,f_Hz=f,ell_m=l,maximum_norm=cost,condition=np.linalg.cond(a),attainable=int(cost<=1),
                            h_im=h.imag,plus_MNm=abs(m+h*(b+1j*g)),minus_MNm=abs(m+h*(b-1j*g))))


        for zeta in (0.,.25,.5,.75,1.,1.25,1.5,2.,3.):
            h=transfer(.24,22.5,zeta)
            a=system(fam,(.24,),350.,zeta).old[0,:2];u=np.linalg.pinv(a)
            cost=max(norm(u@[m,b+1j*sgn*g])for sgn in (1,-1))
            pp,mm=[abs(m+h*(b+1j*sgn*g))for sgn in (1,-1)]
            if zeta==0:assert abs(h.imag)<1.e-13 and abs(pp-mm)<1.e-12
            sens.append(dict(family=fam,damping_factor=zeta,peak_plus_MNm=pp,peak_minus_MNm=mm,
                      h_re=h.real,h_im=h.imag,budget_needed=cost,attainable=int(cost<=1)))

    for i in range(0,len(act),8):
        for j in range(4):
            assert abs(act[i+j]['old_R_clock_MNm']-act[i+j+4]['old_R_clock_MNm'])<1.e-12
    for label,data in [('load_witness',load),('length_scan',sweep),('single',act),('crossings',breaks),('tone_series',traces),
                       ('damping',sens),('cost_map',inputsizes)]:table(out/(label+'.csv'),data)
    return dict(max_square_identity=max(v['error']for v in sweep),max_direct=max(v['port_error']for v in act),roots=len(breaks))
def single_lag(out):
    rec=[];detail=[]
    k=np.rint(np.array(F)*25).astype(int)
    H=np.array([[transfer(f,ell)for ell in L]for f in F])
    for tick in range(1,501):
        t=2*np.pi*k*tick/500
        bad=(2*k*tick)%500==0
        sn=np.where(bad,1.,np.sin(t))
        vals=[]
        for a,b,c in itertools.product([-1,1],repeat=3):
            vals.append(abs(a+H*(b+1j*((np.cos(t)*b-c)/sn)[:,None])))
        gain=np.stack(vals).max(axis=0)
        for j,f in enumerate(F):
            for i,ell in enumerate(L):
                detail.append(dict(tick=tick,seconds=tick/20,f_Hz=f,ell_m=ell,singular=int(bad[j]),amplification=''if bad[j]else gain[j,i]))
        j,i=np.unravel_index(np.argmax(gain),gain.shape)
        rec.append(dict(tick=tick,seconds=tick/20,singular_frequencies=int(bad.sum()),factor=''if bad.any()else gain[j,i],
                  controlling_Hz=''if bad.any()else F[j],controlling_m=''if bad.any()else L[i]))
    best=min(r['factor']for r in rec if r['factor']!='')
    ticks=[r['tick']for r in rec if r['factor']!=''and abs(r['factor']-best)<1.e-10]
    assert ticks==[20,270]
    table(out/'lag.csv',rec);table(out/'lag_details.csv',detail)
    return dict(best=best,lags_s=[j/20 for j in ticks],nonsingular=sum(v['factor']!=''for v in rec))
def two_tone_sweep(out,trial=False):


    b=basis(3*np.arange(520));m=.995
    grid=[(i,j)for i in range(1,520)for j in range(i+1,520)]
    if trial:grid=grid[:1000]
    rows=[];hist=[];examples=[]
    inv=[np.linalg.inv(maps(f)[0][:2,4:6])for f in FREQ]
    H=np.array([[transfer(f,l)for l in (22.5,30.)]for f in FREQ])
    peak_m=m*b[:,2]
    for start in range(0,len(grid),1024):
        I=np.array(grid[start:start+1024],dtype=int)
        A=b[np.c_[np.zeros(len(I),int),I]]
        null=np.stack([(-1)**k*np.linalg.det(np.delete(A,k,axis=2))for k in range(4)],axis=1)
        assert min(norm(null,axis=1))>1.e-10
        r=null*(.11/np.max(abs(null@b.T),axis=1))[:,None]
        obs=np.max(abs(np.einsum('nij,nj->ni',A,r)),axis=1)
        assert max(obs)<1.e-11
        u=r[:,0]+1j*r[:,1];v=r[:,2]+1j*r[:,3]
        costs=[]
        for sign in (1,-1):
            x1=inv[0][:,1]*u[:,None]*sign
            x2=inv[1][:,0]*m+inv[1][:,1]*v[:,None]*sign
            costs.append(norm(np.c_[x1,x2],axis=1))
        cost=np.maximum(*costs)
        assert max(cost)<.989 and min(abs(v))>.0423 and max(abs(v))<.1101
        proj=np.abs((H[1]*v[:,None]).real)/abs(v[:,None])
        ratios=proj/np.array([5.2,2.75])
        col=np.argmax(ratios,axis=1);h=H.T[col]
        assert min(ratios.max(axis=1))>1
        d=np.c_[u*h[:,0],v*h[:,1]]
        field=np.c_[d[:,0].real,d[:,0].imag,d[:,1].real,d[:,1].imag]@b.T
        pp=np.max(abs(peak_m+field),axis=1);pm=np.max(abs(peak_m-field),axis=1)
        assert min(np.maximum(pp,pm))>1.1029 and max(np.minimum(pp,pm))<.8953
        for n,(i,j)in enumerate(I):
            rows.append(dict(first_tick=i,second_tick=j,ell_m=[22.5,30.][col[n]],load_norm=cost[n],
                    v_MNm=abs(v[n]),sample_residual=obs[n],positive_MNm=pp[n],negative_MNm=pm[n],
                    margin_MNm=min(max(pp[n],pm[n])-1.1,.9-min(pp[n],pm[n]))))
            if (i,j)in ((1,2),(20,40),(74,148),(104,208),(130,260),(260,390),(17,389)):
                rs=r[n]
                y=np.linalg.svd(A[n],full_matrices=True)[2][-1]
                residual=min(norm(rs/norm(rs)-y),norm(rs/norm(rs)+y))
                assert residual<5.e-10
                examples.append(dict(**rows[-1],u_re=u[n].real,u_im=u[n].imag,v_re=v[n].real,v_im=v[n].imag,svd_error=residual))
                for k in range(520):
                    hist.append(dict(first_tick=i,second_tick=j,ell_m=rows[-1]['ell_m'],t_s=k/20,
                        sampled=int(k in (0,i,j)),M_MNm=peak_m[k],R_MNm=b[k]@rs,
                        plus_MNm=peak_m[k]+field[n,k],minus_MNm=peak_m[k]-field[n,k]))
    table(out/'three_clock.csv',rows);table(out/'null_pairs.csv',examples)
    table(out/'null_series.csv',hist)
    return dict(count=len(rows),min_sampled_margin_MNm=min(v['margin_MNm']for v in rows),
         max_load_norm=max(v['load_norm']for v in rows),max_sample_residual=max(v['sample_residual']for v in rows),
         length22_5=sum(v['ell_m']==22.5 for v in rows),svd_examples=len(examples))
def main(dest,trial=False):
    out=dest/'calculations/phase'
    info=dict(start=utc(),trial=trial)
    info.update(phase=phase_cases(out),lag=single_lag(out),two_tone=two_tone_sweep(out,trial),finish=utc())
    save_json(out/'tests.json',info);print(info)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--trial',action='store_true');p.add_argument('--results',type=Path,default=OUT)
    args=p.parse_args();main(args.results,args.trial)

