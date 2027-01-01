from pathlib import Path
from itertools import combinations,product
from functools import lru_cache
from decimal import Decimal as D
from collections import defaultdict
import csv,sys,math,json,hashlib,time,os
for envname in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[envname]='1'
import numpy as np
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--out',required=True,type=Path)
dest=parser.parse_args().out.resolve()
P=Path(__file__).resolve().parents[1]
if dest.exists() or dest.is_relative_to(P.parent):
    raise ValueError('Choose a new output folder outside the source tree')
dest.mkdir(parents=True)
files={}
def rows(name):
    p=P/(name+'.csv')
    files[name]=hashlib.sha256(p.read_bytes()).hexdigest()
    with p.open('r',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def arms(lo,hi,c,s):

    return (int(hi>=c+s)-int(hi<c),int(lo>c)-int(lo<=c-s))
assert [arms(x,x,230,11.5)for x in [218.5,229,230,231,241.5]]==[(-1,-1),(-1,0),(0,0),(0,1),(1,1)]
assert arms(229,231,230,11.5)==(0,0)
assert arms(230,241.5,230,11.5)==(1,0)

p,=[u for u in rows("plot_data/Figure_28/c")if u['family']=='W3' and float(u['ell_m'])==22.5]
H=complex(float(p['h_re']),float(p['h_im']))
a=1.28;u=.45;v=.25
peaks=[abs(a+H*complex(u,s*v))for s in [1,-1]]
assert max(abs(x-float(p[y]))for x,y in zip(peaks,['positive_MNm','negative_MNm']))<1e-11
assert abs((peaks[0]**2-peaks[1]**2)+4*a*H.imag*v)<1e-11
assert peaks[1]<.9 and peaks[0]>1.1

R="results/calculations/"
E=(7.5,10.,22.5,30.)
Q={r['quantity']:(float(r['lower'])+float(r['upper']))*.5 for r in rows(R+'range/extrema')}
K=[complex(Q[f'K{h}_Re'],Q[f'K{h}_Im'])for h in (1,2)]
A=[complex(Q[f'A{h}_Re'],Q[f'A{h}_Im'])for h in (1,2)]
def gains(ell):return np.array([abs(k/(20/ell-z))for k,z in zip(K,A)])
worst=20/A[1].real
G=max(gains(m)[1]for m in E);Gstar=gains(worst)[1]
assert 22.5<worst<30 and abs(worst-Q['worst_length_m'])<2e-8
assert abs(G-Q['second_four'])<2.e-8 and abs(Gstar-Q['second_all'])<2.e-8
sched,=[v0 for v0 in rows(R+'range/gains')if v0['scope']=='four'and v0['scheme']=='six_long']
ticks=[int(k)for k in sched['ticks'].split()]
assert len(ticks)==len(set(ticks))==6
q=2*np.pi*3*np.array(ticks)/520.
S=np.column_stack([np.cos(q),-np.sin(q),np.cos(2*q),-np.sin(2*q)])
factors={ell:0. for ell in E};kept=0;mindet=1.e10;maxerr=0.
for j in combinations(range(6),4):
    mat=S[list(j)]
    mindet=min(mindet,abs(np.linalg.det(mat)))
    for s in product([-1.,1.],repeat=4):
        t=np.linalg.solve(mat,s)
        maxerr=max(maxerr,float(max(abs(mat@t-np.asarray(s)))))
        if max(abs(S@t))>1+1.e-10:continue
        kept+=1
        r=[math.hypot(t[0],t[1]),math.hypot(t[2],t[3])]
        for ell in E:factors[ell]=max(factors[ell],float(gains(ell)@r))
assert mindet>1.e-7 and maxerr<1.e-10 and kept>0
diam=2*.005*max(factors.values())
assert diam<.1 and .05/Gstar<.005<.05/G
w=[r for r in rows(R+'range/interior')if abs(float(r['ell_m'])-worst)<1e-7]
assert len(w)==2 and max(float(x['norm'])for x in w)<1
assert len(set(float(x['M_MNm'])for x in w))==1
z=[complex(float(x['r_re']),float(x['r_im']))for x in w]
assert max(map(abs,z))<=.005+1e-11 and abs(sum(z))<1e-10
wv=[abs(float(row['M_MNm'])+K[1]/(20/worst-A[1])*r)for row,r in zip(w,z)]
assert max(abs(x-float(row['peak_MNm']))for x,row in zip(wv,w))<2e-8
assert min(wv)<1 and max(wv)>1.1

T=R+'Z/'
sig=rows(T+'signals');tags=[x['tag']for x in sig];N=len(tags)
assert len(set(tags))==N==128
X={x['tag']:(D(x['M']),D(x['R']))for x in sig}
AOK={}
for r in rows(T+'obligations'):
    p=r['tag'];e=float(r['ell']);assert (p,e)not in AOK and D(r['old'])==X[p][0]
    levels=[D(r[k])for k in ('standard','refined','native')]
    ll,hh=arms(min(levels),max(levels),D('230'),D('11.5'))
    assert (ll,hh)==(int(r['lower']),int(r['upper']))and ll<=hh
    AOK[p,e]=(ll,hh)
assert len(AOK)==512
def below(i,j):return X[i][0]<=X[j][0]and X[i][1]<=X[j][1]
edges=set();comparable=set()
for p,q in product(tags,repeat=2):
    if p==q or not below(p,q):continue
    pair=tuple(sorted((tags.index(p),tags.index(q))))
    comparable.add(pair)
    if any(AOK[p,e][0]>AOK[q,e][1]for e in E):edges.add(pair)


g=[0]*N
for i,j in edges:g[i]|=1<<j;g[j]|=1<<i
def bits(x):
    while x:
        v=x&-x
        yield v.bit_length()-1
        x-=v
@lru_cache(None)
def solve(m):
    if not m:return 0
    todo=0;degree=0;pivot=0
    for i in bits(m):
        nb=g[i]&m;cnt=nb.bit_count()
        if not cnt:continue
        todo|=1<<i
        if cnt==1:return nb|solve(m&~nb&~(1<<i))
        if cnt>degree:degree=cnt;pivot=i
    if not degree:return 0
    part=1<<pivot;fringe=part
    while fringe:
        j=(fringe&-fringe).bit_length()-1
        addition=(g[j]&todo)&~part
        fringe=(fringe^(1<<j))|addition;part|=addition
    if part!=todo:return solve(part)|solve(todo^part)
    bit=1<<pivot;neigh=g[pivot]&todo
    left=bit|solve(todo^bit)
    if left.bit_count()<=degree:return left
    right=neigh|solve(todo&~neigh&~bit)
    return min((left,right),key=int.bit_count)
cover=solve((1<<N)-1)
assert all(cover&((1<<x)|(1<<y)) for x,y in edges)
removed={tags[i] for i in bits(cover)}
def low(p,e):return max([-1]+[AOK[q,e][0]for q in tags if q not in removed and below(q,p)])
assignment={(p,e):low(p,e)for p in tags for e in E}
assert all(assignment[p,e]<=assignment[q,e]for p,q in product(tags,repeat=2)if below(p,q)for e in E)
def fails(p,e,x):
    l,h=AOK[p,e];return x<l or x>h
failed={p for (p,e),x in assignment.items() if fails(p,e,x)}
assert failed==removed
bad=defaultdict(set);seen=set()
for row in rows(T+'decisions'):
    method=row['method'];p=row['tag'];e=float(row['ell']);sigkey=(method,p,e)
    assert sigkey not in seen;seen.add(sigkey)
    margin=D(row['guard'])*D(row['scale']);dist=D(row['forecast'])-230
    action=int(dist>margin)-int(dist< -margin)
    assert action==int(row['action'])
    fail=fails(p,e,action)
    assert fail==bool(int(row['bad']))
    if fail:bad[method].add(p)
bt={k:len(v)for k,v in bad.items()}
assert len(seen)==1024 and bt=={'spectrum':18,'finite':2}
assert (len(comparable),len(edges),len(failed))==(6257,411,31)
for r in rows(T+'ladder'):
    if r['scheme']=='MR':
        assert int(r['g_min'])==len(failed) and int(r['fail'])==bt[r['method']]

ww=rows('plot_data/Figure_49/b_ranks');wpaths={x['tag']for x in ww}
assert wpaths.isdisjoint(tags) and len(wpaths)==80
eligible=set();miss=defaultdict(set);seen=set();attained={}
for row in ww:
    path=row['tag'];kind=row['method'];key=path,float(row['ell']),int(row['limit_Nm'])
    assert (kind,key)not in seen;seen.add((kind,key))
    hit=bool(int(row['attained']));assert attained.setdefault(key,hit)==hit
    if hit:
        eligible.add(path)
        if int(row['first'])>5:miss[kind].add(path)
wt={k:len(v)for k,v in miss.items()}
assert len(seen)==80*4*2*4 and len(eligible)==53 and wt['old']==32 and wt['spectrum']==1 and wt['finite']==3
both=len(miss['finite']|miss['spectrum']);assert both==3
answer=json.dumps(dict(python=sys.version.split()[0],numpy=np.__version__,data=files,
  phase_peaks_MNm=peaks,continuous_error_limits_kNm=[50/G,50/Gstar],harmonics=2,request_lengths_m=E,worst_length_m=worst,interval_pair_MNm=wv,
  reaction_times_s=[x*.05 for x in ticks],vertices_checked=240,vertices_retained=kept,min_det=mindet,linear_solve_residual=maxerr,
  diameter_upper_MNm=diam,gains=factors,requests=len(AOK),paths=N,comparable=len(comparable),conflicts=len(edges),cover=len(removed),cover_solution=sorted(removed),
  recursion_states=solve.cache_info().currsize,forecast_failures=bt,forecast_failures_by_id={k:sorted(v)for k,v in bad.items()},
  W=dict(paths=len(wpaths),eligible=len(eligible),misses=wt,one_or_both_lists_fail=both)),indent=2)
(dest/'Comparisons.json').write_text(answer+'\n',encoding='utf8')
print('Introductory comparisons complete')
