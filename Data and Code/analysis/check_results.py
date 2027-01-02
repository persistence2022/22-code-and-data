from pathlib import Path
from functools import lru_cache
from fractions import Fraction as Fr
from collections import Counter,defaultdict
from itertools import combinations,product
from statistics import mean,median
from decimal import Decimal,ROUND_HALF_UP
from math import comb,isclose,prod
import sys,os,csv,hashlib,json,datetime,argparse
for k in ['MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
import numpy as np
from scipy.stats import beta
if not __debug__:raise RuntimeError('Run without -O')
base=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser(description='Independent arithmetic checks using the supplied section data. No solver calls.')
ap.add_argument('phase',choices=['unit','small','full'])
ap.add_argument('--out',type=Path,required=True)
opt=ap.parse_args()
out=opt.out.resolve()
assert not out.exists() and not out.is_relative_to(base.parent)
out.mkdir(parents=True)
stamp=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
start=stamp()
sources={};records=[]
def digest(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def source(rel):
 p=base/rel
 sources[rel]=digest(p)
 return p
@lru_cache(None)
def rows(rel):
 with source('results/'+(''if rel[0]=='!'else'calculations/')+rel.lstrip('!')+'.csv').open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def check(sec,item,val,expected=None):
 if expected is not None:assert val==expected,(sec,item,val,expected)
 records.append(dict(section=sec,test=item,result=json.dumps(val,ensure_ascii=False,separators=(',',':'),default=str),target=''if expected is None else json.dumps(expected,separators=(',',':'),default=str)))
def write(name,items):
 with (out/(name+'.csv')).open('x',newline='',encoding='utf-8-sig')as f:
  w=csv.DictWriter(f,list(items[0]));w.writeheader();w.writerows(items)
def end():
 write('Checks',records)
 assert all(digest(base/k)==v for k,v in sources.items())
 rec=dict(start=start,end=stamp(),phase=opt.phase,tests=len(records),program=digest(__file__),sources=sources,outputs={p.name:digest(p)for p in out.glob('*.csv')})
 (out/'Evidence.json').write_text(json.dumps(rec,indent=2),encoding='utf-8')
 print('PASS',opt.phase,len(records),'checks',len(sources),'input files',flush=True)
def ui(x):return int(round(float(x)*1e6))
def testclose(x,y,t=1e-9):assert abs(x-y)<=t,(x,y)
def fmt(x,k=4):
 return str(Decimal(str(x)).quantize(Decimal(1).scaleb(-k),rounding=ROUND_HALF_UP))
def rkey(x):return x['tag'],float(x['ell'])
def tot(x,k):return sum(int(a[k])for a in x)
def rate(a,b,n):return (beta.ppf(.0125,a,n-a+1)if a else 0)-(beta.ppf(.9875,b+1,n-b)if b<n else 1)
def tail(a,b):return Fr(sum(comb(a+b,k)for k in range(a,a+b+1)),1<<(a+b))
def keep(points):
 best=10**8
 for u,v in sorted(set(points)):
  if v<best:yield u,v;best=v
def solve(adj,failed):


 live=sum(1<<i for i,v in enumerate(adj)if v)
 def count(m):return ((m&~failed).bit_count(),(m&failed).bit_count())
 @lru_cache(None)
 def visit(mask):
  todo=mask;degree=0
  while todo:
   token=todo&-todo;todo^=token
   neighbours=mask&adj[token.bit_length()-1]
   if not neighbours:mask^=token
   elif neighbours.bit_count()>degree:degree=neighbours.bit_count();v=token;nb=neighbours
  if degree==0:return ((0,0),)

  first=v;part=0
  while first:
   part|=first;rest=0
   while first:
    x=first&-first;rest|=adj[x.bit_length()-1];first^=x
   first=rest&mask&~part
  if part!=mask:
   return tuple(keep((x+u,y+v0)for x,y in visit(part)for u,v0 in visit(mask^part)))
  answer=[]
  for x in (v,nb):
   a,b=count(x)
   answer.extend((u+a,w+b)for u,w in visit(mask^x))
  return tuple(keep(answer))
 return visit(live),visit.cache_info().misses
c=230000000;tol=11500000
def actions(lo,hi):
 assert lo<=hi
 return tuple(k for k,b in [(-1,hi<c),(0,lo>c-tol and hi<c+tol),(1,lo>c)] if b)
def margins(lo,hi):
 return [v for a in actions(lo,hi)for v in ({-1:[c-hi],0:[lo-(c-tol),c+tol-hi],1:[lo-c]}[a])]
def tests():
 for k in [0,1,2,3,4,5]:

  edges=list(combinations(range(k),2))
  for g in range(0,1<<len(edges),1 if k<5 else 17):
   adj=[0]*k
   for z,(i,j)in enumerate(edges):
    if g>>z&1:adj[i]|=1<<j;adj[j]|=1<<i
   covers=[v for v in range(1<<k)if all(v>>i&1 or v>>j&1 for p,(i,j)in enumerate(edges)if g>>p&1)]
   for m in range(1<<k):
    assert solve(adj,m)[0]==tuple(keep(((v&~m).bit_count(),(v&m).bit_count())for v in covers))
 check('4.1','small graph comparison with direct subset enumeration',True)
 assert tail(0,0)==1 and tail(18,5)==Fr(5569,1048576)and tail(29,0)==Fr(1,2**29)
 assert actions(c,c)==(0,)and actions(c-tol,c-tol)==(-1,)and actions(c+tol,c+tol)==(1,)
 assert actions(c-tol,c)==()and actions(c,c+tol)==()
 check('4.3','strict thresholds and exact tails',True)
 for lo in range(c-tol-1,c+tol+2,1000000):
  for hi in [lo,lo+2,lo+12000000]:
   if not actions(lo,hi):continue
   d=min(margins(lo,hi));assert d>0
   assert actions(lo-d+1,hi+d-1)==actions(lo,hi)
   assert actions(lo-d,hi)!=actions(lo,hi)or actions(lo,hi+d)!=actions(lo,hi)
 check('4.3','closed boundary condition in Eq. (26)',True)
tests()
methods=['spectrum','finite'];lengths=[7.5,10.,22.5,30.]
if opt.phase=='unit':end();sys.exit()
n=128 if opt.phase=='full'else 12
sig=rows('Z/signals')[:n]
tags=[x['tag']for x in sig];subset=set(tags);keys=list(product(tags,lengths))
assert len(subset)==n
sol={rkey(x):x for x in rows('Z/obligations')if x['tag']in subset}
act={};sets3={};sets5={};shift=[];lost=[];failure=[];radius={};changed=defaultdict(set)
for k in keys:
 z=sol[k];values=[ui(z[h])for h in ('standard','refined','native')]
 lo,hi=min(values),max(values);assert (lo,hi)==(ui(z['lo']),ui(z['hi']))
 a0=actions(lo,hi);assert a0==tuple(range(int(z['lower']),int(z['upper'])+1)) and a0
 sets3[k]=a0;radius[k]=min(margins(lo,hi))
for x in rows('Z/decisions'):
 tag=x['tag'];k=rkey(x)
 if tag not in subset:continue
 f=x['method']
 scale=float(sol[k]['old'])*k[1]/15.
 testclose(scale,float(x['scale']))
 score=(float(x['forecast'])-230)/scale
 q=float(x['guard']);a0=int(score>q)-int(score< -q)
 assert int(x['action'])==a0 and int(a0 not in sets3[k])==int(x['bad'])
 act[f,k]=a0
for x in rows('census/result/cases'):
 k=rkey(x)
 if x['tag']not in subset:continue
 lo,hi=[int(x[k1])for k1 in ('old_lo_Nm','old_hi_Nm')]
 assert (lo,hi)==(ui(sol[k]['lo']),ui(sol[k]['hi']))and radius[k]==int(x['distance_Nm'])
 m0,m1=int(x['common_Nm']),int(x['native_Nm']);assert m0<=m1
 vals=[lo,hi]+([m0,m1]if x['clock']=='joint'else [m1 if x['clock']=='native'else m0]);u,v=min(vals),max(vals)
 a=actions(u,v);assert a and a==tuple(map(int,x['permitted'].split()))
 if a!=sets3[k]:changed[x['clock']].add(k)
 if x['clock']!='joint':continue
 sets5[k]=a
 dis=max(lo-u,v-hi);assert dis==int(x['excursion_Nm'])
 delta=set(sets3[k])-set(a);assert len(delta)<=1
 shift.append((dis,dis>=radius[k],x['batch']))
 if delta:lost.append((k,delta.pop(),x['batch']))
assert len(sets3)==len(sets5)==n*4 and len(act)==n*8
check('4.1,4.3','three readings, two added readings and fixed decisions checked per request',n*4)
if n==128:
 check('4.3','expanded, reached nearest distance, action losses, low and deferral',[sum(d>0 for d,u,k in shift),sum(u for d,u,k in shift),len(lost),sum(j==-1 for k,j,a in lost),sum(j==0 for k,j,a in lost)],[460,23,9,4,5])
 assert changed['common']==changed['native']==changed['joint']
 check('4.3','furthest rank of a lost action',max(sorted(radius,key=radius.get).index(k)+1 for k,j,a in lost),55)
 check('4.3','losses in first allocation and expansions in final batch',[sum(a=='first'for k,j,a in lost),sum(a=='last'and d>0 for d,u,a in shift)],[9,340])
 check('4.3','distance margin count and largest excursion in N m',[sum(r<=3000000 for r in radius.values()),max(x[0]for x in shift)],[120,3841960])
 z0=[x for x in rows('census/result/cases')if x['clock']=='joint']
 cell=lambda x:(int(x['U']),int(x['H']),float(x['ell']))
 N=Counter(map(cell,z0));size=Counter(cell(q)for q in z0 if q['batch']=='first')
 num=Counter(cell(q)for q in z0 if rkey(q)in changed['joint'])
 for j,(exp,p) in enumerate([(9*Fr(384,512),Fr(comb(128,9),comb(512,9))),(sum((1-Fr(size[k],N[k]))*v for k,v in num.items()),prod(Fr(comb(size[k],v),comb(N[k],v))for k,v in num.items()))]):
  check('4.3','expected misses and probability of complete capture '+['uniform','quota matched'][j],[fmt(float(exp)),format(float(p),'.4e')],[['6.7500','3.0706e-06'],['6.6759','3.2095e-06']][j])
def cells(es):
 pairs=[(act['spectrum',k],act['finite',k],a)for k,a in es.items()]
 assert all(not b or a==b for a,b,allowed in pairs)
 return [sum(not a for a,b,r in pairs)]+[sum(bool(a) and bool(b)==shared and (a in r)==ok for a,b,r in pairs)for shared in (True,False)for ok in (True,False)]
bad={}
for label,qset in [('original',sets3),('complete',sets5)]:
 dest=label=='complete'
 check('4.3'if dest else'4.1','Table S2 '+label,cells(qset),([13,453,3,24,19]if dest else[13,454,2,26,17])if n==128 else None)
 compulsory=[k for k,v in qset.items()if 0 not in v]
 assert all(act[m,k]in qset[k]for k in compulsory for m in methods)
 if n==128:
  assert len(compulsory)==(305 if dest else 300)
  if not dest:assert len({x for x,y in compulsory})==106
 for j,m in enumerate(methods):
  err=[k for k,v in qset.items()if act[m,k]not in v]
  fail={k[0]for k in err};bad[m,label]=sum(1<<tags.index(x)for x in fail)
  nbad=len(fail);L=beta.ppf(.025,nbad,n-nbad+1)if nbad else 0;U=beta.ppf(.975,nbad+1,n-nbad)if nbad<n else 1
  check('4.3'if dest else'4.1',label+' '+m+' errors, failed paths, fraction and exact interval',[len(err),nbad,nbad/n,float(L),float(U)])
  if not dest and n==128:
   assert [fmt(100*x)for x in [nbad/n,L,U]]==[['14.0625','8.5523','21.3115'],['1.5625','0.1898','5.5303']][j]
   assert [sum(act[m,k]==d for k in err)for d in (-1,1)]==[[17,2],[2,0]][j]
schemes=['M','MR','MR_UH','MR_UH_sync'];samples=[];allcounts=[]
for order,scheme in enumerate(schemes):
 def precedes(a,b):
  if order>=2 and (a['U'],a['H'])!=(b['U'],b['H']):return False
  return all(ui(a[col])<=ui(b[col]) for col in (['M']+(['R']if order else [])+(['R_at_M']if order==3 else [])))
 ordered=[(i,j)for i in range(n)for j in range(n)if i!=j and precedes(sig[i],sig[j])]
 for label,restrictions in [('original',sets3),('complete',sets5)]:
  adj=[0]*n
  for i,j in ordered:
   if any(min(restrictions[tags[i],v])>max(restrictions[tags[j],v])for v in lengths):adj[i]|=1<<j;adj[j]|=1<<i
  count=sum(b.bit_count()for b in adj)//2
  if n==128 and label=='original':
   check('4.1',scheme+' ordered pairs and conflict edges',[len(ordered),count],[[8128,603],[6257,411],[1564,111],[1396,97]][order])
  for method in methods:
   mask=bad[method,label];m=mask.bit_count()
   ftr,iterations=solve(adj,mask)
   pts=[(a,m-v)for a,v in ftr]
   floor=min(a+m-b for a,b in pts)
   p=max(tail(a,b)for a,b in pts)
   best=min(rate(a,b,n) for a,b in pts)
   for a,b in pts:
    allcounts.append(dict(readings=label,method=method,scheme=scheme,comparator_only=a,predictor_only=b,comparator_failures=m+a-b,tail=str(tail(a,b)),component=rate(a,b,n)))
   if n==128:
    data=next(x for x in rows('census/result/orders') if (x['scope'],x['clock'],x['scheme'],x['method'])==(label,'joint',scheme,method))
    assert floor==int(data['floor'])and int(data['fail'])==m and Fr(data['tail_exact'])==p
    assert (int(data['a']),int(data['b']))in pts
    testclose(best,float(data['component_bound']),1e-11)
    if order==1 and label=='original':
     with source('Tables/Table_04.csv').open(encoding='utf-8-sig')as fi:q=list(csv.DictReader(fi))[methods.index(method)]
     assert fmt((floor-m)*100/n)==q['Difference'] and str(p)==q['Largest tail'].strip('$')
     assert fmt(100*best)==q['Component'].strip('$')
   samples.append(dict(readings=label,scheme=scheme,method=method,paths=n,comparables=len(ordered),edges=count,floor=floor,predictor_fail=m,gap=(floor-m)/n,worst_tail=str(p),tail_probability=float(p),lower=best,states=iterations))
   print(label,method,scheme,floor,p,iterations,flush=True)
write('Path_minima',samples);write('Nondominated_pairs',allcounts)
check('4.1,4.3','exact vertex cover comparisons for two reference sets',len(samples),16)
if opt.phase=='small':end();sys.exit()

def F(r,k):return float(r[k])
def by(key,field,value):return [x for x in rows(key)if x[field]==value]
ex=rows('Z/exchange')
for r in ex:
 K=rkey(r);d=F(r,'new_Nm')-F(r,'old_Nm')
 assert ui(sol[K][r['reference']])==F(r,'new_Nm')
 assert F(r,'lower_Nm')+F(r,'lower_gap_Nm')==d==F(r,'upper_Nm')-F(r,'upper_gap_Nm')
 assert (F(r,'lower_gap_Nm')==0)==(F(r,'upper_gap_Nm')==0)==bool(int(r['overlap']))
 assert min(F(r,'upper_gap_Nm'),F(r,'lower_gap_Nm'))>=0
 assert d==F(r,'at_old_Nm')+F(r,'reselect_Nm')==F(r,'at_new_Nm')-F(r,'reverse_Nm')
fine=by('Z/exchange','reference','refined')
check('4.2','shared maximum, two directions of reversal, distinct paths',[tot(fine,'overlap'),tot(fine,'flip'),tot(fine,'opposite_new')]+[len({x['tag']for x in fine if int(x[q])})for q in ('flip','opposite_new')],[22,204,145,82,65])
check('4.2','reversal count at three resolutions',[tot(by('Z/exchange','reference',z),'flip')for z in ('standard','refined')]+[tot(rows('Z/native'),'native_flip')],[202,204,207])
for col,scale,s in [('separation_s',1,[.1,.15,2.4,16.7]),('reselect_Nm',1e6,[4.3406,7.1635,18.7616,28.3662])]:
 check('4.2',col,[fmt(median(F(x,col)for x in fine if F(x,'ell')==l)/scale)for l in lengths],[fmt(v)for v in s])
for j,m in enumerate(methods):
 q=by('peak_audit/Z/requests','method',m);counts=Counter()
 for x in q:
  k=rkey(x);p0=F(x,'forecast');p=F(x,'refined');yh=F(x,'at_refined')
  assert p>=yh;testclose(p0-p,(p0-yh)-(p-yh))
  if int(x['bad']):
   if int(x['action'])==1:counts['high']+=1
   elif max(F(x,'at_standard'),yh)>=230:counts['first']+=1
   elif max(p,F(x,'standard'))>=230:counts['other']+=1
   else:assert F(x,'native')>=230;counts['native']+=1
 check('4.2',m+' zero time loss, first, other, native only, false high',[sum(F(x,'at_refined')==F(x,'refined')for x in q)]+[counts[k]for k in ('first','other','native','high')],[[338,11,4,2,2],[259,2,0,0,0]][j])
 lst=by('Z/path_windows','method',m)
 a0=[int(x['final_action_at'])for x in lst];p0=[int(x['final_peak_at'])for x in lst]
 check('4.2',m+' all actions and all peaks at radius zero, median radii in seconds',[a0.count(0),p0.count(0),median(a0)/20,median(p0)/20],[[73,1,0.,21.625],[61,0,.05,24.875]][j])
 succ=[len({q['tag']for q in by('Z/context','method',m)if q['policy']==p and int(q['bad'])})for p in ('at_old','window_only','frozen')]
 check('4.2',m+' failing paths in timing controls',succ,[[57,18,18],[58,3,2]][j])
 matches=[x for x in rows('subtick/Z_events')if x['method']==m and x['side']=='1']
 for q in matches:assert int(q['failed'])==len(q['failed_tags'].split())
 if j==0:
  span=sum(Fr(q['to_radius'])-Fr(q['from_radius']) for q in matches if int(q['failed'])==15 and q['domain']=='open')
  dur={k:sum(Fr(q['to_radius'])-Fr(q['from_radius']) for q in matches if int(q['failed'])==k and q['domain']=='open')for k in range(15,19)}
  better=sum(v for k,v in dur.items()if k<18)
  summary=next(x for x in rows('subtick/Z_summary')if x['method']==m and x['side']=='1')
  testclose(float(better)*50,float(summary['better_width_ms']));testclose(float(span)*50,float(summary['best_width_ms']))
  check('4.2','positive offset minimum, its total width and all improving widths in ms',[min(int(q['failed'])for q in matches),fmt(float(span)*50),fmt(float(better)*50)],[15,'3.7295','16.3642'])
  write('Spectral_timing', [dict(failures=k,improved=int(k<18),total_ms_exact=str(v*50),total_ms=float(v*50))for k,v in dur.items()])

def verify_offset_sides():
 pieces=[]
 gain_sides={}
 for cohort,n in [('J',100),('Y',80),('Z',128)]:
  for method in ['spectrum','finite']:
   gain_sides[(cohort,method)]=set()
   for side in [-1,1]:
    evs=[u for u in rows('subtick/'+cohort+'_events') if u['method']==method and int(u['side'])==side]
    summary=next(u for u in rows('subtick/'+cohort+'_summary') if u['method']==method and int(u['side'])==side)
    zero=int(evs[0]['failed'])
    assert zero==dict(J=(7,1),Y=(4,2),Z=(18,2))[cohort][int(method=='finite')]
    assert len(evs)%2 and Fr(evs[0]['from_radius'])==0 and Fr(evs[-1]['to_radius'])==1
    best=min(int(u['failed'])for u in evs)
    assert best==int(summary['min_fail'])
    lengths=defaultdict(Fr);points=Counter()
    for i,u in enumerate(evs):
     f=int(u['failed']);a1=Fr(u['from_radius']);a2=Fr(u['to_radius'])
     assert int(u['n'])==n and f==len(set(u['failed_tags'].split()))
     assert int(u['better'])==int(f<zero)
     if i:assert Fr(evs[i-1]['to_radius'])==a1
     if i%2:
      assert u['domain']=='open' and a2>a1
      lengths[f]+=(a2-a1)*50
     else:
      assert u['domain']=='point' and a1==a2
      points[f]+=1
     if f<zero:
      assert a1>0 or i%2
      gain_sides[(cohort,method)].add(side)
    better=sum(v for count,v in lengths.items()if count<zero)
    assert sum(lengths.values())==50
    testclose(float(better),float(summary['better_width_ms']))
    testclose(float(lengths[best]),float(summary['best_width_ms']))
    pieces.append(dict(cohort=cohort,paths=n,method=method,offset_sign=side,aligned=zero,minimum=best,
        improving_points=sum(v for f,v in points.items()if f<zero),improving_ms=float(better),minimum_ms=float(lengths[best]),
        improving_ms_exact=str(better),minimum_ms_exact=str(lengths[best])))
 check('4.2','improving sides by cohort J, Y and Z for spectral then finite memory',
       [sorted(gain_sides[(c0,m0)])for m0 in ('spectrum','finite')for c0 in 'JYZ'],[[1],[-1],[1],[1],[],[]])
 assert not set.intersection(*(gain_sides[(c0,'spectrum')]for c0 in 'JYZ'))
 check('4.2','smallest counts over both sides by cohort J, Y and Z for spectral then finite memory',
       [min(x['minimum'] for x in pieces if x['cohort']==c0 and x['method']==m0)for m0 in ('spectrum','finite')for c0 in 'JYZ'],[4,3,15,0,2,2])
 write('Timing_by_cohort',pieces)
verify_offset_sides()

co=by('!agreement/common','group','Z')
mat=by('!agreement/matched','group','Z')
check('4.2','failure excess across all common intervals',[min(int(q['delta'])for q in co),max(int(q['delta'])for q in co)],[0,3])
check('4.2','exceptions at matched answer counts',[int(x['answers'])for x in mat if int(x['delta'])<0],[439,440])
r=next(x for x in mat if x['answers']=='456')
check('4.2','at 456 answers, shared and failed paths',[int(r[q]) for q in ('shared','s_fail','f_fail')],[449,5,2])
for ref in ['standard','refined','native']:
 allmid=by('Z/interior/decomposition','reference',ref)
 t0=np.array([[F(r,k) for k in ('left_Nm','right_Nm','target_Nm','peak_mix_Nm','common_Nm','history_mix_Nm','alignment_loss_Nm','sign_loss_Nm','held_Nm','gain_Nm')] for r in allmid])
 le,ri,mid,B,w,z,L,G,H,I=t0.T
 assert np.array_equal((le+ri)/2,B)and np.array_equal(B-w,L)and np.array_equal(w-z,G)and np.array_equal(mid-B,-L-G+H+I)
 assert np.all(L>=0)and np.all(G>=0)and np.all(I>=0)
 for r in allmid:
  assert ui(sol[r['tag'],10.][ref])==F(r,'left_Nm')and ui(sol[r['tag'],22.5][ref])==F(r,'right_Nm')
 if ref=='native':
  check('4.3','Eq. (25) mean contributions in MN m',[fmt(float(v.mean()/1e6))for v in [-L,-G,H,I]],['-2.4447','0.0000','1.3249','0.5249'])
  check('4.3','below both, above both, reversals relative to mixed peak and to mean peak',[int((mid<np.minimum(le,ri)).sum()),int((mid>np.maximum(le,ri)).sum()),int((H*(H+I)<0).sum()),int(((mid-B)*(mid-B-I)<0).sum())],[29,9,10,7])
  for case in ['zt045','zt070']:
   with np.load(source('inputs/section_moments/'+case+'.npz'),allow_pickle=False)as q:
    assert list(q['lengths_m'])==[10.,16.25,22.5]
    a0,b0,c0=q['section_Nm']
   i=next(j for j,u in enumerate(allmid)if u['tag']==case)
   assert [abs(a0).max(),abs(b0).max(),abs(c0).max(),abs((a0+c0)/2).max(),((abs(a0)+abs(c0))/2).max()]==[le[i],mid[i],ri[i],z[i],w[i]]
   k0=abs(a0+c0).argmax();assert H[i]==abs(b0[k0])-z[i]and I[i]==mid[i]-abs(b0[k0])
   check('4.3',case+' endpoint peak separation in s, mismatch loss and target peak in MN m',[abs(int(abs(a0).argmax())-int(abs(c0).argmax()))/400,L[i]/1e6,mid[i]/1e6])
check('4.3','outside endpoint ranges under all three readings',sum(all(int(x['outside'])for x in by('Z/interior/decomposition','tag',u))for u in tags),36)
for x in rows('Z/interior/scores'):
 assert int(x['combined'])==len(set(x['failures'].split())|{u for i,u in enumerate(tags)if bad[x['method'],'original']>>i&1})
y=rows('Y/finer/measured')
check('4.3','four-mode cases Y and maximum excursion in N m',[len(y),tot(y,'changed'),max(int(q['excursion_Nm'])for q in y)],[320,6,2881240])

def sign(a):return int(a>0)-int(a<0)
def shapes(dx):
 d=[Fr(x)for x in dx];xs=list(map(Fr,[3,4,9,12]))
 mono=min(max([Fr(0)]+[s*(d[i]-d[j])for i,j in combinations(range(4),2)])for s in (-1,1))/2
 affine=max(abs(d[j]-((xs[k]-xs[j])*d[i]+(xs[j]-xs[i])*d[k])/(xs[k]-xs[i]))for i,j,k in combinations(range(4),3))/2

 slopes=sorted(set((d[j]-d[i])/(xs[j]-xs[i])for i,j in combinations(range(4),2)))
 y0=[[a-b*s for a,b in zip(d,xs)]for s in slopes]
 assert affine==min((max(y)-min(y))/2 for y in y0)

 def feasible(e):
  for s in (-1,1):
   lowest=None
   for y in d:
    lowest=max(lowest,s*y-e)if lowest is not None else s*y-e
    if lowest>s*y+e:break
   else:return True
  return False
 assert feasible(mono)and (mono==0 or not feasible(mono-Fr(1,10**12)))
 return affine,mono
shape_rows=[];identity=[]
for group in ['J','Z']:
 n0={'J':100,'Z':128}[group]
 shots={rkey(q):q for q in rows('rotor/'+group+'/shifts')if F(q,'ell')}
 assert len(shots)==n0*4
 times=[q for q in shots.values()if F(q,'N_time')!=F(q,'O_time')]
 cnt=[sum(F(r,'change')<0 for r in shots.values()),sum(F(r,'change')>0 for r in shots.values()),len(times),sum(F(r,'change')>0 and F(r,'at_old')<0 for r in shots.values()),sum(F(r,'change')<0 and F(r,'at_new')>0 for r in shots.values()),sum((F(r,'N_peak')-230)*(F(r,'O_peak')-230)<0 for r in shots.values())]
 newflags=[(0 not in actions(ui(x['N_peak']),ui(x['N_peak'])),0 not in actions(ui(x['O_peak']),ui(x['O_peak'])))for x in shots.values()]
 check('4.4',group+' falls, rises, changed time, directions reversed, threshold crossings',cnt)
 if group=='J':assert cnt[0:2]+cnt[3:]==[313,87,16,40,4]
 else:assert cnt[2:]==[217,26,36,11]
 check('4.4',group+' compulsory counts under N and O',[sum(x[k]for x in newflags)for k in [0,1]],{'J':[269,273],'Z':[297,297]}[group])
 peaks={};probes={};allowed=defaultdict(list)
 for j,method in enumerate(methods):
  dec=by('rotor/'+group+'/decomposition','method',method)
  coeff=[sum(int(q[k])for q in dec)for k in ['NN','ON','NO','OO']]
  for u in dec:assert int(u['NN'])+int(u['OO'])-int(u['NO'])-int(u['ON'])==int(u['interaction'])
  check('4.4',group+' '+method+' Eq. (S36) terms',[coeff[1]-coeff[0],coeff[2]-coeff[0],coeff[3]-coeff[2]-coeff[1]+coeff[0]],{'J':[[-1,-2,-1],[1,0,-1]],'Z':[[4,-2,-4],[1,0,-2]]}[group][j])
  cr=by('transmission/'+group+'/corners','method',method)
  ls={rkey(z):z for z in by('common_time/'+group+'/losses','method',method)}
  split=Counter();sy=Counter();accuracy=defaultdict(dict);nlow=0
  for row in cr:
   k=rkey(row);x=shots[k];tag=k[0];l=ls[k]
   v,u,z,bp=[Fr(F(row,key))for key in ['NN','ON','NO','OO']]
   mn=Fr(ui(x['N_peak']),10**6);mo=Fr(ui(x['O_peak']),10**6)


   nn=(Fr(l['sum_peak_fraction'])+Fr(l['matched_loss_fraction'])-Fr(row['matched_fraction']))/2
   corners=[nn]+[nn+Fr(row[k+'_fraction'])for k in ['section','reaction','matched']]
   for raw,val in zip((v,u,z,bp),corners):testclose(float(raw),float(val),2e-12)
   v,u,z,bp=corners
   interaction=v+bp-u-z
   assert interaction==Fr(row['interaction_fraction'])==Fr(l['matched_loss_fraction'])-Fr(l['mixed_loss_fraction'])
   assert interaction==Fr(row['matched_fraction'])-Fr(row['separate_fraction'])
   assert mo-mn==Fr(row['target_fraction'])
   assert min(Fr(l[col+'_loss_fraction'])for col in ['matched','mixed'])>=0
   win1,win2=[int(l[col+'_sync'])for col in ('matched','mixed')]
   sy[win1,win2]+=1
   if win1!=win2:assert sign(interaction)==win2-win1
   e=Fr(row['separate_fraction'])-(mo-mn);en=v-mn
   g1=abs(e)-abs(e+interaction);g2=abs(e+en)-abs(e+en+interaction)
   assert (g1*g2<0)==(interaction!=0 and (2*e+interaction)*(2*(e+en)+interaction)<0)
   assert abs(g1-g2)<=2*min(abs(interaction),abs(en))
   if g1>0 and g2<0:
    split[1]+=1;nlow+=int(en<0)
   if g1<0 and g2>0:split[-1]+=1
   assert e+en+interaction==bp-mo
   accuracy[tag][k[1]]=(mo-mn,abs(e),abs(e+interaction))
   if group=='J'and method=='spectrum'and tag=='jt030'and k[1]==22.5:check('4.4','J030 shift and peak errors before and after, interaction',[fmt(float(y))for y in [abs(e),abs(e+interaction),abs(e+en),abs(e+en+interaction),interaction]],['7.1188','0.8744','2.4799','8.7243','-6.2444'])
  assert len(cr)==len(ls)==4*n0
  check('4.4',group+' '+method+' Eq. (27) shared matched only, crossed only, both, neither',[sy[i]for i in [(1,0),(0,1),(1,1),(0,0)]])
  assert [sy[1,0],sy[0,1]]=={'J':[[150,9],[128,25]],'Z':[[201,24],[145,37]]}[group][j]
  check('4.4',group+' '+method+' Eq. (28) strict opposite signs',[split[1],split[-1]],{'J':[[109,30],[93,30]],'Z':[[160,33],[138,27]]}[group][j])
  if group=='Z':assert nlow==[159,127][j]
  A=[];B=[];exact=Counter()
  for tag,cm in accuracy.items():
   shiftvals=[cm[l][0]for l in lengths]
   zero,sep,mat=[max(abs(r[q])for r in cm.values())for q in range(3)]
   af,mo=shapes(shiftvals)
   assert mo<=zero
   exact['affine']+=int(mat<af);exact['mono']+=int(mat<mo)
   A.append(sep);B.append(mat)
   allowed[tag].append((zero,mo,mat))
   shape_rows.append(dict(cohort=group,path=tag,method=method,affine=float(af),monotone=float(mo),zero=float(zero),separate=float(sep),joint=float(mat)))
  check('4.4',group+' '+method+' mean maximum separate and joint errors in MN m',[fmt(float(mean(x)))for x in (A,B)],{'J':[['2.5446','0.8141'],['2.7143','0.9204']],'Z':[['2.4543','0.8195'],['2.4321','1.0296']]}[group][j])
  check('4.4',group+' '+method+' joint strictly better than best affine and monotone',[exact['affine'],exact['mono']],{'J':[[11,2],[11,4]],'Z':[[10,3],[5,1]]}[group][j])
  if group=='Z':assert [sum(a>b for a,b in zip(A,B)),sum(a<b for a,b in zip(A,B))]==[[105,13],[104,12]][j]
  identity.append(dict(cohort=group,method=method,requests=len(cr),NN=coeff[0],ON=coeff[1],NO=coeff[2],OO=coeff[3],interaction=sum(int(q['interaction'])for q in dec),change_only=split[1],peak_only=split[-1],negative_bias=nlow))
 win=[];lose=[]
 for name,((zero,mo,s),(z0,m0,f))in allowed.items():
  assert mo==m0 and zero==z0
  if max(s,f)<mo:win.append(name)
  if min(s,f)>zero:lose.append(name)
  if name=='zt082':check('4.4','Z082 gain and best monotone residual in MN m',[float(mo-max(s,f)),float(mo)])
  if name=='zt098':check('4.4','Z098 loss to zero shift in MN m',fmt(float(min(s,f)-zero)),'0.5488')
 check('4.4',group+' both beat best monotone, both lose to zero',[len(win),len(lose)],{'J':[2,11],'Z':[1,9]}[group])
write('Shape_errors',shape_rows);write('Peak_interactions',identity)


with np.load(source('inputs/paired_records/W_standard.npz'),allow_pickle=False)as npz:
 assert list(npz['length_m'])==lengths
 T=npz['changed_Nm'];wlist=list(map(str,npz['tag']))
 assert T.shape==(80,4,5401) and len(set(wlist))==80 and not set(wlist)&set(tags)
 response={(k,l):T[i,j]for i,k in enumerate(wlist)for j,l in enumerate(lengths)}
def attained(n):return int(n>=c)+int(n>=c+tol)
targets={rkey(x):x for x in rows('timing/targets')};assert set(targets)==set(response)
failures=defaultdict(set);selections={};unknown=defaultdict(set)
truth={};reported={r['tag']:r for r in rows('timing/paths')}
levels=[set(),set(),set()];hits=[set(),set(),set()]
peaks={};short=set();abnormal=set()
for k,y in response.items():
 h=abs(y);limit=attained(h.max());r=targets[k];truth[k]=limit
 assert h.max()==F(r,'max_Nm') and limit==int(r['level'])
 if not limit:continue
 for j in range(1,limit+1):levels[j].add(k[0]);hits[j].add(k)
 threshold=c+(limit-1)*tol;ticks=np.flatnonzero(h>=threshold)
 peaks[k]=threshold
 if len(ticks)<3:short.add(k)
 if not ((h[2:]>=threshold)&(h[1:-1]>=threshold)&(h[:-2]>=threshold)).any():abnormal.add(k[0])
check('4.5','eligible records and paths, upper-level records and paths, short events and no robust hit',[len(hits[1]),len(levels[1]),len(hits[2]),len(levels[2]),len(short),len(abnormal)],[174,53,107,34,21,16])
def robust(x,I,h):
 V=np.array([(lambda z:(z>=0)&(z<len(x))&(abs(x[z.clip(0,len(x)-1)])>=h))(I+d)for d in [-1,0,1]])
 return V.any(axis=1).all(),V.all(axis=0).any()
count0=0;cap5=Counter();miss5=set();forecast_misses=defaultdict(set)
for r in rows('timing/inspections'):
 k=rkey(r);model=r['method'];rule=r['rule'];y=response[k]
 I=np.array(list(map(int,r['indices'].split())));v=np.array(list(map(float,r['values_Nm'].split())))
 assert len(I)==len(set(I))==int(r['budget']) and min(I)>=0 and max(I)<len(y)
 assert np.array_equal(y[I],v),(k,y[I],v)
 count0+=len(I)
 seen=attained(abs(y[I]).max());assert seen==int(r['seen'])and truth[k]==int(r['truth'])
 miss=seen<truth[k];assert miss==bool(int(r['miss']))
 if miss:failures[rule].add(k[0])
 if rule in ('spectrum_top_5','finite_top_5'):
  assert (k,model)not in selections;selections[k,model]=set(I)
  if not truth[k]:continue
  if not miss and F(targets[k],model+'_MNm')*1e6<peaks[k]:cap5[model]+=1
  if miss:miss5.add(k);forecast_misses[model].add(k)
  common,sep=robust(y,I,peaks[k])
  if not common:unknown[model,0].add(k[0])
  if not sep:unknown[model,1].add(k[0])
assert len(selections)==640
for rule,ls in failures.items():
 assert ls=={u for u in wlist if int(reported[u][rule])}
check('4.5','signed target readings retrieved including repeated controls',count0)
check('4.5','misses at 1, 5 and 20 readings for section, reaction and both forecasts',[[len(failures[m+'_top_'+str(k)])for m in ['old','reaction']+methods]for k in [1,5,20]],[[38,42,3,9],[32,32,1,3],[11,18,0,0]])
check('4.5','matched budgets, adjacent forecasts and uniform times',[len(failures[f])for f in ['spectrum_window_5','finite_window_5','uniform_spread_5']],[2,1,52])
check('4.5','common offsets then separate offsets',[len(unknown[m,j])for j in [0,1]for m in methods],[3,5,16,17])
check('4.5','short events with either miss, negative amplitude with hit',[len(miss5&short),cap5['spectrum'],cap5['finite']],[3,12,11])
assert miss5=={('wt036',30.),('wt053',30.),('wt054',30.)}
A=failures['old_top_5'];B=failures['spectrum_top_5']|failures['finite_top_5'];eligible=levels[1]
a=len(A-B);b=len(B-A);N=len(eligible)
assert all(reported[u]['U']=='20'for u in B)
check('4.5','paired cells and exact probability',[a,b,len(A&B),len(eligible-A-B),str(tail(a,b))],[29,0,3,21,'1/536870912'])
upper=float(beta.ppf(.95,len(B)+1,N-len(B)))
testclose(upper,float(rows('timing/primary')[0]['upper95']),1e-10)
check('4.5','conditional, conditional, difference, rounded-up upper bound and unconditional',[fmt(len(A)/N),fmt(len(B)/N),fmt((a-b)/N),str(Decimal(str(upper)).quantize(Decimal('0.0001'),rounding='ROUND_CEILING')),fmt(len(A)/80),fmt(len(B)/80)],['0.6038','0.0566','0.5472','0.1399','0.4000','0.0375'])
cell=lambda v:(int(reported[v]['U']),int(reported[v]['H']))
check('4.5','eligible and recovered counts by cell',[[Counter(map(cell,adm))[z]for z in [(20,4),(20,5),(22,4),(22,5)]]for adm in [eligible,A-B]],[[12,20,10,11],[6,10,6,7]])
over=sum(len(selections[k,'spectrum']&selections[k,'finite']) for k in response)
union=sum(len(selections[k,'spectrum']|selections[k,'finite']) for k in response)
check('4.5','shared and unique reads keyed by path, support and time',[over,union,fmt(union/320)],[1421,1779,'5.5594'])
write('Reading_audit',[dict(path=u,eligible=int(u in eligible),section_miss=int(u in A),spectral_miss=int(u in failures['spectrum_top_5']),finite_miss=int(u in failures['finite_top_5']),either=int(u in B),distinct=sum(len(selections[(u,v),'spectrum']|selections[(u,v),'finite'])for v in lengths))for u in wlist])

field=rows('field/budgets')
assert len({x['case']for x in field})==224
for x in field:
 testclose(F(x,'accessed')/F(x,'peak'),F(x,'ratio'),1e-13)
 assert float(x['ratio'])<=1 and int(x['exact'])==int(F(x,'ratio')==1)
for rec in ['P','R']:
 for rel in ['matched','ortho']:
  for s in ['rank','sep2']:
   sub=[x for x in field if x['record']==rec and x['relation'].startswith(rel)and x['budget']=='8'and x['scheme']==s]
   assert len(sub)==56 and len(set(x['window']for x in sub))==14
   summary=next(x for x in rows('field/summary')if x['scope']=='all' and x['record']==rec and x['relation'].startswith(rel) and x['budget']=='8' and x['scheme']==s)
   vals=[min(F(x,'ratio')for x in sub),mean(F(x,'ratio')for x in sub),min(F(x,'d10_min')for x in sub),mean(F(x,'circle_mean')for x in sub)]
   for a,k in zip(vals,['worst','mean','worst100_min','mean_control']):testclose(a,float(summary[k]),1e-12)
   check('4.6','Eq. (32) '+rec+' '+rel+' '+s+' exact, min, mean, min under offsets, mean of circular controls',[tot(sub,'exact'),*map(fmt,vals)])
pile=rows('!pile/summary')
for mode,n0 in [('primary',[0,0]),('band_primary',[19,10])]:
 z=[next(int(x['pairs'])for x in pile if x['mount']==mount and x['location']=='depth'and x['axes']=='both' and x['setting']==mode and x['tolerance']=='0.1')for mount in ('cap','shaker')]
 check('4.6',mode+' pile reference matches',z,n0)
z=[x for x in rows('!pile/error_split') if x['mount']=='cap' and x['location']=='depth']
for l,r,N,v in [(2,4,18,'1.1553'),(5,10,20,'0.1956')]:
 err=[F(x,'E')for x in z if l<=int(x['nominal'])<=r]
 check('4.6','cap reference '+str(l)+' to '+str(r)+' Hz',[len(err),fmt(median(err))],[N,v])
for what,block,A0,A1,target in [('bridge','stress','all_rebuild','all_update',[8,0,2]),('bridge','local','all_rebuild','all_update',[8,7,4]),('frame','top','keep','all_rebuild',[16,16,10]),('frame','top','all_rebuild','meter_rebuild',[16,16,8])]:
 pairs={(x['state'],x['method']):x for x in rows('!'+what+'/states')if x['category']not in ('reference','repeat')and x['block']==block}
 tags0={k[0]for k in pairs}
 z0=[sum(F(pairs[i,A1],j)<F(pairs[i,A0],j)for i in tags0)for j in ['wave_l2','peak_l2']]
 check('4.6',what+' '+block+' '+A0+' to '+A1+' states and reduced errors',[len(tags0),*z0],target)
fr=[x for x in rows('!frame/trials') if x['category']=='gap'and x['method']=='meter_rebuild']
check('4.6','gap trials and underestimated peaks',[len(fr),sum(F(x,'peak_bias')<0 for x in fr)],[25,24])
for lag in ['8192','32768']:
 dat=[x for x in rows('!orion/controls/peaks')if x['window']==lag]
 counts=Counter((x['beam'],x['level'],x['torque'])for x in dat)
 assert len(dat)==len(set(x['case']for x in dat))==432 and len(counts)==48 and set(counts.values())=={9}
 for x in dat:
  testclose(F(x,'even'),(F(x,'plus')+F(x,'minus'))/2-F(x,'p'))
  testclose(F(x,'odd'),(F(x,'plus')-F(x,'minus'))/2)
 perms=[x for x in rows('!orion/controls/permutations')if x['window']==lag and x['mode']=='raw']
 own=next(x for x in perms if x['assignment']=='123')
 check('4.6','Orion '+lag+' assignments, smaller waveform error, smaller loss',[len(perms),*[sum(F(x,col)<F(own,col)for x in perms)for col in ['wave_error','obligation']]],[6,0,3 if lag=='8192'else 5])
check('4.6','Orion initial and corrected loss at 8192 with and without scaling',[fmt(F(next(x for x in rows('!orion/controls/overall')if x['window']=='8192' and x['mode']==mode and x['method']==m),'obligation')) for mode in ['raw','equal_rms']for m in ['none','identity']],['0.7177','0.6754','0.1578','0.1611'])
loss=[]
for x in rows('!parity/evaluation/diagnostics'):
 if x['ref']!='joint'or x['method']!='spectrum':continue
 err=[max(abs(F(x,s)-F(x,k)) for k in ['lo','hi'])for s in ['base','plus','minus']]
 for val,k in zip(err,['base_error','plus_error','minus_error']):testclose(F(x,k),val)
 both=err[0]>max(err[1:]);assert not both or F(x,'base')<F(x,'midpoint')
 loss.append([int(both),err[0]-(err[1]+err[2])/2,(err[2]-err[1])/2,err[0]-err[1]])
check('4.6','J spectral requests, both signs improve, symmetric, directional and net',[len(loss),sum(a[0]for a in loss),*[fmt(mean(x[k]for x in loss))for k in range(1,4)]],[400,104,'-2.4784','10.2911','7.8127'])
p=next(x for x in rows('!parity/evaluation/intervals')if x['reference']=='joint'and x['method']=='spectrum'and x['support']=='all'and x['metric']=='saving')
check('4.6','stored paired bootstrap bounds at 100 paths',[fmt(F(p,j))for j in ['lo','hi']],['6.5748','9.1149'])

end()

