import math,csv,json,argparse
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
def read(path):
    with path.open('r',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
@lru_cache(None)
def choose(n):return [math.comb(n,i)for i in range(n+1)]
def limits(n,t):
    r=[]
    for m in range(n+1):
        tails=[sum(choose(m)[:m-a+1])for a in range(m+1)]
        r.append(sum(Fraction(s,2**m)>t for s in tails))
    return r
def trinomial(cut,a,b,c):
    n=len(cut)-1

    pa=[1];pb=[1];pc=[1]
    for _ in range(n):
        pa.append(pa[-1]*a);pb.append(pb[-1]*b);pc.append(pc[-1]*c)
    total=0
    for m,j in enumerate(cut):
        s=sum(pa[i]*pb[m-i]*v for i,v in enumerate(choose(m))if i>=j)
        total+=choose(n)[m]*pc[n-m]*s
    return total
def reconstruct(values):
    top=len(values)
    result=[0]*top
    dif=values[:];numer=[1];den=1
    for j in range(top):
        coeff,rem=divmod(dif[0],den)
        assert rem==0
        for k,c in enumerate(numer):result[k]+=coeff*c
        numer=[a-j*b for a,b in zip([0]+numer,numer+[0])]
        den*=j+1
        dif=[b-a for a,b in zip(dif,dif[1:])]
    assert len(result)==top
    return result
def certify_cells(cut,d,cells):
    n=len(cut)-1
    a=d.numerator;b=d.denominator
    tests=[trinomial(cut,abs(a)+a+v*(b+a),abs(a)-a+v*(b-a),2*(b-abs(a)))for v in range(n+1)]
    c=reconstruct(tests)

    den=(2*b)**n
    z=[]
    for i,t in enumerate(c):
        v,r=divmod(t,math.comb(n,i))
        assert r==0 and 0<=v<=den
        z.append(v*40-den)
    ends=sorted((Fraction(k,1<<h),Fraction(k+1,1<<h))for k,h in cells)
    assert ends and ends[0][0]==0 and ends[-1][1]==1
    assert all(a[1]==b[0]for a,b in zip(ends,ends[1:]))

    @lru_cache(None)
    def parts(k,h):
        if not h:return z
        r=parts(k//2,h-1)
        if not k%2:
            return [sum(u*e for u,e in zip(choose(i),r))<<(n-i)for i in range(n+1)]
        return [sum(u*e for u,e in zip(choose(n-i),r[i:]))<<i for i in range(n+1)]
    for k,h in cells:
        assert max(parts(k,h))<=0
    parts.cache_clear()
    return n+1
def check(record,info,origin):
    n=int(origin['n']);t=Fraction(int(origin['p_num']),int(origin['p_den']))
    k=int(origin['a'])+int(origin['b']);a=int(origin['a'])
    assert t==Fraction(sum(choose(k)[a:]),1<<k)
    assert record['n']==n and Fraction(record['t'])==t==Fraction(info['conditional'])
    cut=limits(n,t)
    assert record['threshold']==cut
    lo=Fraction(record['left']);hi=Fraction(record['right'])
    assert float(lo)==float(info['ordered_low']) and float(hi)==float(info['ordered_high'])
    assert -1<=lo<=hi<=1 and hi-lo<=Fraction(1,100000)
    if t==1:
        assert lo==hi==-1 and record['why']=='unit'
        return 0
    assert lo<hi and (lo<0 or 40*t<=1)
    count=certify_cells(cut,lo,record['cells'])
    if record['why']=='floor':
        assert 40*t>1 and hi>=0
    else:
        assert record['why']=='witness'
        q=Fraction(record['exceedance'])
        assert abs(hi)<=q<=1
        a=(q+hi)/2;b=(q-hi)/2;c=1-q
        den=math.lcm(a.denominator,b.denominator,c.denominator)
        v=trinomial(cut,int(den*a),int(den*b),int(den*c))
        assert v*40>den**n
        count+=1
    return count
def validate(work,groups):
    for g in groups:
        folder=work/'calculations'/g
        proof=json.loads((folder/'limit_proof.json').read_text('utf-8-sig'))
        t=lambda x:x['scheme']+'.'+x['method']
        numbers={t(r):r for r in read(folder/'risk_limits.csv')}
        original={t(r):r for r in read(folder/'ladder.csv')}
        assert original.keys()==numbers.keys()==proof.keys() and len(original)==8
        log=[]
        for key,row in original.items():
            nr=check(proof[key],numbers[key],row)
            log.append(dict(cohort=g,comparison=key,nominal=int(row['n']),trinomial_sums=nr,
                       intervals=len(proof[key]['cells']),lower_check=1,upper_check=1))
            print(g,key,nr,'polynomial checks',flush=True)
        with (folder/'limit_check.csv').open('w',encoding='utf-8-sig',newline='')as f:
            p=csv.DictWriter(f,list(log[0]));p.writeheader();p.writerows(log)
def unit():
    for n in range(1,16):
        f=[(-1)**j*(j+1)**4 for j in range(n+1)]
        v=[sum(c*u**i for i,c in enumerate(f))for u in range(n+1)]
        assert reconstruct(v)==f
    for n in range(1,9):
        t=Fraction(1,2**n)
        c=limits(n,t)
        assert c==list(range(1,n+1))+[n]
        assert trinomial(c,2,1,3)==2**n
    print('15 interpolation cases and 8 tail identities passed')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions are required')
    p=argparse.ArgumentParser()
    p.add_argument('--unit',action='store_true')
    p.add_argument('--work',type=Path)
    p.add_argument('--groups',nargs='+')
    a=p.parse_args()
    if a.unit:unit()
    else:validate(a.work,a.groups)
