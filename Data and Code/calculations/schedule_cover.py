import argparse,sys,itertools,csv,io,gzip
from pathlib import Path
from collections import Counter
from functools import lru_cache
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'src'))
from common import OUT,np,save_json,table,readrows,digest,utc
G=520
TARGETS={4:11.40,5:10.36,6:9.69,7:9.39}
D=1000000
def basis(ticks):
    t=2*np.pi*np.asarray(ticks)/G
    return np.stack([np.cos(t),-np.sin(t),np.cos(2*t),-np.sin(2*t)],axis=-1)
@lru_cache(None)
def all4(n):return np.array(list(itertools.combinations(range(n),4)))
SIG=np.array(list(itertools.product([1.,-1.],repeat=4))[0:8])
def vertices(I):
    x=basis(I)
    if len(I)==4 or len(set(I))<4:x=np.r_[x,np.array([[.7,0.,0.,0.],[0.,.7,0.,0.]])]
    a=x[all4(len(x))]
    y=np.linalg.inv(a[abs(np.linalg.det(a))>1.e-9])@SIG.T
    u=y.transpose(0,2,1).reshape(-1,4)
    return u[(abs(x@u.T)<1.+1.e-8).all(axis=0)]
N=np.linalg.norm
U0=np.exp(1j*np.linspace(0,np.pi,90,endpoint=False))
UNIT=np.c_[np.zeros((len(U0),2)),U0.real,U0.imag]
ROWS=basis(np.arange(G))
def proposal(box,target):
    m=len(box)//2
    a,b=box[:m],box[m:]
    V=target/8.687
    c=[0]+[(i+j)/2 for i,j in zip(a,b)]
    v=vertices(c)
    v=v[N(v[:,2:],axis=1)>V]
    if len(v):
        amp=8.687*N(v[:,2:],axis=1)-.072*N(v[:,:2],axis=1)
        keep=amp>0
        v=v[keep]*target/amp[keep,None]
        v=np.r_[v[N(v[:,:2],axis=1)<2.10],V*UNIT]
    else:v=V*UNIT
    choose=np.arange(len(v))
    for i in [0]+list(box):
        sl=abs(v[choose]@ROWS[i])<=.9998
        choose=choose[sl]
        if not len(choose):return None
    nodes=np.unique(np.concatenate([np.arange(i,j+1)for i,j in zip(a,b)]))
    good=abs(v[choose]@ROWS[nodes].T).max(axis=1)
    if good.min()>.9998:return None
    return np.rint(D*v[choose[good.argmin()]]).astype(int).tolist()
def tighten(box):
    m=len(box)//2
    a=list(box[:m]);b=list(box[m:])
    for _ in range(4):
        d=G-a[-1]
        b[0]=min(d,b[0])
        for i in range(m-1):
            b[i+1]=min(b[i]+d,b[i+1])
            a[i+1]=max(a[i],a[i+1])
        for i in range(m-2,-1,-1):
            a[i]=max(a[i],a[i+1]-d)
            b[i]=min(b[i],b[i+1])
        if any(x>y for x,y in zip(a,b)):return None
    return tuple(a+b)
def build(folder,n):
    m=n-1
    todo=[(1,(0,)*m+(G-G//n,)*m)]
    stats=Counter()
    src=folder/('lower_'+str(n)+'.csv.gz')
    temp=src.with_suffix('.partial')
    fields=['id','action']+[key+str(j+1)for key in 'ab'for j in range(m)]+['u_re','u_im','v_re','v_im']
    count=0
    with temp.open('wb')as f,gzip.GzipFile(filename='',fileobj=f,mode='wb',compresslevel=4,mtime=0)as z,io.TextIOWrapper(z,encoding='ascii',newline='')as text:
        save=csv.writer(text,lineterminator='\n')
        save.writerow(fields)
        while todo:
            idx,origin=todo.pop()
            box=tighten(origin)
            lab='empty'
            if box is None:vec=[0]*4
            else:
                vec=proposal(box,TARGETS[n])
                if vec is not None:lab='leaf'
                else:
                    delta=[j-i for i,j in zip(box[:m],box[m:])]
                    if max(delta)<2:raise RuntimeError(('refine grid or bound',n,box))
                    j=int(np.argmax(delta))
                    left=list(box);right=list(box)
                    left[j+m]=right[j]=(box[j]+box[j+m])//2
                    todo.extend([(idx*2+1,right),(idx*2,left)])
                    lab='split_'+str(j);vec=[0]*4
            stats[lab]+=1
            save.writerow([idx,lab,*(box or origin),*vec])
            count+=1
            if count%100000==0:print(n,count,stats['leaf'],utc(),flush=True)
    temp.replace(src)
    return dict(stats),src
def run(dest,n):
    folder=Path(dest)/'calculations/sampling'
    folder.mkdir(exist_ok=True,parents=True)
    t=utc();info,src=build(folder,n)
    stats=dict(start=t,finish=utc(),circle_steps=520,n=n,target=TARGETS[n],witness_denominator=D,counts=info,sha256=digest(src))
    print(stats,flush=True)
    save_json(folder/('cover_'+str(n)+'.json'),stats)
    return src
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--results',type=Path,default=OUT)
    p.add_argument('--n',type=int,nargs='+',default=list(TARGETS))
    args=p.parse_args()
    for n in args.n:run(args.results,n)
