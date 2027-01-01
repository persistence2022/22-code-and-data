from itertools import product
from functools import lru_cache
import numpy as np

def conflicts(score,lo,hi,share):

    n,k=score.shape;edge=np.zeros((n,n),dtype=bool)
    msg={}
    for r in range(k):
        for t in range(k)if share else [r]:
            can=(score[:,r,None]<=score[None,:,t]) & (lo[:,r,None]>hi[None,:,t])
            new=can & (~edge)
            for a,b in zip(*np.nonzero(new)):
                x,y=int(a),int(b)
                msg.setdefault((min(x,y),max(x,y)),(x,r,y,t))
            edge|=can|can.T
    assert len(msg)==int(np.triu(edge).sum())
    return msg
def color(P,A,N):

    order=[];bound=[];b=0
    while P:
        b+=1
        possible=P
        while possible:
            bit=possible & -possible
            i=bit.bit_length()-1
            order.append(i);bound.append(b)
            P^=bit;possible=(possible^bit)&(~A[i])
    return order,bound
def exact(n,edges):

    blocked={i for i,j in edges if i==j}
    G=[0]*n
    for i,j in edges:
        if i!=j and not {i,j}&blocked:G[i]|=1<<j;G[j]|=1<<i

    live=sum(1<<i for i in range(n)if i not in blocked)
    keep=0;calls=0
    while live:
        front=comp=live&-live
        while front:
            bit=front&-front;front^=bit
            new=G[bit.bit_length()-1]&~comp
            comp|=new;front|=new
        live^=comp
        if not comp&(comp-1):keep|=comp;continue
        A=[comp & ~(G[i]|(1<<i)) for i in range(n)]
        winner=0
        def visit(t,P):
            nonlocal winner,calls
            calls+=1
            v,r=color(P,A,n);sz=t.bit_count()
            for j in range(len(v)-1,-1,-1):
                if sz+r[j]<=winner.bit_count():return
                i=v[j];bit=1<<i
                if P & A[i]:visit(t|bit,P & A[i])
                elif sz+1>winner.bit_count():winner=t|bit
                P^=bit
        visit(0,comp)
        keep|=winner
    cover={i for i in range(n)if not ((1<<i)&keep)}
    assert all(i in cover or j in cover for i,j in edges)
    return cover,calls
def attain(score,lo,hi,share,cover):

    n,k=score.shape
    keep=np.ones(n,dtype=bool)
    if cover:keep[sorted(cover)]=False
    pred=np.full((n,k),-1,dtype=int)
    for col in [slice(None)] if share else [slice(r,r+1)for r in range(k)]:
        x=score[:,col].ravel()
        need=np.where(keep[:,None],lo[:,col],-1).ravel()
        levels,inverse=np.unique(x,return_inverse=True)
        db=np.full(len(levels),-1,dtype=int)
        np.maximum.at(db,inverse,need)
        decision=np.maximum.accumulate(db)
        pred[:,col]=decision[inverse].reshape(n,-1)
    bad=np.any((pred<lo)|(pred>hi),axis=1)
    fail=set(np.nonzero(bad)[0].tolist())
    assert fail<=cover
    return pred,fail
def independent_lower(n,edges):
    import networkx as nx
    blocked={i for i,j in edges if i==j}
    G=nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from((i,j)for i,j in sorted(edges)if i not in blocked and j not in blocked)
    matching=nx.algorithms.matching.max_weight_matching(G,maxcardinality=True)
    return {(i,i)for i in blocked}|{(min(i,j),max(i,j))for i,j in matching}
def mip(n,edges):

    from scipy.optimize import milp,Bounds,LinearConstraint
    if not edges:return 0
    M=np.zeros((len(edges),n))
    for k,(i,j)in enumerate(edges):M[k,i]=1;M[k,j]=1
    opt=milp(np.ones(n),integrality=np.ones(n),bounds=Bounds(np.zeros(n),np.ones(n)),
             constraints=LinearConstraint(M,np.ones(len(edges)),np.inf),options={'mip_rel_gap':0.0})
    assert opt.success and abs(opt.fun-round(opt.fun))<1e-6 and np.min(M@np.rint(opt.x))==1
    return round(opt.fun)
def dp(score,lo,hi):

    n,k=score.shape
    assert np.all(score==score[:,0,None])
    A=np.array(list(product([-1,0,1],repeat=k)))
    allowed=(A[:,None,:]<=A[None,:,:]).all(axis=2)
    D=np.zeros(len(A),int)
    for t in np.unique(score[:,0]):
        use=score[:,0]==t
        wrong=((A[None,:,:]<lo[use,None,:])|(A[None,:,:]>hi[use,None,:])).any(axis=2)
        D=wrong.sum(axis=0)+np.min(np.where(allowed,D[:,None],n+1),axis=0)
    return int(D.min())
def unit():

    rng=np.random.default_rng(7363902)
    z=0;shared=0;single=0;dpt=0
    for j in range(98):
        n=int(rng.integers(2,9));k=1+j%3
        x=rng.integers(0,4,(n,k))
        if j%2:x[:]=x[:,:1]
        a,b=rng.integers(-1,2,(2,n,k));lo=np.minimum(a,b);hi=np.maximum(a,b)
        if j%9==0:lo[0,0]=1;hi[0,0]=0
        for share in (False,True):
            msg=conflicts(x,lo,hi,share)
            cov,_=exact(n,msg);out,bad=attain(x,lo,hi,share,cov)
            assert bad==cov
            lower=independent_lower(n,msg)
            points=[p for pair in lower for p in set(pair)]
            assert len(points)==len(set(points))and len(lower)<=len(cov)==mip(n,msg)

            opt=n
            for flags in product([0,1],repeat=n):
                if sum(flags)>=opt:continue
                rows=np.array(flags)==0
                ok=True
                for cols in [list(range(k))]if share else [[i]for i in range(k)]:
                    s=x[rows][:,cols].ravel();l=lo[rows][:,cols].ravel();u=hi[rows][:,cols].ravel()
                    value=-1
                    for t in np.unique(s):
                        value=max(value,int(max(l[s==t])))
                        if value>min(u[s==t]):ok=False;break
                if ok:opt=sum(flags)
            assert len(cov)==opt
            if not share and np.all(x==x[:,:1]):
                assert dp(x,lo,hi)==opt;dpt+=1
            z+=1;single+=int(any(i==j for i,j in msg));shared+=int(share)
    return dict(seed=7363902,checks=z,shared=shared,singletons=single,dp=dpt)
if __name__=='__main__':print(unit())
