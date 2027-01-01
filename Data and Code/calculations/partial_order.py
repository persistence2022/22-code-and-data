from functools import lru_cache
from fractions import Fraction
from itertools import product, combinations
from math import comb
import numpy as np
from scipy.stats import beta
if not __debug__:
    raise RuntimeError("Checks must remain enabled.")

LEVELS = ("M", "MR", "MR_UH", "MR_UH_sync")
MODELS = ("spectrum", "finite")
NAMES = {"M":("M",), "MR":("M","R"), "MR_UH":("M","R"),
         "MR_UH_sync":("M","R","R_at_M")}

def relation(keys, strata=None):

    x = np.asarray(keys, dtype=float)
    if x.ndim == 1:
        x = x[:,None]
    if x.ndim != 2 or not x.size or not np.isfinite(x).all():
        raise ValueError("A finite feature matrix is required.")
    p = (x[:,None,:] <= x[None,:,:]).all(axis=-1)
    if strata is not None:
        if len(strata) != len(x):
            raise ValueError("Each path must have one stratum.")
        z = np.asarray(strata).reshape(len(x),-1)
        if z.dtype.kind in 'fc' and not np.isfinite(z).all():
            raise ValueError("Invalid stratum.")
        p &= (z[:,None,:] == z[None,:,:]).all(axis=-1)
    return p

def make_order(rows, scheme):
    fields = NAMES[scheme]
    strata = [(r['U'],r['H']) for r in rows] if '_UH' in scheme else None
    return relation([[r[k] for k in fields] for r in rows], strata)

def bounds(readings, c=230., band=11.5):
    r = np.asarray(readings, dtype=float)
    if r.ndim != 3 or not r.size or not np.isfinite(r).all() or (r<0.).any():
        raise ValueError("Expected nonnegative peaks by path, support and reading.")
    if not (np.isfinite(c) and np.isfinite(band) and c > band > 0.):
        raise ValueError("Invalid cut or half band.")
    l, h = r.min(-1), r.max(-1)
    return ((h >= c+band).astype(int)-(h < c).astype(int),
            (l > c).astype(int)-(l <= c-band).astype(int))

def admissible(action, low, high):
    return (action>=low) & (action<=high)

def check(p, low, high, f):
    n,k = low.shape
    assert p.shape == (n,n) and p.dtype==np.bool_ and p.diagonal().all()
    assert f.shape == (n,) and f.dtype==np.bool_
    assert n>0 and k>0 and high.shape==low.shape
    assert np.isin(low,[-1,0,1]).all() and np.isin(high,[-1,0,1]).all()

    assert not any((p[i] & ~p[p[:,i]]).any() for i in range(n))

def graph(p, low, high):

    conflict = (low[:,None,:] > high[None,:,:]) & p[:,:,None]
    edge = conflict.any(-1)
    co = edge|edge.T
    return conflict, co

def complete(p, low, high, keep):

    need = np.where(keep[:,None],low,-1)
    action = np.max(np.where(p[:,:,None],need[:,None,:],-1),axis=0)
    assert not ((action[:,None,:]>action[None,:,:]) & p[:,:,None]).any()
    ok = admissible(action,low,high).all(1)
    assert ok[keep].all()
    return action, ok

@lru_cache(None)
def prob(a,b):
    if min(a,b)<0:
        raise ValueError((a,b))
    return Fraction(sum(comb(a+b,j) for j in range(a,a+b+1)),1 << (a+b))

@lru_cache(None)
def lower(k,n,level=.0125):
    return float(beta.ppf(level,k,n+1-k)) if k else 0.

def interval(k,n,alpha=.05):
    assert 0<=k<=n and n>0 and 0<alpha<1
    return lower(k,n,alpha/2),1.-lower(n-k,n,alpha/2)

def gap(a,b,n):
    return lower(a,n)-(1.-lower(n-b,n))

def bits(s):
    while s:
        t = s & -s
        yield t.bit_length()-1
        s ^= t

def packed(v):
    return sum(1<<int(i) for i in np.flatnonzero(v))

def vector(mask,n):
    return np.fromiter((bool(mask & (1 << i)) for i in range(n)),dtype=bool,count=n)

def prune(items):

    best = {}
    for b,u,mask in items:
        if b not in best or (u,-mask) > (best[b][0],-best[b][1]):
            best[b] = u,mask
    out = []
    top = -1
    for b in sorted(best,reverse=True):
        u,m = best[b]
        if u > top:
            out.append((b,u,m))
            top = u
    return tuple(out)

def pareto(edges, f):






    n = len(f)
    w = packed(f)
    neighbors = [packed(a) for a in edges]
    allowed = packed(~edges.diagonal())
    @lru_cache(None)
    def visit(mask):
        if not mask:
            return ((0,0,0),)
        degrees = [(int((neighbors[i]&mask).bit_count()),i) for i in bits(mask)]
        iso = sum(1<<i for d,i in degrees if not d)
        if iso:
            b = (iso&w).bit_count()
            u = iso.bit_count()-b
            return tuple((v+b,t+u,m|iso) for v,t,m in visit(mask^iso))
        _,v = max(degrees)
        take = 1<<v
        comp = frontier = take
        while frontier:
            node = frontier & -frontier
            frontier ^= node
            new = mask & neighbors[node.bit_length()-1] & ~comp
            comp |= new
            frontier |= new
        if comp!=mask:
            left, right = visit(comp), visit(mask^comp)
            return prune((a+b,u+v,x|y) for a,u,x in left for b,v,y in right)
        without = visit(mask^take)
        b = int(bool(w&take))
        with_v = tuple((a+b,u+1-b,m|take) for a,u,m in visit(mask & ~(take|neighbors[v])))
        return prune(without+with_v)
    result = visit(allowed)
    cost = visit.cache_info()
    visit.cache_clear()
    return result, dict(calls=cost.misses,reuse=cost.hits)

def solve(p, low, high, f):

    check(p,low,high,f)
    n, nf = len(f), int(f.sum())
    conflict, edges = graph(p,low,high)
    front, work = pareto(edges,f)
    points, schedules = [], {}
    for b,u,mask in front:
        a = n-nf-u
        keep = vector(mask,n)
        act,ok = complete(p,low,high,keep)

        assert np.array_equal(ok,keep)
        assert a==int((~ok & ~f).sum()) and b==int((ok & f).sum())
        tail = prob(a,b)
        points.append(dict(a=a,b=b,both=nf-b,neither=u,g_fail=a+nf-b,
                           p_num=tail.numerator,p_den=tail.denominator,p=float(tail),
                           lower=gap(a,b,n)))
        schedules[(a,b)] = act
    few = min(points,key=lambda z:(z['g_fail'],z['a']))
    big = max(points,key=lambda z:(prob(z['a'],z['b']),-z['g_fail']))
    lowpt = min(points,key=lambda z:z['lower'])
    row = dict(n=n,fail=nf,edges=int(np.triu(edges).sum()),self_edges=int(edges.diagonal().sum()),
               levels=len(points),g_min=few['g_fail'],gap=(few['g_fail']-nf)/n,
               at_min_a=few['a'],at_min_b=few['b'],worst_g=big['g_fail'],
               a=big['a'],b=big['b'],p_num=big['p_num'],p_den=big['p_den'],p=big['p'],
               lower_a=lowpt['a'],lower_b=lowpt['b'],lower=lowpt['lower'],**work)
    return row,points,schedules,conflict

def direct(p, lo, hi, f):

    n,k = lo.shape
    levels = np.asarray(list(product((-1,0,1),repeat=n)),dtype=np.int8)
    levels = levels[~((levels[:,:,None] > levels[:,None,:]) & p[None,:,:]).any(axis=(1,2))]
    found = {0}
    for j in range(k):
        possible = {packed((a<lo[:,j])|(a>hi[:,j])) for a in levels}
        found = {u|v for u in found for v in possible}
    w,all_bits = packed(f),(1<<n)-1
    return {((q&~w).bit_count(), (w&~q&all_bits).bit_count()) for q in found}

def undominated(values):
    return {(a,b) for a,b in values if not any(c<=a and d>=b and (c,d)!=(a,b) for c,d in values)}

def unit():
    g = np.random.default_rng(731049137)
    totals = dict(examples=0,attainable_pairs=0,frontier_points=0,tie_groups=0,self_cases=0)
    for j in range(224):
        n,k = 1+j%7, 1+(j//7)%4
        x = g.integers(0,3,(n,1+j%3))
        p = relation(x,g.integers(0,2,n) if j%2 else None)
        v = g.integers(-1,2,(2,n,k))
        lo, hi = np.min(v,0), np.max(v,0)
        if j%9==0:
            lo[0,0],hi[0,0]=1,-1
        f = g.integers(0,2,n).astype(bool)
        row,points,actions,conflict = solve(p,lo,hi,f)
        oracle = direct(p,lo,hi,f)
        assert undominated(oracle)==set(actions)
        assert min(a-b for a,b in oracle)==row['g_min']-int(f.sum())
        assert max(prob(a,b) for a,b in oracle)==Fraction(row['p_num'],row['p_den'])
        assert min(gap(a,b,n) for a,b in oracle)==row['lower']
        totals['tie_groups']+=int((p&p.T).sum()>n)
        totals['self_cases']+=int(row['self_edges']>0)
        totals['examples']+=1
        totals['attainable_pairs']+=len(oracle)
        totals['frontier_points']+=len(points)

    r = np.array(list(product((218.49,218.5,218.51,229.99,230.,230.01,241.49,241.5,241.51),repeat=3)))
    lo,hi = bounds(r[:,None,:])
    for a in (-1,0,1):
        ok = np.logical_and.reduce([(r<230.).all(1) if a==-1 else np.ones(len(r),bool),
                                    (r>230.).all(1) if a==1 else np.ones(len(r),bool),
                                    ((r>218.5).all(1) | (a==-1)),((r<241.5).all(1) | (a==1))])
        assert np.array_equal(ok,admissible(a,lo,hi).ravel())
    totals['triples']=len(r)
    return totals

if __name__=='__main__':
    print(unit())

