from __future__ import annotations
import argparse
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import comb
from pathlib import Path
import hashlib
import time
from functools import lru_cache

ROOT = Path(__file__).resolve().parents[1]
ELLS = ('7.5', '10', '22.5', '30')
METHODS = ('spectrum', 'finite')
ORDERS = ('M', 'MR', 'MR_UH', 'MR_UH_sync')
TYPES = {'count': (1, 1), 'spectrum': (5, 9), 'finite': (1, 5)}
FILES = ('signals', 'obligations', 'decisions', 'ladder', 'witnesses')

def read(f):
    with f.open('r', encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))

def digest(f):
    with f.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def write(f, rows):
    assert rows
    with f.open('x', encoding='utf-8', newline='') as stream:
        tab = csv.DictWriter(stream, fieldnames=tuple(rows[0]), lineterminator='\n')
        tab.writeheader()
        tab.writerows(rows)

def stringify(rows):
    return [{k: str(v) for k, v in r.items()} for r in rows]

def uniq(rows, key):
    keys = {key(r): r for r in rows}
    assert len(rows) == len(keys)
    return keys

def legal(x):
    x = F(x)
    assert x >= 0 and (x*1000000).denominator == 1
    if x <= F('218.5'):
        return {-1}
    if x >= F('241.5'):
        return {1}
    if x == 230:
        return {0}
    return {-1, 0} if x < 230 else {0, 1}

def inputs(path):
    tabs = {k: read(path/(k+'.csv')) for k in FILES}
    assert all(r['cohort'] == 'Z' for rows in tabs.values() for r in rows)
    sig = uniq(tabs['signals'], lambda r: r['tag'])
    tags = ['zt%03d' % i for i in range(1, 129)]
    assert sorted(sig) == tags
    targets = uniq(tabs['obligations'], lambda r: (r['tag'], r['ell']))
    forecast = uniq(tabs['decisions'], lambda r: (r['tag'], r['ell'], r['method']))
    assert set(targets) == set(product(tags, ELLS))
    assert set(forecast) == set(product(tags, ELLS, METHODS))
    xs, acts = {}, {}
    bad = {k: set() for k in METHODS}
    compulsory = set()
    audit = []
    for t in tags:
        s = sig[t]
        xs[t] = (str(s['U']), str(s['H']), F(s['M']), F(s['R']), F(s['R_at_M']))
        assert 0 <= xs[t][-1] <= xs[t][3] and xs[t][2] > 0
        for e in ELLS:
            key = t, e
            tgt = targets[key]
            p = [F(tgt[k]) for k in ('standard', 'refined', 'native')]
            allowed = set.intersection(*(legal(x) for x in p))
            assert allowed and min(allowed) == int(tgt['lower']) and max(allowed) == int(tgt['upper'])
            assert (min(p), max(p)) == (F(tgt['lo']), F(tgt['hi']))
            acts[key] = min(allowed), max(allowed)
            if 0 not in allowed:
                compulsory.add(key)
            for k in METHODS:
                r = forecast[t, e, k]
                assert all((r[z], tgt[z]) == (s[z], s[z]) for z in ('U', 'H'))
                assert F(r['old']) == F(tgt['old']) == xs[t][2]
                diff = 15 * (F(r['forecast']) - 230)
                width = F(r['guard']) * F(e) * xs[t][2]
                assert width >= 0
                pred = int(diff > width) - int(diff < -width)
                err = pred not in allowed
                assert (pred, int(err), int(0 not in allowed)) == tuple(int(r[z]) for z in ('action','bad','required'))
                if err:
                    bad[k].add(key)
                audit.append(dict(tag=t, ell=e, method=k, compulsory=int(0 not in allowed),
                                  action=pred, error=int(err)))
    assert len(compulsory) == 300 and all(compulsory.isdisjoint(v) for v in bad.values())
    return tags, xs, acts, bad, tabs, audit

def order(tags, xs, scheme):
    assert scheme in ORDERS
    n = (1, 2, 2, 3)[ORDERS.index(scheme)]
    return [(t, u) for t, u in product(tags, repeat=2) if
            (scheme in ORDERS[:2] or xs[t][:2] == xs[u][:2]) and
            all(xs[t][j] <= xs[u][j] for j in range(2, 2+n))]

def local(ordering, acts, ell):

    result = {}
    for t, u in ordering:
        for e in ell:
            if acts[t,e][0] > acts[u,e][1]:
                assert t != u
                result.setdefault(tuple(sorted((t,u))), (t, u, e))
    return result

def expand(taglist, kept, ell, ordering, acts):
    pred = {t: [] for t in taglist}
    for t, u in ordering:
        if t in kept:
            pred[u].append(t)
    return {(t,e): max([acts[k,e][0] for k in pred[t]] + [-1])
            for t in taglist for e in ell}

def losses(taglist, policy, ell, ordering, acts):
    assert set(policy) == set(product(taglist, ell))
    assert set(policy.values()) <= {-1,0,1}
    for t,u in ordering:
        assert all(policy[t,e] <= policy[u,e] for e in ell)
    return {t for t in taglist if any(not acts[t,e][0] <= policy[t,e] <= acts[t,e][1] for e in ell)}

def support(mask):
    return tuple(e for j,e in enumerate(ELLS) if (mask >> j) & 1)

def failed(bad, ell):
    return {t for t,e in bad if e in ell}

@lru_cache(None)
def tail(a,b):
    assert min(a,b) >= 0
    return F(sum(comb(a+b, h) for h in range(b+1)), 1 << (a+b))

def lower_counts(n, m, count, u, v, units):
    for b in range(m+1):

        low = max(0, count-m+b)
        weighted = max(0, (units-v*(m-b)+u-1)//u)
        tight = max(low, weighted)
        if tight <= n-m:
            yield dict(b=b, count_only=low, weight_only=weighted, bound=tight,
                       ordinary=tail(low,b), combined=tail(tight,b))

def verify_groups(tags, groups, conflicts, capacity):
    hits = Counter()
    units = 0
    keys = set()
    for clique, multiplicity in groups:
        assert tuple(sorted(set(clique))) == clique
        assert len(clique) in (2, 3) and set(clique) <= set(tags)
        assert type(multiplicity) is int and multiplicity > 0 and clique not in keys
        keys.add(clique)
        assert all(pair in conflicts for pair in combinations(clique, 2))
        hits.update({t: multiplicity for t in clique})
        units += multiplicity * (len(clique)-1)
    assert all(hits[t] <= capacity[t] for t in tags)
    return units

def solve(aa, constraints, lb, ub, limit):
    import numpy as np
    from scipy.optimize import milp, Bounds, LinearConstraint
    from scipy.sparse import csc_matrix
    import warnings
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', message='Unrecognized options detected:.*threads.*')
        sol = milp(np.asarray(aa, float), integrality=1, bounds=Bounds(0,limit),
                   constraints=LinearConstraint(csc_matrix(constraints), lb, ub),
                   options={'mip_rel_gap':0, 'threads':1, 'presolve':True})
    assert sol.success
    return [round(x) for x in sol.x]

def assemble(tags, edges, cap, count):
    import numpy as np
    import networkx as nx
    if not edges:
        return [], set(tags) if count else None
    idx = {t: i for i,t in enumerate(tags)}

    g = nx.Graph()
    g.add_nodes_from(tags)
    g.add_edges_from(sorted(edges))
    triangles = []
    for x,y in sorted(edges):
        triangles.extend((x,y,z) for z in sorted(set(g[x]) & set(g[y])) if z > y)
    cliques = sorted(edges)+triangles
    incidence = np.zeros((len(tags),len(cliques)))
    for j, group in enumerate(cliques):
        for t in group:
            incidence[idx[t],j] = 1

    L = sum(cap.values())+1
    cost = [-L*(len(group)-1) + (len(group)==3) for group in cliques]
    weight = solve(cost, incidence, 0, [cap[t] for t in tags], max(cap.values()))
    groups = [(group,r) for group,r in zip(cliques,weight) if r]
    kept = None
    if count:
        cover = solve([1]*len(tags), incidence[:,:len(edges)].T, 1, np.inf, 1)
        kept = {t for t,s in zip(tags,cover) if not s}
    return groups, kept

def group_rows(label, groups, edges):
    for group, r in groups:
        proof = []
        for pair in combinations(group,2):
            a,b,e = edges[pair]
            proof.append(a+'<='+b+'@'+e)
        yield dict(**label, paths=' '.join(group), multiplicity=r, conflicts=' '.join(proof))

def recover_groups(label, source, edges):
    rows = [v for v in source if all(v[k] == str(x) for k,x in label.items())]
    groups = [(tuple(v['paths'].split()), int(v['multiplicity'])) for v in rows]
    assert rows == stringify(group_rows(label, groups, edges))
    return groups

def proof(taglist, xs, acts, bad, masks, supplied=None):
    certs, winners, results, bounds = [], [], [], []
    if supplied is not None:
        retained = uniq(supplied['retained'], lambda r: (r['scheme'],int(r['mask'])))
    for scheme in ORDERS:
        ordering = order(taglist, xs, scheme)
        for mask in masks:
            ell = support(mask)
            edges = local(ordering, acts, ell)
            for kind in (TYPES if mask == 15 else ['count']):
                u,v = TYPES[kind]
                wrong = failed(bad[kind], ell) if kind != 'count' else set()
                cap = {t:(v if t in wrong else u) for t in taglist}
                label = dict(scheme=scheme, mask=mask, budget=kind)
                if supplied is None:
                    groups, kept = assemble(taglist, edges, cap, kind == 'count')
                else:
                    groups = recover_groups(label, supplied['groups'], edges)
                    if kind == 'count':
                        kept = set(retained[scheme,mask]['paths'].split())
                k = verify_groups(taglist, groups, edges, cap)
                certs.extend(group_rows(label, groups, edges))
                cost2, cost3 = (sum(r for c,r in groups if len(c) == length) for length in [2,3])
                assert k == cost2+2*cost3
                if kind == 'count':
                    assert kept <= set(taglist)
                    rule = expand(taglist, kept, ell, ordering, acts)
                    lost = losses(taglist, rule, ell, ordering, acts)
                    assert lost == set(taglist)-kept and k == len(lost), (scheme, mask, k, len(lost))
                    count = k
                    winners.append(dict(scheme=scheme,mask=mask,paths=' '.join(sorted(kept))))
                    results.append(dict(scheme=scheme, mask=mask, lengths=' '.join(ell), paths=len(taglist),
                                        edges=len(edges), pairs=cost2, triples=cost3, minimum=k,
                                        **{m:len(failed(bad[m],ell)) for m in METHODS}))
                else:
                    for row in lower_counts(len(taglist),len(wrong),count,u,v,k):
                        bounds.append(dict(scheme=scheme,method=kind,m=len(wrong),minimum=count,
                                           u=u,v=v,units=k,pairs=cost2,triples=cost3,**row))
    return dict(groups=certs,retained=winners,subsets=results,bounds=bounds)

def attain(tabs, tags, xs, acts, bad, tables):
    main = uniq(tabs['ladder'],lambda r:(r['scheme'],r['method']))
    assert set(main) == set(product(ORDERS,METHODS))
    output = []
    for scheme in ORDERS:
        ordering = order(tags, xs, scheme)
        for m in METHODS:
            sel = lambda r:r['scheme'] == scheme and r['method'] == m
            rows = [r for r in tables['bounds'] if sel(r)]
            upper = max(r['combined'] for r in rows)
            pathloss = failed(bad[m], ELLS)
            target = main[scheme,m]
            assert int(target['n']) == len(tags) and int(target['fail']) == len(pathloss)
            assert upper == F(int(target['p_num']), int(target['p_den']))
            assert int(target['g_min']) == rows[0]['minimum']
            actions = [r for r in tabs['witnesses'] if sel(r) and r['tail']=='1' and
                       (int(r['a']),int(r['b'])) == (int(target['a']),int(target['b']))]
            assert len(actions) == len(tags)
            g = {}
            for r in actions:
                for e,x in zip(ELLS,r['ordered'].split(),strict=True):
                    g[r['tag'],e] = int(x)
            lost = losses(tags,g,ELLS,ordering,acts)
            a,b = len(lost-pathloss),len(pathloss-lost)
            assert (a,b) == (int(target['a']),int(target['b']))
            assert tail(a,b) == upper
            output.append(dict(scheme=scheme,method=m,paths=len(tags),minimum=rows[0]['minimum'],
                               failures=len(pathloss),a=a,b=b,units=rows[0]['units'],
                               upper=str(upper),largest=float(upper),at_b=' '.join(str(r['b']) for r in rows if r['combined']==upper)))
    return output

def partition(tags,xs,acts,supplied=None):
    must = {t for t in acts if not acts[t][0] <= 0 <= acts[t][1]}
    opt = set(acts)-must
    assert must.isdisjoint(opt) and all(acts[t] in {(-1,-1),(1,1)} for t in must)
    available = {t: (acts[t] if t in must else (-1,1)) for t in acts}
    unrestricted = {t: (acts[t] if t in opt else (-1,1)) for t in acts}
    all_low = sum(acts[t] == (-1,-1) for t in must)
    groups_m, rows_m = [], []
    for scheme in ORDERS:
        ordering = order(tags,xs,scheme)
        edges = local(ordering,available,ELLS)
        both = local(ordering,acts,ELLS)
        assert set(edges) <= set(both)
        assert not local(ordering,unrestricted,ELLS)
        assert not losses(tags,dict.fromkeys(acts,0),ELLS,ordering,unrestricted)
        label = dict(scheme=scheme, mask=15, budget='compulsory')
        caps = dict.fromkeys(tags,1)
        if supplied is None:
            groups, keep = assemble(tags,edges,caps,True)
        else:
            groups = recover_groups(label,supplied['compulsory_groups'],edges)
            found, = [r for r in supplied['partition'] if r['scheme']==scheme]
            keep = set(found['keep'].split())
        k = verify_groups(tags,groups,edges,caps)
        g = expand(tags,keep,ELLS,ordering,available)
        lost = losses(tags,g,ELLS,ordering,available)
        assert lost == set(tags)-keep and len(lost)==k and keep<=set(tags)
        assert lost == {t for t,e in must if g[t,e]!=acts[t,e][0]}
        groups_m.extend(group_rows(label,groups,edges))
        rows_m.append(dict(scheme=scheme,paths=len(tags),required=len(must),allowed_defer=len(opt),
            required_low=all_low,required_high=len(must)-all_low,
            required_paths=len({t for t,e in must}),deferrable_paths=len({t for t,e in opt}),
            edges=len(both),required_edges=len(edges),mixed_only=len(set(both)-set(edges)),
            deferrable_edges=0,required_min=k,deferrable_min=0,
            keep=' '.join(sorted(keep))))
    return dict(partition=rows_m,compulsory_groups=groups_m)

def generate(src, out, mode):
    start = time.monotonic()
    tags, xs, acts, bad, tabs, audit = inputs(src)
    names = ('groups','retained','subsets','bounds','attained','partition','compulsory_groups')
    payload = None
    if mode == 'verify':
        payload = {k:read(out/(k+'.csv')) for k in names}
    if mode == 'small':

        tags = tags[:12]
        masks = [1, 6, 14]
        b = {k:{v for v in s if v[0] in tags} for k,s in bad.items()}
        T = proof(tags,xs,acts,b,masks)
        assert T == proof(tags,xs,acts,b,masks,{k:stringify(x) for k,x in T.items()})
        for row in T['subsets']:
            edges = local(order(tags,xs,row['scheme']),acts,support(row['mask']))
            assert brute(tags,edges) == row['minimum']
        low = {(t,e):acts[t,e] for t in tags for e in ELLS}
        both = partition(tags,xs,low)
        assert both == partition(tags,xs,low,{k:stringify(x) for k,x in both.items()})
        for row in both['partition']:
            plate = {k:(x if x[0]*x[1]>0 else (-1,1)) for k,x in low.items()}
            assert brute(tags,local(order(tags,xs,row['scheme']),plate,ELLS)) == row['required_min']
        print('Small data tables checked',len(T['subsets']),len(T['groups']))
        return
    T = proof(tags,xs,acts,bad,range(1,16),payload)
    T['attained'] = attain(tabs,tags,xs,acts,bad,T)
    T.update(partition(tags,xs,acts,payload))
    print('Compulsory',[(r['scheme'],r['required_paths'],r['required_edges'],r['required_min']) for r in T['partition']])
    C = {(r['scheme'],r['mask']):r for r in T['subsets']}
    for s,mask in C:
        for j in range(4):
            assert C[s,mask]['minimum'] <= C[s,mask | (1<<j)]['minimum']
        for k in METHODS:
            assert C[s,mask][k] == len({r['tag'] for r in audit if r['error'] and
                       r['method'] == k and r['ell'] in support(mask)})
    paths = {p: digest(src/(p+'.csv')) for p in FILES}
    facts = dict(paths=len(tags),targets=len(acts),compulsory=sum(r['compulsory'] for r in audit)//2,
                 tables={k:len(v) for k,v in T.items()},sources=paths,program=digest(Path(__file__)))
    if mode == 'build':
        assert out.resolve() != src.resolve() and not out.exists()
        out.mkdir(parents=True)
        for k,v in T.items():
            write(out/(k+'.csv'),v)
        (out/'manifest.json').write_text(json.dumps(facts,sort_keys=True,indent=2)+'\n',encoding='utf-8')
    for k in names:
        assert stringify(T[k]) == read(out/(k+'.csv')),k
    if mode == 'build':
        assert facts == json.loads((out/'manifest.json').read_text('utf-8'))
    print('Verified',mode,len(acts),'requests',facts['tables'])
    for a in T['attained']:
        print(a['scheme'],a['method'],a['minimum'],a['units'],a['a'],a['b'],a['upper'])
    print('elapsed seconds',round(time.monotonic()-start,4))
    return facts

def brute(tags, edges):
    for h in range(len(tags)+1):
        for omitted in combinations(tags,h):
            if all(x in omitted or y in omitted for x,y in edges):
                return h
    raise AssertionError('No cover')

def reject(fn):
    try:
        fn()
    except (AssertionError,KeyError,ValueError):
        return
    raise AssertionError('Bad certificate accepted')

def unit():
    assert [legal(F(x,1000000)) for x in (218500000,218500001,229999999,230000000,
        230000001,241499999,241500000)] == [{-1},{-1,0},{-1,0},{0},{0,1},{0,1},{1}]
    assert tail(0,0)==1 and tail(18,5)==F(5569,1048576) and tail(29,0)==F(1,2**29)
    tags = list('abc')
    cap = dict.fromkeys(tags,1)
    edges = set(combinations(tags,2))
    assert verify_groups(tags,[(tuple(tags),1)],edges,cap)==2
    multi = [(('a','b'),1),(('a','c'),1)]
    assert verify_groups(tags,multi,edges,dict(a=2,b=1,c=1))==2
    bad_rows = [multi, [(('a','b'),2)], [(('a','a'),1)], [(('b','a'),1)],
                [(('a','b'),0)], [(('a','b'),-1)], [(('a','d'),1)], [(tuple(tags),1.0)]]
    for row in bad_rows:
        reject(lambda:verify_groups(tags,row,edges,cap))
    reject(lambda:verify_groups(tags,[(tuple(tags),1)],edges-{('b','c')},cap))

    xs = {'a': ('u','h',2,2,2),'b': ('u','h',2,2,2),'c': ('v','h',1,3,1)}
    acts = {('a','10'):(-1,0),('b','10'):(1,1),('c','10'):(0,1)}
    o = order(tags,xs,'MR')
    assert local(o,acts,['10']) == {('a','b'):('b','a','10')}
    reject(lambda:losses(tags,{('a','10'):-1,('b','10'):1,('c','10'):1},['10'],o,acts))

    tags = list('abcd')
    pairs = list(combinations(tags,2))
    sets = [set(v) for n in range(5) for v in combinations(tags,n)]
    checked = 0
    for bits in product((False,True),repeat=len(pairs)):
        graph = [p for flag,p in zip(bits,pairs) if flag]
        covers = [s for s in sets if all(s.intersection(p) for p in graph)]
        k0 = brute(tags,graph)
        for f in sets:
            for u,v in (TYPES['spectrum'],TYPES['finite']):
                k = min(u*len(g-f)+v*len(g&f) for g in covers)
                curve = list(lower_counts(len(tags),len(f),k0,u,v,k))
                top = max(r['combined'] for r in curve)
                for c in covers:
                    a,b = len(c-f),len(f-c)
                    assert tail(a,b) <= top and next(r['bound'] for r in curve if r['b']==b) <= a
                    checked += 1

    tags = list('abcde')
    edges = sorted(tuple(sorted((x,y))) for x,y in zip(tags,tags[1:]+tags[:1]))
    assert brute(tags,edges)==3 and all(not all(p in edges for p in combinations(g,2))
                                       for g in combinations(tags,3))
    assert len(tags)//2 == 2
    print('Unit checks passed. Finite comparisons',checked,'invalid examples rejected',len(bad_rows)+2)

def main():
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    parser = argparse.ArgumentParser(description='Reconstruct and test bounds on ordered rules for the Z paths.')
    parser.add_argument('mode',choices=('unit','small','build','verify'),default='verify',nargs='?')
    parser.add_argument('--source',type=Path,default=ROOT/'results/calculations/Z')
    parser.add_argument('--out',type=Path)
    parser.add_argument('--certificates',type=Path,default=ROOT/'results/certificates')
    arg = parser.parse_args()
    if arg.out and (arg.out.exists() or arg.out.resolve().is_relative_to(ROOT.parent)):
        parser.error('Use a fresh directory outside the supplied article.')
    if arg.mode == 'unit':
        unit()
        return
    if arg.mode == 'build':
        if arg.out is None:
            parser.error('Specify a fresh output directory with --out.')
        generate(arg.source,arg.out,'build')
        return
    if arg.mode == 'small':
        generate(arg.source,arg.certificates,'small')
        return
    unit()
    generate(arg.source,arg.certificates,'small')
    proof=generate(arg.source,arg.certificates,'verify')
    if arg.out:
        arg.out.mkdir(parents=True)
        (arg.out/'Coverage.json').write_text(json.dumps(proof,indent=2)+'\n',encoding='utf-8')

if __name__ == '__main__':
    main()

