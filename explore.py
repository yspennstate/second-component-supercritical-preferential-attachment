#!/usr/bin/env python3
"""Exact simple fixed-vertex preferential attachment; no endpoint reinforcement
until a proposed simple edge is accepted. All printed observations are actual runs.
Run: python3 explore.py > explore_out.txt
"""
import random, math, time, json, sys
from collections import Counter


def sample_vertex(rng, n, alpha, endpoints):
    if rng.random() * (alpha*n + len(endpoints)) < alpha*n:
        return rng.randrange(n)
    return endpoints[rng.randrange(len(endpoints))]


def simulate(n, alpha, eps, seed):
    rng = random.Random(seed)
    m = math.floor(n*alpha/(2*(alpha+1))*(1+eps))
    parent = list(range(n)); size = [1]*n
    endpoints = []; edges = set(); rejected = 0
    def root(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]; v = parent[v]
        return v
    for _ in range(m):
        while True:
            u = sample_vertex(rng,n,alpha,endpoints)
            v = sample_vertex(rng,n,alpha,endpoints)
            e = (min(u,v),max(u,v))
            if u != v and e not in edges: break
            rejected += 1
        edges.add(e); endpoints.extend((u,v))
        a,b = root(u),root(v)
        if a != b:
            if size[a] < size[b]: a,b = b,a
            parent[b]=a; size[a]+=size[b]
    comps = sorted((size[v] for v in range(n) if parent[v]==v),reverse=True)
    l1,l2 = comps[:2]
    giant = root(max(range(n), key=lambda v: size[v] if parent[v]==v else 0))
    giant_edges = sum(root(u)==giant for u,v in edges)
    nrem=n-l1; mrem=m-giant_edges
    delta=1-mrem/(nrem*alpha/(2*(alpha+1)))
    x=eps**3*n
    return dict(n=n,alpha=alpha,eps=eps,x=x,seed=seed,m=m,L1=l1,L2=l2,
                ratio=l2*eps**2/math.log(x),giant_surplus=giant_edges-l1+1,
                residual_delta_over_eps=delta/eps,rejected=rejected)


def sampler_check():
    n=4; alpha=.7; edges={(0,1),(0,2)}; endpoints=[0,1,0,2]
    w=[alpha+2,alpha+1,alpha+1,alpha]
    legal=[(u,v) for u in range(n) for v in range(u+1,n) if (u,v) not in edges]
    z=sum(w[u]*w[v] for u,v in legal)
    rng=random.Random(91537); cnt=Counter(); total=60000
    while sum(cnt.values())<total:
        u=sample_vertex(rng,n,alpha,endpoints);v=sample_vertex(rng,n,alpha,endpoints)
        e=(min(u,v),max(u,v))
        if u!=v and e not in edges:cnt[e]+=1
    chi2=sum((cnt[e]-total*w[e[0]]*w[e[1]]/z)**2/(total*w[e[0]]*w[e[1]]/z) for e in legal)
    print('SAMPLER_CHECK '+json.dumps(dict(counts={str(e):cnt[e] for e in legal},expected={str(e):total*w[e[0]]*w[e[1]]/z for e in legal},chi2=chi2,df=len(legal)-1)),flush=True)
    assert chi2<30


def main():
    print('this paper exact simple-process exploration; Python '+sys.version.split()[0],flush=True)
    print('Seeds deterministic. The finite grid is evidence only, not an asymptotic test.',flush=True)
    sampler_check(); start=time.time(); rows=[]
    for alpha in (.25,1.,4.):
        for n in (20000,80000,320000):
            for regime in ('power','slow'):
                eps=.9*n**(-1/6) if regime=='power' else (10*math.log(math.log(n))/n)**(1/3)
                for rep in range(3):
                    seed=250000+len(rows)
                    row=simulate(n,alpha,eps,seed);row['regime']=regime
                    rows.append(row);print('RUN '+json.dumps(row,sort_keys=True),flush=True)
    with open('explore_data.json','w') as f:json.dump(rows,f,indent=2)
    print('SUMMARY '+json.dumps(dict(runs=len(rows),max_ratio=max(r['ratio'] for r in rows),min_ratio=min(r['ratio'] for r in rows),seconds=time.time()-start)),flush=True)

if __name__=='__main__':main()
