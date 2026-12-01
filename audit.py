#!/usr/bin/env python3
"""Exact finite checks and adversarial numerical checks; these do not prove limits."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import factorial, log, exp
import json

def rising(a,k):
    x=F(1)
    for j in range(k):x*=a+j
    return x

def graph_key(seq):return tuple(sorted((min(u,v),max(u,v)) for u,v in zip(seq[::2],seq[1::2])))

def mass(key,n,a):
    m=len(key);deg=[0]*n;mult=Counter(key)
    for u,v in key:deg[u]+=1;deg[v]+=1
    numerator=F(factorial(m)*2**m)
    for d in deg:numerator*=rising(a,d)
    denominator=rising(n*a,2*m)
    for (u,v),r in mult.items():denominator*=factorial(r)*(2**r if u==v else 1)
    return numerator/denominator

def l1(key,n):
    p=list(range(n))
    def root(v):
        while p[v]!=v:v=p[v]
        return v
    for u,v in key:p[root(u)]=root(v)
    return max(Counter(root(v) for v in range(n)).values())

counts=Counter(graph_key(s) for s in product(range(4),repeat=8))
assert sum(counts.values())==4**8
for a in (F(1),F(1,2)):
    total=F(0)
    for key,count in counts.items():
        deg=[0]*4
        for u,v in key:deg[u]+=1;deg[v]+=1
        seq_prob=F(1)
        for d in deg:seq_prob*=rising(a,d)
        seq_prob/=rising(4*a,8)
        assert count*seq_prob==mass(key,4,a)
        total+=mass(key,4,a)
    assert total==1
    print('EXACT_MASS',json.dumps({'alpha':str(a),'endpoint_sequences':4**8,'multigraphs':len(counts),'total_probability':str(total)}))
    # H is the double edge on {0,1}; it has a cycle and is not a tree.
    H=((0,1),(0,1)); outside=sorted(set(graph_key(s) for s in product(range(2),repeat=4)))
    joint={key:mass(tuple(sorted(H+tuple((u+2,v+2) for u,v in key))),4,a) for key in outside}
    z=sum(joint.values());expected={key:mass(key,2,a) for key in outside}
    assert all(joint[key]/z==expected[key] for key in outside)
    allowed=[key for key in outside if l1(key,2)<2]
    p_allow=sum(expected[key] for key in allowed)
    z_allow=sum(joint[key] for key in allowed)
    assert all(joint[key]/z_allow==expected[key]/p_allow for key in allowed)
    tv=1-p_allow
    assert tv>0
    print('REGENERATION_AND_SELECTION',json.dumps({'alpha':str(a),'cyclic_H':'double edge','residual_graphs':len(outside),'P_unique_largest_condition':str(p_allow),'TV_selected_vs_unconditioned':str(tv),'exact_conditioned_law_check':True}))

# f_N(delta)=delta^-2 log(N delta^3) decreases when N delta^3>exp(3/2).
# Explore very slow critical-window escape using logs to avoid overflow.
for log_n in (20.,100.,1000.,1e5):
    for log_x in (2.,3.,10.):
        if log_x>=log_n:continue
        log_eps=(log_x-log_n)/3
        for ratio in (1.,1.01,2.,10.,1e4):
            quotient=exp(-2*log(ratio))*(log_x+3*log(ratio))/log_x
            assert quotient<=1+1e-12
        # Required separation is exactly log(x)/x, regardless of epsilon log(n).
        separation=log_x*exp(-log_x)
        print('ADVERSARIAL_SCALE',json.dumps({'log_n':log_n,'log_x':log_x,'log_epsilon':log_eps,'f_over_epsilon_n':separation,'monotonicity_checked':True}))
print('ALL_EXECUTED_CHECKS_PASSED; these are finite checks, not a substitute for proof review.')
