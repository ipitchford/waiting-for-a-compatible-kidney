"""Exact one-arrival check on labelled, independently sampled donor graphs."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

def distribution(labels, ph, pe, use_graph):
    # The new pair has label 0. The sole bridge is known incompatible
    # with the old waiting patients, so only the new edge can start.
    m=len(labels)
    p=[ph if t=='H' else pe for t in labels]
    law=defaultdict(F)
    law[tuple(range(m))]+=1-p[0]
    if use_graph:
        # Explicitly assign every possible directed edge to an old patient.
        edges=[(i,j) for i in range(m) for j in range(1,m) if i!=j]
        for bits in product([0,1],repeat=len(edges)):
            graph={e for e,b in zip(edges,bits) if b}
            weight=p[0]*prod(p[j] if b else 1-p[j] for (i,j),b in zip(edges,bits))
            def follow(d,waiting,w):
                for typ in ('H','E'):
                    choices=[j for j in waiting if (d,j) in graph and labels[j]==typ]
                    if choices:
                        for j in choices:
                            follow(j,tuple(x for x in waiting if x!=j),w/len(choices))
                        return
                law[waiting]+=w
            follow(0,tuple(range(1,m)),weight)
    else:
        def fresh(waiting,w):
            for typ in ('H','E'):
                choices=[j for j in waiting if labels[j]==typ]
                if choices:
                    miss=(1-p[choices[0]])**len(choices)
                    for j in choices:
                        fresh(tuple(x for x in waiting if x!=j),w*(1-miss)/len(choices))
                    w*=miss
            law[waiting]+=w
        fresh(tuple(range(1,m)),p[0])
    assert sum(law.values())==1
    return dict(law)

count=0
for m in range(1,5):
    for labels in product("HE",repeat=m):
        for ph,pe in [(F(1,20),F(1,10)),(F(1,3),F(5,7))]:
            assert distribution(labels,ph,pe,True)==distribution(labels,ph,pe,False)
            count+=1
print(f"PASS: {count} exact post-arrival labelled pool laws")
