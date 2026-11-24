"""Check explicit automorphisms and compute the full group order with bliss and nauty."""
from itertools import combinations, product
from pathlib import Path

import igraph as ig
import pynauty
from audit_1029 import decode, G6

edges = list(combinations(range(7),2))
r = decode(G6.read_bytes())
neighbours = {i:[j for j in range(len(r)) if mask>>j & 1] for i,mask in enumerate(r)}
generators = [
    (1,0,0,1,1), (0,1,0,1,1), (0,0,1,1,1),
    (0,0,0,2,1), (0,0,0,1,3)
]
for a,b,c,s,u in generators:
    p = []
    for (i,j),x,y in product(edges,range(7),range(7)):
        index = edges.index(tuple(sorted(((s*i+c)%7,(s*j+c)%7))))
        p.append(49*index+7*((u*x+a)%7)+(u*(s*y+c*x)+b)%7)
    assert sorted(p)==list(range(1029))
    for i,adjacent in neighbours.items():
        assert {p[j] for j in adjacent}==set(neighbours[p[i]])

g = ig.Graph(n=len(r),edges=[(i,j) for i,row in neighbours.items() for j in row if i<j])
bliss_order = g.count_automorphisms(sh='flm')
ng = pynauty.Graph(number_of_vertices=len(r),adjacency_dict=neighbours)
_, mantissa, exponent, _, orbit_count = pynauty.autgrp(ng)
nauty_order = round(mantissa*(10**exponent))
assert bliss_order==nauty_order==6174 and orbit_count==1
print('five explicit permutations preserve adjacency')
print('bliss order',bliss_order,'nauty order',nauty_order,'vertex orbits',orbit_count)
