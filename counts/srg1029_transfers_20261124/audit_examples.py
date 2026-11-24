"""Verify the two exports via the release decoder and two automorphism engines."""
from pathlib import Path
import sys
import networkx as nx
import igraph as ig
import pynauty
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'code'))
from verify_srg import read_graph6,check_srg
for k,l,m in ((490,225,240),(504,253,240)):
    path=HERE/f'mixed_{k}_{l}_{m}.g6'
    matrix=read_graph6(path);assert check_srg(matrix,(1030,k,l,m))
    graph=nx.from_graph6_bytes(path.read_bytes().strip())
    sets={i:list(graph[i]) for i in graph}
    _,size,exp,_,num=pynauty.autgrp(pynauty.Graph(1030,adjacency_dict=sets))
    order=round(size*10**exp)
    bliss=ig.Graph(n=1030,edges=list(graph.edges)).count_automorphisms(sh='flm')
    assert order==bliss
    print(k,'verified all 529935 pairs, full automorphism group order',order,'vertex orbits',num)
