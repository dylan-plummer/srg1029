"""Construct SRG(1029,500,235,250) from two indexed copies of the edges of K7."""
from itertools import combinations
from pathlib import Path

import networkx as nx
import numpy as np

HERE = Path(__file__).resolve().parent
STARTER = (0, 1, 7, 3, 18, 14, 20, 19, 17, 2, 8, 5, 16, 6, 9, 12, 13, 15, 11, 4, 10)


def schedules():
    edges = list(combinations(range(7), 2))
    lut = {e:i for i,e in enumerate(edges)}
    triangle = np.array([[i!=j and bool(set(a)&set(b)) for j,b in enumerate(edges)]
                         for i,a in enumerate(edges)], dtype=int)
    assert sorted(STARTER) == list(range(21))
    schedules = []
    for t in range(7):
        move = [lut[tuple(sorted(((i-t)%7, (j-t)%7)))] for i,j in edges]
        labels = np.array(STARTER)[move]
        schedules.append(triangle[np.ix_(labels,labels)])
    schedules.append(triangle)
    assert np.array_equal(sum(schedules), 4*(np.ones((21,21),int)-np.eye(21,dtype=int)))
    return schedules


def construct():
    triangles = schedules()
    # Each local layer graph joins disjoint labels, and agrees with itself on no loop.
    nonidentity = np.ones((21,21),int) - np.eye(21,dtype=int)
    tiles = np.stack([nonidentity - a for a in triangles]+[nonidentity])
    points = np.array([(x,y) for x in range(7) for y in range(7)])
    delta = (points[:, None, :] - points[None, :, :]) % 7
    x,y = delta[:,:,0],delta[:,:,1]
    inv = np.array([0]+[pow(a,-1,7) for a in range(1,7)])
    dirs = (y*inv[x])%7
    dirs[x==0] = 7
    np.fill_diagonal(dirs,8)
    adjacency = np.block([[tiles[:,i,j][dirs] for j in range(21)] for i in range(21)])
    assert np.array_equal(adjacency,adjacency.T) and not adjacency.diagonal().any()
    assert np.all(adjacency.sum(1)==500)
    assert np.array_equal(adjacency@adjacency,250*np.eye(1029,dtype=int)-15*adjacency+250)
    nx.write_graph6(nx.from_numpy_array(adjacency), HERE.parent/'graphs'/'srg1029_500_235_250.g6',header=False)
    print('matrix identity passed: 1029 vertices degree 500 lambda 235 mu 250')


if __name__ == '__main__':
    construct()
