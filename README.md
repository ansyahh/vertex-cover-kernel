# Vertex Cover Kernel — exact covers from bitsets

[![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ansyahh/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ansyahh/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

An entry for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd):
given a batch of graphs of up to 40 vertices, write the size of a
minimum vertex cover of each, fastest exact program wins.

`main.py` (Python 3.13, standard library only) keeps adjacency in
integers used as bitsets and splits each graph into components.
A bipartite component is answered by a maximum matching, by
Koenig's theorem.  Other components go through the complement of a
maximum independent set: sparse ones by branching on a vertex of
most neighbours while taking any vertex of at most one neighbour
outright (memoised on the surviving vertex mask), denser ones as a
maximum clique in the complement graph, pruned by a greedy
colouring bound and seeded with greedy independent sets.  Repeated
edge lines collapse into the same adjacency bit, so duplicates cost
nothing.

Run it with:

```sh
python3 main.py
```
