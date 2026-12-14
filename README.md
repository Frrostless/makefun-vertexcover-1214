# makefun-vertexcover-1214

[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Frrostless/makefun-vertexcover-1214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Frrostless/makefun-vertexcover-1214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs (at most 40 vertices each), entered in the make.fun bounty "Minimum Vertex Cover: Fast Exact Graph Kernel". The solver reads the batch from `/input/<id>.in` and writes one cover size per line to `/output/<id>.out`.

It treats each graph as a maximum independent set problem over integer bitmasks: connected components add up, complement components (a join) take the max, bipartite components are settled by Koenig's theorem via maximum matching, and the rest go to a bit-parallel Tomita-style branch and bound for maximum clique on the complement graph with a greedy-colouring bound.
