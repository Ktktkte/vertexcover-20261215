# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Ktktkte/vertexcover-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Ktktkte/vertexcover-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of graphs with up to 40 vertices,
computed as `N - alpha(G)` where `alpha` is the maximum independent set
size. The solver first applies leaf/isolated-vertex reductions (a leaf is
taken into the independent set and its neighbor excluded, repeatedly),
then runs a bitset branch-and-bound maximum-clique search (BBMC style) on
the complement graph: a greedy clique cover of the remaining graph gives
the coloring bound for each branch vertex, and two greedy independent
sets seed the incumbent. Sparse, degree-irregular cores are relabeled by
ascending degree before branching, which makes the bit-order search
robust to input vertex ordering; regular or dense cores skip that cost.
Adjacency is stored as Python integer bitmasks, so duplicate or reversed
edges collapse automatically. The program is deterministic and uses only
the Python standard library.

Bounty: https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd

## Run

```sh
python3 -P -s main.py            # reads /input/<id>.in, writes /output/<id>.out
python3 -P -s main.py in_dir out_dir   # local testing with explicit directories
```

Input: first line `T`, then per graph `N M` followed by `M` edge lines
`u v`. Output: one exact minimum vertex cover size per line, in input
order.
