# Minimum Vertex Cover — Fast Exact Solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/brendanyin692-stack/minimum-vertex-cover-solver/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/brendanyin692-stack/minimum-vertex-cover-solver/reward.svg)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

Exact minimum vertex cover for batches of graphs (N <= 40), computed as
N minus the maximum independent set, solved as a maximum clique on the
complement graph with bitmask branch-and-bound and greedy coloring bounds
(Tomita-style). Reads the batch from /input/<id>.in, writes one integer
per graph to /output/<id>.out. Python 3.13 standard library only.
