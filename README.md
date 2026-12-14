[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/bento14/min-vertex-cover-fast/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/bento14/min-vertex-cover-fast/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to
40 vertices — entry for the
[make.fun bounty](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd),
where the least CPU time among exact entries wins.

`main.py` (Python 3 standard library only) reads the batch from the
single `.in` file in `MAKEFUN_INPUT_DIR` (fallback `/input`) and writes
one cover size per line to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (fallback `/output`).

## How it works

Minimum vertex cover = N − (maximum independent set size), so each graph
is solved as a maximum independent set problem on integer bitmasks,
choosing the method by graph shape:

- **Components** are solved separately, so disjoint unions of cliques or
  cycles stay trivial instead of exploding a whole-graph search.
- **Bipartite** components are solved exactly by maximum matching
  (Kőnig's theorem: cover size = matching size).
- **Very sparse, leafy** components use branch-and-bound with degree≤1
  reductions, branching on a maximum-degree vertex.
- **Everything else** uses a Tomita-style maximum-clique search on the
  complement graph with a greedy-colouring bound (BBMC bitmask form),
  seeded by a greedy independent set and — unless dense — relabelled
  lowest-degree first so the colouring bound tightens on reducible
  graphs with leaves and paths around a hard core.

Duplicate or reversed edge lines collapse into the adjacency bitmasks,
isolated vertices never enter a cover, and parsing is a single
`map(int, data.split())` pass to keep per-graph overhead low.

## Verification

Checked against brute force on 600 random small graphs (varied density,
bipartite, trees, planted covers, complements) and against all three
public examples of the bounty, including the 38-graph random-regular
practice test.
