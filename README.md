# mf-vertex-cover-1214

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/chillboy67/mf-vertex-cover-1214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/chillboy67/mf-vertex-cover-1214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 undirected graphs
(N ≤ 40), in pure Python 3 standard library. As graded, `main.py` reads
the batch from the only file in `/input` and writes one integer per
graph to `/output/<id>.out`; with file arguments, or no `/input`
directory, it reads stdin and writes stdout so the public sample can be
checked locally. Repeated edge lines are harmless (adjacency is a
bitmask OR).

## Algorithm

The answer is `N` minus the size of a maximum independent set.

1. **Kernel reductions** on bitmask adjacency: isolated vertices and
   leaves join the independent set (a leaf's neighbour leaves with
   it), and so does a degree-2 vertex whose two neighbours are
   adjacent. This alone settles trees, forests and much of the sparse
   and bipartite cases.
2. **Component split**: the remaining core is flooded into connected
   components, each solved separately (a cycle component contributes
   half its vertices). This keeps disjoint unions — triangles, odd
   cycles, cliques — trivial instead of exponential.
3. **Per-component exact search**, chosen by the core's degree
   profile:
   - denser or near-regular cores: a bitset maximum-clique search on
     the complement graph with a greedy-colouring bound (BBMC style),
     seeded with a lowest-degree-first greedy independent set;
   - sparse irregular cores: branch-and-bound on a maximum-degree
     vertex (take it into the independent set, or drop it), with the
     same reductions at every node and memoisation on the remaining
     mask.

## Run it

```sh
python3 -P -s main.py < sample.txt   # public sample: prints 3, 3, 2
python3 -P -s main.py                # graded form: /input -> /output
```

## Local verification

- Public sample: output `3 / 3 / 2`, via both stdin and file arguments.
- Brute-force agreement on 920 random graphs with N ≤ 22 (all subset
  enumeration), across densities from empty to complete.
- Known answers on structured graphs: 5×8 grid (20), 5-cube (16),
  K₂₀,₂₀ and crown graph (20), Petersen (6), Kneser K(8,2) (21) and
  K(7,2) (15), Paley 17/29/37 (14/25/33), wheel and cycle on 40
  vertices (21/20), complete 13-partite (36), 13 triangles (26),
  eight 5-cycles (24), Grötzsch graph (6), its Mycielskian (12),
  K₄₀ (39), empty/star/path on 40 vertices (0/1/20).
- Simulated 64-graph batches (random regular, medium, sparse, dense,
  bipartite/tree, planted-cover and circulant graphs, plus 64 copies
  of K₄₀ with every edge listed twice) each finish in roughly
  0.05–0.13 s wall time including Python start-up on the development
  machine, against the 1.9 s per-test cap. Output is deterministic:
  repeated runs write identical bytes.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
