# FastSimpleGraphs.jl

[![Line coverage](https://raw.githubusercontent.com/JoeyT1994/FastSimpleGraphs.jl/coverage/coverage.svg)](https://github.com/JoeyT1994/FastSimpleGraphs.jl/actions/workflows/Coverage.yml)

FastSimpleGraphs.jl provides algorithms for simple, undirected graphs with arbitrary
vertex labels. It has no package dependencies.

FastSimpleGraphs.jl and [SimpleGraphs.jl](https://github.com/scheinerman/SimpleGraphs.jl)
are independent packages. Here, *simple* means that the graph has no self-loops or
parallel edges.

```julia
using Pkg
Pkg.add("FastSimpleGraphs")
```

## Usage

```julia
using FastSimpleGraphs

g = grid((4, 4))                            # vertices are (i, j) tuples
add_edge!(g, (1, 1) => (2, 2))
neighbors(g, (1, 1))                        # [(2, 1), (1, 2), (2, 2)]
shortest_path(g, (1, 1), (4, 4))            # a vector of edges
edge_coloring(g)                            # layers of disjoint edges

h = Graph(["a", "b", "c"], ["a" => "b", "b" => "c"])
center(h)                                   # ["b"]
```

## Timings

Against Graphs.jl 1.15, NamedGraphs.jl 0.14 and SimpleGraphs.jl 0.8 on a 40×40 grid, in
microseconds (Julia 1.11, one laptop), with FastSimpleGraphs.jl's speedup in brackets. All but Graphs.jl
are addressing their vertices by `(i, j)` name here. Graphs.jl uses integers.

| | Graphs.jl | NamedGraphs.jl | SimpleGraphs.jl | FastSimpleGraphs.jl |
|---|---|---|---|---|
| Shortest path, corner to corner | 230 (16×) | 245 (18×) | 396 (30×) | 14 |
| Eccentricity of a vertex | 234 (19×) | 285 (23×) | 458 (43×) | 12 |
| Steiner tree, 3 terminals | 793 (9×) | 810 (9×) | – | 90 |
| Centre of a spanning tree | 362,000 (14,300×) | 450,000 (17,800×) | 665,000 (27,700×) | 25 |
| Induced subgraph, 400 vertices | 67 (3×) | 130 (6×) | 253 (11×) | 24 |
| Connected components | 28 (1.6×) | 29 (1.7×) | 529 (33×) | 17 |
| Build the grid | 104 (1.2×) | 155 (1.8×) | 8,440 (96×) | 87 |
| Copy | 32 (0.8×) | 255 (6×) | 1,610 (37×) | 41 |
| `has_edge` on every edge | 22 (0.6×) | 144 (4×) | 44 (1.1×) | 37 |
| `neighbors` of every vertex | 0.7 (0.15×) | 58 (12×) | 188 (40×) | 4.7 |

SimpleGraphs.jl is timed with its cache of earlier results switched off.

The algorithms are faster because they are written for unweighted, undirected graphs only.
Looking a vertex up by name costs an array read when the names are integers or tuples of
integers, as on a lattice, and a hash of the name otherwise. Graphs.jl skips even that, so it
wins when a loop does nothing but look up integer vertices.

## What is in it

- **Graphs**: `Graph`, `Edge`, `vertices`, `edges`, `neighbors`, `degree`, `has_edge`,
  `add_edge!`, `remove_vertex!`, `subgraph`, `rename_vertices`, …
- **Traversal**: `shortest_path`, `connected_components`, `is_tree`, `center`, `diameter`,
  `postorder_edges`, `steiner_tree`, `spanning_tree`, `forest_cover`, `edge_sweep`
- **Loops**: `cycles`, `generalized_loops`
- **Edge colouring**: `edge_coloring`
- **Lattices**: `grid`, `chain`, `ring`, `comb_tree`, `hexagonal_lattice`, `triangular_lattice`,
  `heavy_hexagonal_lattice`, `lieb_lattice`, `kagome_lattice`, `penrose_tiling`
- **Partitions**: `PartitionedGraph`, `quotient`, `partitions`, `partition_edges`
- **Planar embeddings**: `planar_embedding`, `faces`, `vertex_polygon`

Graphs are undirected, unweighted and without self-loops.

A lookup by name costs a hash. Every algorithm in the package avoids it by working on vertex
positions internally, and your own hot loops can do the same with `vertex_index(g, v)` and
`neighbor_indices(g, i)`.

A type that wraps a `Graph` gets all of the queries by subtyping `AbstractGraph` and defining
`FastSimpleGraphs.graph(x)`.

Written mostly by Claude, with a bit of human guidance.
