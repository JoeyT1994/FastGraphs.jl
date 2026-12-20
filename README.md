# FastGraphs.jl

[![CI](https://github.com/JoeyT1994/FastGraphs.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/JoeyT1994/FastGraphs.jl/actions/workflows/CI.yml)

Undirected graphs whose vertices can be named by anything, with the algorithms tensor network
codes need. No dependencies.

```julia
using Pkg
Pkg.add("FastGraphs")
```

## Usage

```julia
using FastGraphs

g = grid((4, 4))                            # vertices are (i, j) tuples
add_edge!(g, (1, 1) => (2, 2))
neighbors(g, (1, 1))                        # [(2, 1), (1, 2), (2, 2)]
shortest_path(g, (1, 1), (4, 4))            # a vector of edges
edge_coloring(g)                            # layers of disjoint edges

h = Graph(["a", "b", "c"], ["a" => "b", "b" => "c"])
center(h)                                   # ["b"]
```

## Timings

Against Graphs.jl 1.15 on a 40×40 grid, in microseconds (Julia 1.11, one laptop). FastGraphs is
addressing its vertices by `(i, j)` name here, and Graphs.jl by integer.

| | Graphs.jl | FastGraphs |
|---|---|---|
| Shortest path, corner to corner | 228 | 14 |
| Eccentricity of a vertex | 234 | 11 |
| Steiner tree, 3 terminals | 802 | 86 |
| Centre of a spanning tree | 370,000 | 25 |
| Induced subgraph, 400 vertices | 67 | 22 |
| Connected components | 28 | 17 |
| Build the grid | 118 | 91 |
| Copy | 35 | 42 |
| `has_edge` on every edge | 22 | 85 |

The algorithms are faster because they are written for unweighted, undirected graphs only. A
single lookup by name costs a hash of the name, so Graphs.jl wins when a loop does nothing but
look up integer vertices.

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

A lookup by name costs a hash. Loops that need every nanosecond can work with positions
instead, through `vertex_index(g, v)` and `neighbor_indices(g, i)`.

A type that wraps a `Graph` gets all of the queries by subtyping `AbstractGraph` and defining
`FastGraphs.graph(x)`.

Coming from Graphs.jl or NamedGraphs.jl? See [the table of names](docs/migrating.md).
