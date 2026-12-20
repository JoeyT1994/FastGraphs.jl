# FastGraphs.jl

[![CI](https://github.com/JoeyT1994/FastGraphs.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/JoeyT1994/FastGraphs.jl/actions/workflows/CI.yml)

Undirected graphs with arbitrarily named vertices, and the graph algorithms that tensor network
codes need. No dependencies.

## Installation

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
edge_sweep(g)                               # a belief propagation message schedule
edge_coloring(g)                            # layers of disjoint edges
```

## Design

A `Graph{V}` keeps its vertex names in one vector and a `Dict` from name to position, and
stores the edges as sorted adjacency lists of positions. Every algorithm runs on those integers
and only translates names on the way in and out.

- `vertices(g)` is a read-only vector, with `v in vertices(g)` a hash lookup.
- `neighbors(g, v)` is a view into the graph, not a copy.
- `remove_vertex!` moves the last vertex into the gap, so it costs the degrees of the two vertices.
- `add_edge!` adds missing vertices. Self-loops are an error.
- Edges are `Edge(src, dst)`. `edges(g)` gives each edge once, `directed_edges(g)` both ways.
- Only undirected, unweighted simple graphs are supported.

## Performance

Times in microseconds against NamedGraphs.jl 0.14 (with Graphs.jl) on a 40×40 grid, Julia 1.11,
one laptop. Treat the ratios as a guide.

| | NamedGraphs | FastGraphs |
|---|---|---|
| Message schedule (`edge_sweep`) | 1,050,000 | 285 |
| `boundary_edges` of every vertex | 54,000 | 185 |
| Partition into rows | 5,300 | 80 |
| `postorder_edges` | 1,680 | 22 |
| `steiner_tree`, 3 terminals | 790 | 86 |
| `shortest_path`, corner to corner | 243 | 14 |
| `copy` | 256 | 41 |
| `neighbors` of every vertex | 60 | 39 |

Lookups by name are bounded by hashing the name, so single queries gain the least and whole
algorithms the most.

## What is in it

| | |
|---|---|
| Queries | `vertices`, `edges`, `directed_edges`, `nvertices`, `nedges`, `has_vertex`, `has_edge`, `neighbors`, `degree`, `incident_edges`, `boundary_edges`, `leaves`, `vertex_index`, `ordered_edge`, `collect_vertices` |
| Modification | `add_vertex!`, `remove_vertex!`, `add_edge!`, `add_edges!`, `remove_edge!`, `remove_edges!`, `merge_vertices!`, and the copying forms without `!`; `rename_vertices`, `subgraph`, `edge_subgraph` |
| Traversal | `is_connected`, `connected_components`, `is_tree`, `is_chain`, `is_ring`, `shortest_path`, `postorder_edges`, `postorder_vertices`, `eccentricity`, `center`, `radius`, `diameter`, `periphery` |
| Trees | `spanning_tree`, `spanning_forest`, `forest_cover`, `edge_sweep`, `steiner_tree` |
| Loops | `generalized_loops`, `cycles`, `cycle_edges` |
| Colouring | `edge_coloring`, `restrict_edge_coloring` |
| Lattices | `grid`, `chain`, `ring`, `comb_tree`, `hexagonal_lattice`, `triangular_lattice`, `heavy_hexagonal_lattice`, `lieb_lattice`, `kagome_lattice`, `penrose_tiling`, `interaction_graph` |
| Partitions | `PartitionedGraph`, `Partition`, `PartitionEdge`, `quotient`, `partition`, `partitions`, `partition_edge`, `partition_edges`, `linking_edges` |
| Planar embeddings | `planar_embedding`, `faces`, `outer_face`, `face_vertices`, `face_of_dart`, `vertex_polygon`, `positions` |

## Wrapping a graph

A type that holds a `Graph` gets every query by subtyping `AbstractGraph` and defining `graph`:

```julia
struct Network{V} <: AbstractGraph{V}
    g::Graph{V}
    # ...
end
FastGraphs.graph(n::Network) = n.g

center(Network(grid((3, 3))))               # [(2, 2)]
```

## Coming from Graphs.jl and NamedGraphs.jl

| There | Here |
|---|---|
| `NamedGraph`, `NamedEdge` | `Graph`, `Edge` |
| `nv`, `ne` | `nvertices`, `nedges` |
| `rem_vertex!`, `rem_edge!`, `rem_edges!`, … | `remove_vertex!`, `remove_edge!`, `remove_edges!`, … |
| `all_edges` | `directed_edges` |
| `leaf_vertices`, `is_leaf_vertex` | `leaves`, `is_leaf` |
| `encoded_vertex(g, v)`, `decoded_vertex(g, i)` | `vertex_index(g, v)`, `vertices(g)[i]` |
| `a_star` | `shortest_path` |
| `post_order_dfs_edges`, `post_order_dfs_vertices` | `postorder_edges`, `postorder_vertices` |
| `forest_cover_edge_sequence(g; root_vertex)` | `edge_sweep(g; root)` |
| `leafless_edge_induced_subgraphs` | `generalized_loops` |
| `unique_simplecycles_limited_length`, `cycle_to_path` | `cycles`, `cycle_edges` |
| `edge_color` | `edge_coloring` |
| `named_grid`, `named_path_graph`, `named_cycle_graph`, `named_comb_tree` | `grid`, `chain`, `ring`, `comb_tree` |
| `named_hexagonal_lattice_graph`, `named_triangular_lattice_graph` | `hexagonal_lattice`, `triangular_lattice` |
| `QuotientVertex`, `QuotientEdge` | `Partition`, `PartitionEdge` |
| `quotient_graph`, `unpartitioned_graph` | `quotient`, `graph` |
| `quotientvertex`, `quotientvertices`, `quotientedge`, `quotientedges` | `partition`, `partitions`, `partition_edge`, `partition_edges` |

Beyond the names:

- `vertices(g)` is an `AbstractVector`, so `keytype` of it is `Int`. Use `vertextype(g)`.
- Removing a vertex reorders the vertices (see above).
- `shortest_path`, `steiner_tree`, `forest_cover` and `edge_coloring` return valid answers that
  may break ties differently.
- `partitions` and `partition_edges` return plain vectors. `PartitionedGraph` does not copy the graph it
  is given.
- `edge_coloring` needs no solver package: it tries colour exchanges, then Misra–Gries (Δ + 1
  colours), then exhaustive search when a specific number of colours is asked for.
