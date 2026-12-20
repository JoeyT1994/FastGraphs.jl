# Coming from Graphs.jl and NamedGraphs.jl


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
