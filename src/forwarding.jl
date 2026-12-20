# Every query below works on any `AbstractGraph` that defines `graph`, by forwarding to the
# `Graph` it wraps. Modification is left to the wrapper, which knows what else to update.
for f in (
        :nvertices, :nedges, :vertices, :edges, :directed_edges, :has_vertex, :has_edge,
        :neighbors, :degree, :incident_edges, :boundary_edges, :leaves, :is_leaf, :vertex_index,
        :neighbor_indices,
        :ordered_edge, :collect_vertices, :subgraph, :edge_subgraph, :is_connected,
        :connected_components, :is_tree, :is_chain, :is_ring, :eccentricity, :eccentricities,
        :center, :radius, :diameter, :periphery, :shortest_path, :postorder_vertices,
        :postorder_edges, :spanning_tree, :spanning_forest, :forest_cover, :edge_sweep,
        :default_root, :steiner_tree, :generalized_loops, :cycles, :edge_coloring,
        :restrict_edge_coloring, :linking_edges,
    )
    @eval function $f(g::AbstractGraph, args...; kwargs...)
        h = graph(g)
        # a Graph only gets here when no method takes these arguments
        h === g && throw(MethodError($f, (g, args...)))
        return $f(h, args...; kwargs...)
    end
end
