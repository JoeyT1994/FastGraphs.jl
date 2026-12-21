"""
    FastSimpleGraphs

Undirected simple graphs with arbitrarily named vertices, and the algorithms tensor network
codes need on them. No dependencies.

A [`Graph`](@ref) stores its vertex names once, in a vector, and does all of its work on
sorted integer adjacency lists. Names are only touched at the boundary of each call.
"""
module FastSimpleGraphs

export AbstractGraph, AbstractEdge, Graph, Edge, graph,
    # queries
    vertices, edges, directed_edges, nvertices, nedges, src, dst, vertextype, edgetype,
    has_vertex, has_edge, neighbors, degree, incident_edges, boundary_edges, leaves, is_leaf,
    vertex_index, neighbor_indices, ordered_edge, collect_vertices,
    # construction and modification
    add_vertex!, add_vertices!, remove_vertex!, remove_vertices!, add_edge!, add_edges!,
    remove_edge!, remove_edges!, merge_vertices!,
    add_vertex, add_vertices, remove_vertex, remove_vertices, add_edge, add_edges, remove_edge,
    remove_edges, merge_vertices, rename_vertices, subgraph, edge_subgraph,
    # traversal and distances
    is_connected, connected_components, is_tree, is_chain, is_ring, eccentricity,
    eccentricities, center, radius, diameter, periphery, shortest_path, postorder_vertices,
    postorder_edges,
    # trees and forests
    spanning_tree, spanning_forest, forest_cover, edge_sweep, default_root, steiner_tree,
    # loops
    generalized_loops, cycles, cycle_edges,
    # colouring
    edge_coloring, restrict_edge_coloring,
    # lattices
    grid, chain, ring, comb_tree, hexagonal_lattice, triangular_lattice,
    heavy_hexagonal_lattice, lieb_lattice, kagome_lattice, penrose_tiling, interaction_graph,
    # partitions
    PartitionedGraph, Partition, PartitionEdge, quotient, partition, partitions, partition_edge, partition_edges,
    linking_edges,
    # planar embeddings
    PlanarEmbedding, planar_embedding, positions, faces, outer_face, face_vertices,
    face_of_dart, vertex_polygon

include("graph.jl")
include("traversal.jl")
include("trees.jl")
include("cycles.jl")
include("edge_coloring.jl")
include("lattices.jl")
include("partitionedgraph.jl")
include("forwarding.jl")
include("planar.jl")

end
