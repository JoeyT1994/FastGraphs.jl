"""
    Partition(p)

The partition named `p` of a [`PartitionedGraph`](@ref), as opposed to a vertex named `p`.
`parent` gives back `p`.
"""
struct Partition{P}
    vertex::P
end
Base.parent(qv::Partition) = qv.vertex
Base.:(==)(a::Partition, b::Partition) = a.vertex == b.vertex
Base.isequal(a::Partition, b::Partition) = isequal(a.vertex, b.vertex)
Base.hash(qv::Partition, h::UInt) = hash(qv.vertex, hash(:Partition, h))
Base.show(io::IO, qv::Partition) = (print(io, "Partition("); show(io, qv.vertex); print(io, ")"))

_unquotient(p) = p
_unquotient(qv::Partition) = qv.vertex

"""
    PartitionEdge(p => q)
    PartitionEdge(p, q)

The directed pair of partitions `p` and `q`. `src` and `dst` are [`Partition`](@ref)s and
`parent` is the `Edge` between the partition names.
"""
struct PartitionEdge{P} <: AbstractEdge{P}
    edge::Edge{P}
end
PartitionEdge(s, d) = PartitionEdge(Edge(_unquotient(s), _unquotient(d)))
PartitionEdge(p::Pair) = PartitionEdge(p.first, p.second)
PartitionEdge(e::PartitionEdge) = e
Base.parent(qe::PartitionEdge) = qe.edge
src(qe::PartitionEdge) = Partition(qe.edge.src)
dst(qe::PartitionEdge) = Partition(qe.edge.dst)
Base.reverse(qe::PartitionEdge) = PartitionEdge(reverse(qe.edge))
Base.:(==)(a::PartitionEdge, b::PartitionEdge) = a.edge == b.edge
Base.isequal(a::PartitionEdge, b::PartitionEdge) = isequal(a.edge, b.edge)
Base.hash(qe::PartitionEdge, h::UInt) = hash(qe.edge, hash(:PartitionEdge, h))
Base.show(io::IO, qe::PartitionEdge) = (print(io, "PartitionEdge("); show(io, qe.edge); print(io, ")"))

"""
    PartitionedGraph(g, partitions)

The graph `g` with its vertices split into named partitions. `partitions` maps each partition
name to its vertices (anything `pairs` works on, so a vector of vectors names them `1, 2, …`),
and every vertex of `g` must be in exactly one. The vertices of a partition keep their order.

The graph is not copied, and must not be modified while partitioned.
"""
struct PartitionedGraph{V, P} <: AbstractGraph{V}
    graph::Graph{V}
    quotient::Graph{P}
    partitions::Vector{Vector{V}}       # by position in vertices(quotient)
    partition_of::Vector{Int}           # by position in vertices(graph)
end

function PartitionedGraph(g::Graph{V}, partitions) where {V}
    P = keytype(partitions)
    quotient = Graph{P}()
    groups = Vector{V}[]
    partition_of = zeros(Int, nvertices(g))
    for (p, vs) in pairs(partitions)
        has_vertex(quotient, p) && throw(ArgumentError("repeated partition $(repr(p))"))
        add_vertex!(quotient, p)
        group = collect(V, vs)
        for v in group
            i = vertex_index(g, v)
            partition_of[i] == 0 || throw(ArgumentError("vertex $(repr(v)) is in two partitions"))
            partition_of[i] = length(groups) + 1
        end
        push!(groups, group)
    end
    all(!=(0), partition_of) || throw(ArgumentError("some vertices are in no partition"))
    crossing = Tuple{Int, Int}[]
    for (i, a) in enumerate(g.adj), j in a
        p, q = partition_of[i], partition_of[j]
        p < q && push!(crossing, (p, q))
    end
    names = quotient.names
    add_edges!(quotient, (names[p] => names[q] for (p, q) in unique!(sort!(crossing))))
    return PartitionedGraph{V, P}(g, quotient, groups, partition_of)
end

graph(pg::PartitionedGraph) = pg.graph

"""
    quotient(pg)

The graph of partitions: two are joined when an edge runs between them.
"""
quotient(pg::PartitionedGraph) = pg.quotient

function Base.copy(pg::PartitionedGraph{V, P}) where {V, P}
    return PartitionedGraph{V, P}(copy(pg.graph), copy(pg.quotient), map(copy, pg.partitions), copy(pg.partition_of))
end

function Base.show(io::IO, pg::PartitionedGraph{V, P}) where {V, P}
    return print(io, "PartitionedGraph{", V, ", ", P, "} with ", nvertices(pg.graph), " vertices in ", nvertices(pg.quotient), " partitions")
end

"""
    partition(pg, v)

The partition holding the vertex `v`.
"""
function partition(pg::PartitionedGraph, v)
    return Partition(pg.quotient.names[pg.partition_of[vertex_index(pg.graph, v)]])
end

"""
    partitions(pg)
    partitions(pg, vs)

All the partitions, or the distinct partitions holding the vertices `vs`.
"""
partitions(pg::PartitionedGraph) = map(Partition, pg.quotient.names)
partitions(pg::PartitionedGraph, vs) = unique!([partition(pg, v) for v in vs])

"""
    partition_edge(pg, e)

The pair of partitions the edge `e` runs between.
"""
function partition_edge(pg::PartitionedGraph, e::Union{Edge, Pair})
    u, v = _endpoints(e)
    return PartitionEdge(partition(pg, u), partition(pg, v))
end

"""
    partition_edges(pg)
    partition_edges(pg, es)

The edges of the quotient graph, or the distinct ones that the edges `es` run along.
"""
partition_edges(pg::PartitionedGraph) = [PartitionEdge(e) for e in edges(pg.quotient)]
function partition_edges(pg::PartitionedGraph, es)
    return unique!([qe for qe in (partition_edge(pg, e) for e in es) if qe.edge.src != qe.edge.dst])
end

_members(pg::PartitionedGraph, qv::Partition) = pg.partitions[vertex_index(pg.quotient, qv.vertex)]

"""
    vertices(pg, qv::Partition)

The vertices of a partition, in the order they were given. Do not modify the result.
"""
vertices(pg::PartitionedGraph, qv::Partition) = _members(pg, qv)

subgraph(pg::PartitionedGraph, qv::Partition) = subgraph(pg.graph, _members(pg, qv))

"""
    edges(pg, qe::PartitionEdge)

The edges running from the partition `src(qe)` to the partition `dst(qe)`.
"""
function edges(pg::PartitionedGraph{V}, qe::PartitionEdge) where {V}
    g = pg.graph
    q = vertex_index(pg.quotient, qe.edge.dst)
    es = Edge{V}[]
    for v in _members(pg, src(qe))
        i = vertex_index(g, v)
        for j in g.adj[i]
            pg.partition_of[j] == q && push!(es, Edge{V}(v, g.names[j]))
        end
    end
    return es
end

"""
    linking_edges(g; by = first)

The edges missing from `g` that would join each group of vertices into a chain. Vertices are
grouped by `by(v)`, and within a group consecutive vertices in sorted order are linked. Adding
these to a lattice with gaps makes every row (or column) a line.
"""
function linking_edges(g::Graph{V}; by = first) where {V}
    groups = Dict{Any, Vector{V}}()
    order = Vector{V}[]
    for v in vertices(g)
        push!(get!(() -> (push!(order, V[]); last(order)), groups, by(v)), v)
    end
    es = Edge{V}[]
    for vs in order
        sort!(vs)
        for i in 1:(length(vs) - 1)
            has_edge(g, vs[i], vs[i + 1]) || push!(es, Edge{V}(vs[i], vs[i + 1]))
        end
    end
    return es
end
