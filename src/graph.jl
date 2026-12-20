"""
    AbstractGraph{V}

Supertype of graphs with vertices of type `V`. A subtype that wraps a [`Graph`](@ref) only
has to define [`graph`](@ref) to get every query in this package.
"""
abstract type AbstractGraph{V} end

abstract type AbstractEdge{V} end

"""
    Edge(src, dst)
    Edge(src => dst)

A directed pair of vertex names. `Edge(a => b) != Edge(b => a)`, although an
undirected graph holds both or neither.
"""
struct Edge{V} <: AbstractEdge{V}
    src::V
    dst::V
end
Edge(s, d) = Edge{promote_type(typeof(s), typeof(d))}(s, d)
Edge(p::Pair) = Edge(p.first, p.second)
Edge{V}(p::Pair) where {V} = Edge{V}(p.first, p.second)
Edge(e::Edge) = e
Edge{V}(e::Edge) where {V} = Edge{V}(e.src, e.dst)
Base.convert(::Type{Edge{V}}, e::Edge) where {V} = Edge{V}(e)
Base.convert(::Type{Edge{V}}, e::Edge{V}) where {V} = e

src(e::Edge) = e.src
dst(e::Edge) = e.dst
vertextype(::Edge{V}) where {V} = V
Base.reverse(e::Edge{V}) where {V} = Edge{V}(e.dst, e.src)
Base.Pair(e::Edge) = e.src => e.dst
Base.:(==)(a::Edge, b::Edge) = a.src == b.src && a.dst == b.dst
Base.isequal(a::Edge, b::Edge) = isequal(a.src, b.src) && isequal(a.dst, b.dst)
Base.hash(e::Edge, h::UInt) = hash(e.dst, hash(e.src, hash(:Edge, h)))
Base.show(io::IO, e::Edge) = (show(io, e.src); print(io, " => "); show(io, e.dst))

@inline _endpoints(e::Edge) = (e.src, e.dst)
@inline _endpoints(e::Pair) = (e.first, e.second)

# Names that are integers, or tuples of integers, and sit closely enough together are also
# looked up through an array over their bounding box, which is several times quicker than the
# dictionary. The dictionary is always kept as well: it serves every other kind of name, graphs
# whose names are too spread out, and lookups by a value that is only `isequal` to a name.
mutable struct DenseTable
    active::Bool
    countdown::Int          # vertex additions left before the next attempt to build the table
    lo::Vector{Int}         # lower corner of the box
    dims::Vector{Int}       # its size
    table::Vector{Int}      # code of the name at each point of the box, 0 where there is none
end
DenseTable() = DenseTable(false, 16, Int[], Int[], Int[])
Base.copy(d::DenseTable) = DenseTable(d.active, d.countdown, copy(d.lo), copy(d.dims), copy(d.table))

const DenseName = Union{Int, Tuple{Int, Vararg{Int}}}
@inline _coordinates(v::Int) = (v,)
@inline _coordinates(v::Tuple) = v

# Where the name with coordinates `v` sits in the table, 0 if it is outside the box. Only for an
# active table, whose box has the dimension of the names.
@inline function _dense_slot(d::DenseTable, v::NTuple{N, Int}) where {N}
    lo, dims = d.lo, d.dims
    slot, stride = 0, 1
    @inbounds for k in 1:N
        x = v[k] - lo[k]
        (x % UInt) < (dims[k] % UInt) || return 0
        slot += x * stride
        stride *= dims[k]
    end
    return slot + 1
end

"""
    Graph{V}()
    Graph(vertices)
    Graph(vertices, edges)
    Graph(n::Integer)

An undirected simple graph whose vertices are named by values of type `V`. `edges` holds
`Edge`s or `Pair`s. `Graph(n)` has the vertices `1:n`.

Vertices keep their insertion order, except that [`remove_vertex!`](@ref) moves the last vertex
into the gap it leaves.
"""
mutable struct Graph{V} <: AbstractGraph{V}
    const names::Vector{V}              # code => name
    const codes::Dict{V, Int}           # name => code
    const adj::Vector{Vector{Int}}      # sorted neighbour codes of each code
    nedges::Int
    const dense::DenseTable             # name => code again, as an array, when the names allow
end

function Graph{V}(names::Vector{V}, codes::Dict{V, Int}, adj::Vector{Vector{Int}}, nedges::Int) where {V}
    return _rebuild_dense!(Graph{V}(names, codes, adj, nedges, DenseTable()))
end
Graph{V}() where {V} = Graph{V}(V[], Dict{V, Int}(), Vector{Int}[], 0)
function Graph{V}(vs) where {V}
    g = Graph{V}()
    for v in vs
        add_vertex!(g, v)
    end
    return _rebuild_dense!(g)
end
function Graph(vs)
    names = vs isa AbstractArray ? vs : collect(vs)
    return Graph{eltype(names)}(names)
end
Graph(n::Integer) = Graph{Int}(Base.OneTo(Int(n)))
Graph(g::Graph) = copy(g)
Graph(vs, es) = add_edges!(Graph(vs), es)
Graph{V}(vs, es) where {V} = add_edges!(Graph{V}(vs), es)

# Wrap ready-made names and sorted adjacency lists.
function _from_adjacency(names::Vector{V}, adj::Vector{Vector{Int}}) where {V}
    codes = Dict{V, Int}()
    sizehint!(codes, length(names))
    for (i, v) in enumerate(names)
        codes[v] = i
    end
    length(codes) == length(names) || throw(ArgumentError("vertex names must be unique"))
    return Graph{V}(names, codes, adj, sum(length, adj; init = 0) >> 1)
end

"""
    graph(g)

The [`Graph`](@ref) underlying `g`. Define this for a subtype of [`AbstractGraph`](@ref)
and the queries of this package work on it.
"""
graph(g::Graph) = g

function Base.copy(g::Graph{V}) where {V}
    return Graph{V}(copy(g.names), copy(g.codes), map(copy, g.adj), g.nedges, copy(g.dense))
end

function Base.:(==)(g::Graph, h::Graph)
    (nvertices(g) == nvertices(h) && g.nedges == h.nedges) || return false
    perm = Vector{Int}(undef, nvertices(g))       # code in g => code in h
    for (i, v) in enumerate(g.names)
        j = _code(h, v)
        j == 0 && return false
        perm[i] = j
    end
    for (i, a) in enumerate(g.adj)
        b = h.adj[perm[i]]
        length(a) == length(b) || return false
        all(j -> insorted(perm[j], b), a) || return false
    end
    return true
end

function Base.show(io::IO, g::Graph{V}) where {V}
    return print(io, "Graph{", V, "} with ", nvertices(g), " vertices and ", g.nedges, " edges")
end

vertextype(::AbstractGraph{V}) where {V} = V
vertextype(::Type{<:AbstractGraph{V}}) where {V} = V
edgetype(::AbstractGraph{V}) where {V} = Edge{V}
edgetype(::Type{<:AbstractGraph{V}}) where {V} = Edge{V}

nvertices(g::Graph) = length(g.names)
nedges(g::Graph) = g.nedges

#
# Names and codes
#

@inline _code(g::Graph, v) = get(g.codes, v, 0)
@inline function _code(g::Graph{V}, v::V) where {V <: DenseName}
    d = g.dense
    d.active || return get(g.codes, v, 0)
    slot = _dense_slot(d, _coordinates(v))
    return slot == 0 ? 0 : @inbounds d.table[slot]
end

# Build the table afresh if the names qualify: a box of at most eight points per vertex.
function _rebuild_dense!(g::Graph{V}) where {V}
    d = g.dense
    names = g.names
    n = length(names)
    d.active = false
    d.countdown = max(16, n >> 1)
    (n > 0 && isconcretetype(V) && V <: DenseName) || return g
    lo = collect(_coordinates(first(names)))
    hi = copy(lo)
    for v in names, (k, x) in enumerate(_coordinates(v))
        lo[k] = min(lo[k], x)
        hi[k] = max(hi[k], x)
    end
    volume = prod(Float64(hi[k]) - Float64(lo[k]) + 1 for k in eachindex(lo))
    volume <= 8 * n + 64 || return g
    copy!(d.lo, lo)
    copy!(d.dims, hi .- lo .+ 1)
    fill!(resize!(d.table, Int(volume)), 0)
    d.active = true
    for (i, v) in enumerate(names)
        d.table[_dense_slot(d, _coordinates(v))] = i
    end
    return g
end

# Record that `name` now has code `i` (0: it has left the graph), if the table is in use.
@inline _dense_set!(g::Graph, name, i::Int) = nothing
@inline function _dense_set!(g::Graph{V}, name::V, i::Int) where {V <: DenseName}
    d = g.dense
    d.active || return nothing
    slot = _dense_slot(d, _coordinates(name))
    slot == 0 || @inbounds d.table[slot] = i
    return nothing
end

# The newest vertex lies outside the box. Stretch the box to hold it, doubling the box along
# each direction of growth so that a graph built one vertex at a time is rebuilt only
# O(log n) times. If the stretched box would be too sparse, switch the table off instead.
@noinline function _grow_dense!(g::Graph, x::NTuple{N, Int}) where {N}
    d = g.dense
    n = length(g.names)
    lo = collect(d.lo)
    hi = d.lo .+ d.dims .- 1
    volume = 1.0
    for k in 1:N
        if x[k] < lo[k]
            extent = Float64(hi[k]) - Float64(x[k]) + 1
            lo[k] = extent <= 8 * n + 64 ? x[k] - (hi[k] - x[k] + 1) : x[k]
            lo[k] > x[k] && (lo[k] = x[k])    # overflow
        elseif x[k] > hi[k]
            extent = Float64(x[k]) - Float64(lo[k]) + 1
            hi[k] = extent <= 8 * n + 64 ? x[k] + (x[k] - lo[k] + 1) : x[k]
            hi[k] < x[k] && (hi[k] = x[k])    # overflow
        end
        volume *= Float64(hi[k]) - Float64(lo[k]) + 1
    end
    if volume > 8 * n + 64
        d.active = false
        d.countdown = max(16, n >> 1)
        return nothing
    end
    copy!(d.lo, lo)
    copy!(d.dims, hi .- lo .+ 1)
    fill!(resize!(d.table, Int(volume)), 0)
    for (i, v) in enumerate(g.names)
        d.table[_dense_slot(d, _coordinates(v))] = i
    end
    return nothing
end

# Record the new vertex `name` with code `i`. One outside the box stretches it, or switches the
# table off if the names have become too sparse; it is then rebuilt once enough vertices have
# been added for that to cost little per vertex.
@inline _dense_add!(g::Graph, name, i::Int) = nothing
@inline function _dense_add!(g::Graph{V}, name::V, i::Int) where {V <: DenseName}
    d = g.dense
    if d.active
        slot = _dense_slot(d, _coordinates(name))
        if slot == 0
            _grow_dense!(g, _coordinates(name))
        else
            @inbounds d.table[slot] = i
        end
    elseif (d.countdown -= 1) <= 0
        _rebuild_dense!(g)
    end
    return nothing
end
@noinline _missing_vertex(v) = throw(ArgumentError("vertex $(repr(v)) is not in the graph"))

"""
    vertex_index(g, v)

The position of vertex `v` in `vertices(g)`, so that `vertices(g)[vertex_index(g, v)] == v`.
Positions are stable until a vertex is removed.
"""
@inline function vertex_index(g::Graph, v)
    i = _code(g, v)
    i == 0 && _missing_vertex(v)
    return i
end

@inline has_vertex(g::Graph, v) = _code(g, v) != 0

"""
    vertices(g)

The vertices of `g`, as a read-only vector backed by the graph. `v in vertices(g)` is a hash
lookup. `collect` it before modifying the graph in a loop over it.
"""
vertices(g::Graph) = VertexList(g)

struct VertexList{V} <: AbstractVector{V}
    graph::Graph{V}
end
Base.size(vs::VertexList) = (length(vs.graph.names),)
Base.IndexStyle(::Type{<:VertexList}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(vs::VertexList, i::Int) = vs.graph.names[i]
Base.in(v, vs::VertexList) = has_vertex(vs.graph, v)
Base.collect(vs::VertexList) = copy(vs.graph.names)

#
# Edges
#

"""
    edges(g)

Iterate the edges of `g`, each once, as `Edge`s pointing from the earlier vertex to the
later one. `e in edges(g)` ignores the direction of `e`.
"""
edges(g::Graph) = EdgeIter(g)

struct EdgeIter{V}
    graph::Graph{V}
end
Base.length(es::EdgeIter) = es.graph.nedges
Base.eltype(::Type{EdgeIter{V}}) where {V} = Edge{V}
Base.in(e::Union{Edge, Pair}, es::EdgeIter) = has_edge(es.graph, e)
function Base.iterate(es::EdgeIter{V}, (i, k) = (1, 1)) where {V}
    names, adj = es.graph.names, es.graph.adj
    @inbounds while i <= length(adj)
        a = adj[i]
        while k <= length(a)
            j = a[k]
            j > i && return Edge{V}(names[i], names[j]), (i, k + 1)
            k += 1
        end
        i += 1
        k = 1
    end
    return nothing
end

"""
    directed_edges(g)

Every edge of `g` in both directions.
"""
function directed_edges(g::Graph{V}) where {V}
    names = g.names
    es = Vector{Edge{V}}(undef, 2 * g.nedges)
    k = 0
    @inbounds for (i, a) in enumerate(g.adj), j in a
        es[k += 1] = Edge{V}(names[i], names[j])
    end
    return es
end

# The edges of `g` as two vectors of codes, in the order of `edges(g)`.
function _edge_codes(g::Graph)
    esrc, edst = Vector{Int}(undef, g.nedges), Vector{Int}(undef, g.nedges)
    k = 0
    @inbounds for (i, a) in enumerate(g.adj), j in a
        if j > i
            k += 1
            esrc[k], edst[k] = i, j
        end
    end
    return esrc, edst
end

@inline function _has_edge(adj, i, j)
    @inbounds a, b = adj[i], adj[j]
    length(a) <= length(b) || ((a, i, j) = (b, j, i))
    # short lists are quicker to scan than to bisect
    length(a) <= 16 || return insorted(j, a)
    for x in a
        x == j && return true
    end
    return false
end

@inline function has_edge(g::Graph, u, v)
    i, j = _code(g, u), _code(g, v)
    (i == 0 || j == 0) && return false
    return _has_edge(g.adj, i, j)
end
@inline has_edge(g::Graph, e::Union{Edge, Pair}) = has_edge(g, _endpoints(e)...)

"""
    neighbors(g, v)

The neighbours of `v`, as a view into the graph. Do not hold on to it across a modification of
the graph.
"""
# the adjacency lists only hold valid positions, so the view need not check them
@inline neighbors(g::Graph, v) = SubArray(g.names, (g.adj[vertex_index(g, v)],))

"""
    neighbor_indices(g, i)

The positions in `vertices(g)` of the neighbours of the `i`th vertex, sorted. This skips the
lookup by name, for loops that already work with positions:

```julia
i = vertex_index(g, v)
for j in neighbor_indices(g, i)
    w = vertices(g)[j]
end
```

The result is the graph's own storage: do not modify it.
"""
Base.@propagate_inbounds neighbor_indices(g::Graph, i::Integer) = g.adj[i]

@inline degree(g::Graph, v) = length(g.adj[vertex_index(g, v)])

is_leaf(g::Graph, v) = degree(g, v) == 1

"""
    leaves(g)

The vertices of `g` with exactly one neighbour.
"""
leaves(g::Graph) = g.names[findall(a -> length(a) == 1, g.adj)]

"""
    incident_edges(g, v; dir = :out)

The edges at `v`, pointing away from it (`:out`), into it (`:in`), or both.
"""
function incident_edges(g::Graph{V}, v; dir = :out) where {V}
    dir in (:out, :in, :both) || throw(ArgumentError("dir = $dir not supported"))
    names = g.names
    i = vertex_index(g, v)
    a = g.adj[i]
    es = Edge{V}[]
    sizehint!(es, dir === :both ? 2 * length(a) : length(a))
    if dir !== :in
        for j in a
            push!(es, Edge{V}(names[i], names[j]))
        end
    end
    if dir !== :out
        for j in a
            push!(es, Edge{V}(names[j], names[i]))
        end
    end
    return es
end

"""
    boundary_edges(g, vs; dir = :out)

The edges with exactly one end in `vs`, pointing out of `vs` (`:out`) or into it (`:in`).
"""
function boundary_edges(g::Graph{V}, vs; dir = :out) where {V}
    dir in (:out, :in) || throw(ArgumentError("dir = $dir not supported"))
    names = g.names
    inside = unique!(Int[vertex_index(g, v) for v in vs])
    isin = length(inside) <= 16 ? inside : Set(inside)
    es = Edge{V}[]
    for i in inside, j in g.adj[i]
        j in isin && continue
        push!(es, dir === :out ? Edge{V}(names[i], names[j]) : Edge{V}(names[j], names[i]))
    end
    return es
end

#
# Modification
#

function _insert_sorted!(a::Vector{Int}, j::Int)
    k = searchsortedfirst(a, j)
    (k <= length(a) && @inbounds(a[k]) == j) && return false
    insert!(a, k, j)
    return true
end

function _delete_sorted!(a::Vector{Int}, j::Int)
    k = searchsortedfirst(a, j)
    (k <= length(a) && @inbounds(a[k]) == j) || return false
    deleteat!(a, k)
    return true
end

"""
    add_vertex!(g, v)

Add the vertex `v` to `g`, if it is not already there.
"""
function add_vertex!(g::Graph{V}, v) where {V}
    _code(g, v) == 0 || return g
    name = convert(V, v)
    push!(g.names, name)
    push!(g.adj, Int[])
    g.codes[name] = length(g.names)
    _dense_add!(g, name, length(g.names))
    return g
end

function add_vertices!(g::Graph, vs)
    for v in vs
        add_vertex!(g, v)
    end
    return g
end

# The code of `v`, which is added if missing.
@inline function _code!(g::Graph, v)
    i = _code(g, v)
    i == 0 || return i
    add_vertex!(g, v)
    return length(g.names)
end

"""
    add_edge!(g, u, v)
    add_edge!(g, u => v)

Add the edge between `u` and `v`, along with either vertex if it is missing.
"""
function add_edge!(g::Graph, u, v)
    i, j = _code!(g, u), _code!(g, v)
    i == j && throw(ArgumentError("self-loops are not supported: $(repr(u))"))
    if _insert_sorted!(g.adj[i], j)
        _insert_sorted!(g.adj[j], i)
        g.nedges += 1
    end
    return g
end
add_edge!(g::Graph, e::Union{Edge, Pair}) = add_edge!(g, _endpoints(e)...)

"""
    add_edges!(g, es)

Add many edges at once. Each touched adjacency list is sorted a single time, so this is the
way to build a graph with high-degree vertices.
"""
function add_edges!(g::Graph, es)
    adj = g.adj
    touched = Int[]
    for e in es
        u, v = _endpoints(e)
        i, j = _code!(g, u), _code!(g, v)
        i == j && throw(ArgumentError("self-loops are not supported: $(repr(u))"))
        push!(adj[i], j)
        push!(adj[j], i)
        push!(touched, i, j)
    end
    npushed = length(touched)
    unique!(sort!(touched))
    for i in touched
        a = adj[i]
        n0 = length(a)
        unique!(sort!(a))
        npushed -= n0 - length(a)
    end
    g.nedges += npushed >> 1
    return g
end

function remove_edge!(g::Graph, u, v)
    i, j = _code(g, u), _code(g, v)
    (i == 0 || j == 0) && return g
    if _delete_sorted!(g.adj[i], j)
        _delete_sorted!(g.adj[j], i)
        g.nedges -= 1
    end
    return g
end
remove_edge!(g::Graph, e::Union{Edge, Pair}) = remove_edge!(g, _endpoints(e)...)

function remove_edges!(g::Graph, es)
    for e in es
        remove_edge!(g, e)
    end
    return g
end

"""
    remove_vertex!(g, v)

Remove `v` and its edges. The last vertex of `g` takes the place of `v` in `vertices(g)`.
"""
function remove_vertex!(g::Graph, v)
    names, adj = g.names, g.adj
    i = vertex_index(g, v)
    for j in adj[i]
        _delete_sorted!(adj[j], i)
    end
    g.nedges -= length(adj[i])
    n = length(names)
    _dense_set!(g, names[i], 0)
    if i != n
        # relabel the last vertex n as i: n is the largest code, so it ends every list it is in
        for j in adj[n]
            pop!(adj[j])
            _insert_sorted!(adj[j], i)
        end
        adj[i] = adj[n]
        names[i] = names[n]
        g.codes[names[i]] = i
        _dense_set!(g, names[i], i)
    end
    pop!(names)
    pop!(adj)
    delete!(g.codes, v)
    return g
end

function remove_vertices!(g::Graph, vs)
    for v in vs
        remove_vertex!(g, v)
    end
    return g
end

"""
    merge_vertices!(g, vs; merged_vertex = first(vs))

Contract the vertices `vs` into the single vertex `merged_vertex`.
"""
function merge_vertices!(g::Graph, vs; merged_vertex = first(vs))
    add_vertex!(g, merged_vertex)
    for v in vs
        v == merged_vertex && continue
        for w in collect(neighbors(g, v))
            w == merged_vertex || add_edge!(g, merged_vertex, w)
        end
        remove_vertex!(g, v)
    end
    return g
end

# Non-mutating counterparts
add_vertex(g::Graph, v) = add_vertex!(copy(g), v)
add_vertices(g::Graph, vs) = add_vertices!(copy(g), vs)
remove_vertex(g::Graph, v) = remove_vertex!(copy(g), v)
remove_vertices(g::Graph, vs) = remove_vertices!(copy(g), vs)
add_edge(g::Graph, args...) = add_edge!(copy(g), args...)
add_edges(g::Graph, es) = add_edges!(copy(g), es)
remove_edge(g::Graph, args...) = remove_edge!(copy(g), args...)
remove_edges(g::Graph, es) = remove_edges!(copy(g), es)
merge_vertices(g::Graph, vs; kwargs...) = merge_vertices!(copy(g), vs; kwargs...)

"""
    rename_vertices(f, g)

The graph `g` with each vertex `v` renamed to `f(v)`. `f` must not map two vertices to the
same name.
"""
function rename_vertices(f, g::Graph)
    return _from_adjacency(map(f, g.names), map(copy, g.adj))
end

# The subgraph on the codes `kept`, in that order. `position` is a zeroed work vector.
function _induced(names::Vector{V}, adj, kept::Vector{Int}, position::Vector{Int}) where {V}
    @inbounds for (k, i) in enumerate(kept)
        position[i] = k
    end
    newadj = Vector{Vector{Int}}(undef, length(kept))
    nedges = 0
    @inbounds for (k, i) in enumerate(kept)
        a = Int[]
        for j in adj[i]
            p = position[j]
            p == 0 || push!(a, p)
        end
        nedges += length(a)
        newadj[k] = sort!(a)
    end
    newnames = names[kept]
    codes = Dict{V, Int}()
    sizehint!(codes, length(kept))
    @inbounds for (k, i) in enumerate(kept)
        codes[newnames[k]] = k
        position[i] = 0
    end
    return Graph{V}(newnames, codes, newadj, nedges >> 1)
end

"""
    subgraph(g, vs)

The subgraph of `g` induced by the vertices `vs`, which keep the order they are given in.
"""
function subgraph(g::Graph, vs)
    kept = unique!(Int[vertex_index(g, v) for v in vs])
    return _induced(g.names, g.adj, kept, zeros(Int, nvertices(g)))
end

"""
    edge_subgraph(g, es)

The graph made of the edges `es` and the vertices they touch.
"""
function edge_subgraph(g::Graph{V}, es) where {V}
    h = Graph{V}()
    for e in es
        has_edge(g, e) || throw(ArgumentError("edge $e is not in the graph"))
        add_edge!(h, e)
    end
    return h
end

"""
    ordered_edge(g, u, v)
    ordered_edge(g, e)

The edge between `u` and `v` pointing the way `edges(g)` gives it: from the earlier vertex of
`g` to the later one. This does not rely on the vertex names being comparable.
"""
function ordered_edge(g::Graph{V}, u, v) where {V}
    return vertex_index(g, u) < vertex_index(g, v) ? Edge{V}(u, v) : Edge{V}(v, u)
end
ordered_edge(g::Graph, e::Union{Edge, Pair}) = ordered_edge(g, _endpoints(e)...)

"""
    collect_vertices(g, vs)

The vertices named by `vs` as a vector, checked to be distinct vertices of `g`. `vs` is one
vertex, a collection of vertices, an edge, or a vector of edges. A tuple that is itself a vertex
name counts as one vertex, and on a graph with vertex type `Any` only a vector is a collection.
"""
function collect_vertices(g::Graph{V}, vs) where {V}
    single = V === Any ? !(vs isa AbstractVector) : vs isa V
    result = V[]
    for v in (single ? (vs,) : vs)
        v isa V || throw(ArgumentError("vertex $(repr(v)) does not match the graph's vertex type $V"))
        has_vertex(g, v) || _missing_vertex(v)
        push!(result, v)
    end
    allunique(result) || throw(ArgumentError("repeated vertex in $(repr(vs))"))
    return result
end
collect_vertices(g::Graph, e::Edge) = collect_vertices(g, [e.src, e.dst])
collect_vertices(g::Graph, es::AbstractVector{<:Edge}) = reduce(vcat, (collect_vertices(g, e) for e in es); init = vertextype(g)[])
