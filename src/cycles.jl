# Enumeration of the connected sets of at most `max_edges` edges in which no vertex has degree
# one. Connected edge sets are grown from each root edge, using only later edges, with the
# extension-set method (ESU) so that each set is produced once.
struct LeaflessSearch
    edge_src::Vector{Int}
    edge_dst::Vector{Int}
    edge_neighbors::Vector{Vector{Int}}
    max_edges::Int
    vertex_degree::Vector{Int}
    marked::Vector{Bool}
    current::Vector{Int}
    extensions::Vector{Vector{Int}}     # the candidate edges at each depth of the search
    results::Vector{Vector{Int}}
end

# Add (`step = 1`) or drop (`step = -1`) edge `i`, returning the change in the number of leaves.
@inline function _toggle_edge!(search::LeaflessSearch, i, step)
    change = 0
    @inbounds for v in (search.edge_src[i], search.edge_dst[i])
        before = search.vertex_degree[v]
        after = before + step
        search.vertex_degree[v] = after
        change += (after == 1) - (before == 1)
    end
    return change
end

# Extend the current edge set by each of the first `n` candidates at this depth in turn. A
# candidate, once tried, is not offered to the ones tried after it.
function _extend!(search::LeaflessSearch, n::Int, root::Int, nleaves::Int)
    current, marked = search.current, search.marked
    nleaves == 0 && push!(search.results, copy(current))
    budget = search.max_edges - length(current)
    # each further edge removes at most two leaves
    (budget == 0 || nleaves > 2 * budget) && return search
    extension, child = search.extensions[length(current)], search.extensions[length(current) + 1]
    @inbounds for idx in n:-1:1
        w = extension[idx]
        m = idx - 1
        copyto!(child, 1, extension, 1, m)
        for u in search.edge_neighbors[w]
            if u > root && !marked[u]
                marked[u] = true
                child[m += 1] = u
            end
        end
        push!(current, w)
        _extend!(search, m, root, nleaves + _toggle_edge!(search, w, 1))
        pop!(current)
        _toggle_edge!(search, w, -1)
        for k in idx:m
            marked[child[k]] = false
        end
    end
    return search
end

"""
    generalized_loops(g, max_edges)

Every connected subgraph of `g` with at most `max_edges` edges and no vertex of degree one: the
loops of `g` and the ways of joining them up.
"""
function generalized_loops(g::Graph{V}, max_edges::Integer) where {V}
    nedges = g.nedges
    (nedges == 0 || max_edges < 3) && return Graph{V}[]
    esrc, edst = _edge_codes(g)
    at_vertex = [Int[] for _ in 1:nvertices(g)]
    for i in 1:nedges
        push!(at_vertex[esrc[i]], i)
        push!(at_vertex[edst[i]], i)
    end
    # two edges are neighbours when they share a vertex, which is exactly one vertex
    edge_neighbors = [Int[] for _ in 1:nedges]
    for es in at_vertex, i in es, j in es
        i == j || push!(edge_neighbors[i], j)
    end
    depth = min(Int(max_edges), nedges)
    extensions = [Vector{Int}(undef, nedges) for _ in 1:(depth + 1)]
    search = LeaflessSearch(esrc, edst, edge_neighbors, depth, zeros(Int, nvertices(g)), fill(false, nedges), Int[], extensions, Vector{Int}[])
    extension = first(extensions)
    for root in 1:nedges
        search.marked[root] = true
        n = 0
        for u in edge_neighbors[root]
            if u > root
                search.marked[u] = true
                extension[n += 1] = u
            end
        end
        push!(search.current, root)
        _extend!(search, n, root, _toggle_edge!(search, root, 1))
        pop!(search.current)
        _toggle_edge!(search, root, -1)
        search.marked[root] = false
        for k in 1:n
            search.marked[extension[k]] = false
        end
    end
    names = g.names
    return map(search.results) do set
        Graph{V}(V[], [Edge{V}(names[esrc[i]], names[edst[i]]) for i in set])
    end
end

function _extend_cycles!(cycles, names, adj, path, onpath, max_length)
    s, u = first(path), last(path)
    @inbounds for w in adj[u]
        w < s && continue
        if w == s
            # each cycle is found in both directions, keep the one that leaves s for the smaller neighbour
            (length(path) >= 3 && path[2] < u) && push!(cycles, names[path])
        elseif !onpath[w] && length(path) < max_length
            push!(path, w)
            onpath[w] = true
            _extend_cycles!(cycles, names, adj, path, onpath, max_length)
            pop!(path)
            onpath[w] = false
        end
    end
    return cycles
end

"""
    cycles(g, max_length)

The simple cycles of `g` with at most `max_length` vertices, each once, as vectors of vertices.
"""
function cycles(g::Graph{V}, max_length::Integer) where {V}
    cycles = Vector{V}[]
    max_length < 3 && return cycles
    onpath = fill(false, nvertices(g))
    path = Int[]
    for s in 1:nvertices(g)
        push!(path, s)
        onpath[s] = true
        _extend_cycles!(cycles, g.names, g.adj, path, onpath, Int(max_length))
        pop!(path)
        onpath[s] = false
    end
    return cycles
end

"""
    cycle_edges(cycle)

The closed walk of edges around a cycle given as a vector of vertices.
"""
function cycle_edges(cycle::AbstractVector)
    n = length(cycle)
    return [Edge(cycle[i], cycle[mod1(i + 1, n)]) for i in 1:n]
end
