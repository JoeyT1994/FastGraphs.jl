# Remove the elements of the sorted vector `b` from the sorted vector `a`.
function _setdiff_sorted!(a::Vector{Int}, b::Vector{Int})
    k, m = 0, 1
    @inbounds for x in a
        while m <= length(b) && b[m] < x
            m += 1
        end
        (m <= length(b) && b[m] == x) && continue
        a[k += 1] = x
    end
    return resize!(a, k)
end

# Move a breadth-first spanning forest of the edges in `remaining` into its own adjacency lists.
function _peel_forest!(remaining::Vector{Vector{Int}}, visited::Vector{Bool}, queue::Vector{Int})
    n = length(remaining)
    forest = [Int[] for _ in 1:n]
    fill!(visited, false)
    nedges = 0
    @inbounds for s in 1:n
        (visited[s] || isempty(remaining[s])) && continue
        visited[s] = true
        empty!(queue)
        push!(queue, s)
        head = 1
        while head <= length(queue)
            u = queue[head]
            head += 1
            for w in remaining[u]
                if !visited[w]
                    visited[w] = true
                    push!(forest[u], w)
                    push!(forest[w], u)
                    push!(queue, w)
                    nedges += 1
                end
            end
        end
    end
    for u in 1:n
        isempty(forest[u]) && continue
        _setdiff_sorted!(remaining[u], sort!(forest[u]))
    end
    return forest, nedges
end

# Split the edges into forests, greedily: each one spans what is left after the ones before it.
function _forest_cover(adj::Vector{Vector{Int}})
    remaining = map(copy, adj)
    nremaining = sum(length, adj; init = 0) >> 1
    visited, queue = Vector{Bool}(undef, length(adj)), Int[]
    forests = Vector{Vector{Int}}[]
    while nremaining > 0
        forest, nedges = _peel_forest!(remaining, visited, queue)
        nremaining -= nedges
        push!(forests, forest)
    end
    return forests
end

_with_adjacency(g::Graph{V}, adj, nedges) where {V} = Graph{V}(copy(g.names), copy(g.codes), adj, nedges, copy(g.dense))

"""
    spanning_forest(g)

A breadth-first spanning tree of every connected component of `g`, on all of its vertices.
"""
function spanning_forest(g::Graph)
    forest, nedges = _peel_forest!(map(copy, g.adj), Vector{Bool}(undef, nvertices(g)), Int[])
    return _with_adjacency(g, forest, nedges)
end

"""
    spanning_tree(g)

A breadth-first spanning tree of the connected graph `g`.
"""
function spanning_tree(g::Graph)
    is_connected(g) || throw(ArgumentError("the graph is not connected, use `spanning_forest`"))
    return spanning_forest(g)
end

"""
    forest_cover(g)

Forests on the vertices of `g` whose edges partition the edges of `g`. They are collected
greedily, so their number is an upper bound on the arboricity.
"""
function forest_cover(g::Graph)
    return [_with_adjacency(g, forest, sum(length, forest; init = 0) >> 1) for forest in _forest_cover(g.adj)]
end

"""
    default_root(g)

A vertex of largest eccentricity.
"""
function default_root(g::Graph)
    nvertices(g) == 0 && throw(ArgumentError("the graph has no vertices"))
    is_tree(g) && return g.names[_farthest!(fill(-1, nvertices(g)), Int[], g.adj, 1)]
    return g.names[argmax(_eccentricities(g.adj))]
end

"""
    edge_sweep(g; root = default_root)

An ordering of the edges of `g` that visits each one in both directions: every tree of every
forest of [`forest_cover`](@ref) is swept inwards to its root, then back out. `root` maps
a tree to the root to use.
"""
function edge_sweep(g::Graph{V}; root = default_root) where {V}
    names = g.names
    n = nvertices(g)
    sequence = Edge{V}[]
    sizehint!(sequence, 2 * g.nedges)
    order, stack, queue = Int[], Int[], Int[]
    parent, ptr, dist, position = zeros(Int, n), zeros(Int, n), fill(-1, n), zeros(Int, n)
    for forest in _forest_cover(g.adj)
        for s in 1:n
            (parent[s] != 0 || isempty(forest[s])) && continue
            if root === default_root
                r = _farthest!(dist, queue, forest, s)
            else
                tree = _induced(names, forest, copy(_bfs!(dist, queue, forest, s)), position)
                _reset!(dist, queue)
                r = vertex_index(g, root(tree))
            end
            empty!(order)
            _postorder!(order, parent, ptr, stack, forest, r)
            inwards = (length(sequence) + 1):(length(sequence) + length(order) - 1)
            for k in 1:(length(order) - 1)
                u = order[k]
                push!(sequence, Edge{V}(names[u], names[parent[u]]))
            end
            for k in reverse(inwards)
                push!(sequence, reverse(sequence[k]))
            end
        end
        fill!(parent, 0)
    end
    return sequence
end

"""
    steiner_tree(g, terminals)

A small tree in `g` connecting the vertices `terminals`, by the 2-approximation of Kou, Markowsky
and Berman. The result holds only the vertices of the tree.
"""
function steiner_tree(g::Graph{V}, terminals) where {V}
    names, adj = g.names, g.adj
    n = nvertices(g)
    ts = unique!(Int[vertex_index(g, v) for v in terminals])
    nt = length(ts)
    nt <= 1 && return Graph{V}(names[ts])

    # shortest-path trees: parents[v, k] is the step from v towards terminal k
    dists = Matrix{Int}(undef, n, nt)
    parents = zeros(Int, n, nt)
    dist, queue = fill(-1, n), Int[]
    for (k, t) in enumerate(ts)
        _bfs!(dist, queue, adj, t)
        all(u -> dist[u] >= 0, ts) || throw(ArgumentError("the terminals are not connected"))
        for u in queue
            dists[u, k] = dist[u]
            for w in adj[u]
                if dist[w] == dist[u] - 1
                    parents[u, k] = w
                    break
                end
            end
        end
        _reset!(dist, queue)
    end

    # minimum spanning tree of the terminals under shortest-path distance (Prim), expanded into
    # the union `h` of the paths it uses
    h = Dict{Int, Vector{Int}}()
    link(u, w) = (push!(get!(() -> Int[], h, u), w); push!(get!(() -> Int[], h, w), u))
    intree = falses(nt)
    best, from = fill(typemax(Int), nt), zeros(Int, nt)
    best[1] = 0
    for _ in 1:nt
        k = 0
        for l in 1:nt
            (!intree[l] && (k == 0 || best[l] < best[k])) && (k = l)
        end
        intree[k] = true
        if from[k] != 0
            u = ts[k]
            while u != ts[from[k]]
                w = parents[u, from[k]]
                link(u, w)
                u = w
            end
        end
        for l in 1:nt
            if !intree[l] && dists[ts[l], k] < best[l]
                best[l], from[l] = dists[ts[l], k], k
            end
        end
    end

    # a spanning tree of h, less the branches that end on a non-terminal
    tree = Dict{Int, Vector{Int}}(ts[1] => Int[])
    queue = [ts[1]]
    head = 1
    while head <= length(queue)
        u = queue[head]
        head += 1
        for w in h[u]
            haskey(tree, w) && continue
            tree[w] = [u]
            push!(tree[u], w)
            push!(queue, w)
        end
    end
    isterminal = Set(ts)
    for u in reverse(queue)             # children before parents
        if length(tree[u]) == 1 && u ∉ isterminal
            p = only(tree[u])
            filter!(!=(u), tree[p])
            delete!(tree, u)
        end
    end

    kept = sort!(collect(keys(tree)))
    result = Graph{V}(names[kept])
    for u in kept, w in tree[u]
        u < w && add_edge!(result, names[u], names[w])
    end
    return result
end
