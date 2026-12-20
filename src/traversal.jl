# Breadth-first search from `s`. `dist` must hold -1 for every vertex on entry; the vertices
# reached are left in `queue` in order of distance, so `_reset!` can undo the search cheaply.
function _bfs!(dist::Vector{Int}, queue::Vector{Int}, adj, s::Int)
    empty!(queue)
    push!(queue, s)
    dist[s] = 0
    head = 1
    @inbounds while head <= length(queue)
        u = queue[head]
        head += 1
        d = dist[u] + 1
        for w in adj[u]
            if dist[w] < 0
                dist[w] = d
                push!(queue, w)
            end
        end
    end
    return queue
end

function _reset!(dist::Vector{Int}, queue::Vector{Int})
    @inbounds for u in queue
        dist[u] = -1
    end
    return dist
end

# A vertex as far from `s` as possible. In a tree it has the largest eccentricity.
function _farthest!(dist, queue, adj, s)
    u = last(_bfs!(dist, queue, adj, s))
    _reset!(dist, queue)
    return u
end

# Label each vertex with the number of its connected component.
function _component_labels(adj)
    n = length(adj)
    label = zeros(Int, n)
    queue = Int[]
    ncomponents = 0
    @inbounds for s in 1:n
        label[s] == 0 || continue
        ncomponents += 1
        label[s] = ncomponents
        empty!(queue)
        push!(queue, s)
        head = 1
        while head <= length(queue)
            u = queue[head]
            head += 1
            for w in adj[u]
                if label[w] == 0
                    label[w] = ncomponents
                    push!(queue, w)
                end
            end
        end
    end
    return label, ncomponents
end

"""
    connected_components(g)

The vertices of each connected component of `g`.
"""
function connected_components(g::Graph{V}) where {V}
    label, ncomponents = _component_labels(g.adj)
    components = [V[] for _ in 1:ncomponents]
    for (i, c) in enumerate(label)
        push!(components[c], g.names[i])
    end
    return components
end

function is_connected(g::Graph)
    n = nvertices(g)
    (n == 0 || g.nedges < n - 1) && return false
    return length(_bfs!(fill(-1, n), Int[], g.adj, 1)) == n
end

is_tree(g::Graph) = g.nedges == nvertices(g) - 1 && is_connected(g)

# Eccentricity of every vertex, `typemax(Int)` on a disconnected graph.
function _eccentricities(adj)
    n = length(adj)
    ecc = Vector{Int}(undef, n)
    dist, queue = fill(-1, n), Int[]
    for s in 1:n
        _bfs!(dist, queue, adj, s)
        ecc[s] = length(queue) == n ? dist[last(queue)] : typemax(Int)
        _reset!(dist, queue)
    end
    return ecc
end

"""
    eccentricity(g, v)

The largest distance from `v` to any vertex, `typemax(Int)` if some vertex cannot be reached.
"""
function eccentricity(g::Graph, v)
    dist, queue = fill(-1, nvertices(g)), Int[]
    _bfs!(dist, queue, g.adj, vertex_index(g, v))
    return length(queue) == nvertices(g) ? dist[last(queue)] : typemax(Int)
end

"""
    eccentricities(g)

The eccentricity of each vertex, in the order of `vertices(g)`.
"""
eccentricities(g::Graph) = _eccentricities(g.adj)

radius(g::Graph) = minimum(_eccentricities(g.adj))
diameter(g::Graph) = maximum(_eccentricities(g.adj))

function periphery(g::Graph)
    ecc = _eccentricities(g.adj)
    return g.names[findall(==(maximum(ecc; init = 0)), ecc)]
end

"""
    center(g)

The vertices of smallest eccentricity. Linear time on a tree.
"""
function center(g::Graph)
    is_tree(g) && return g.names[_tree_center(g.adj)]
    ecc = _eccentricities(g.adj)
    return g.names[findall(==(minimum(ecc; init = typemax(Int))), ecc)]
end

# The middle one or two vertices of a longest path.
function _tree_center(adj)
    n = length(adj)
    dist, queue = fill(-1, n), Int[]
    u = _farthest!(dist, queue, adj, 1)
    v = last(_bfs!(dist, queue, adj, u))
    d = dist[v]
    # walk back from v towards u, to the vertices at distance d ÷ 2 and (d + 1) ÷ 2 from u
    mid = Int[]
    w = v
    @inbounds while true
        (dist[w] == (d + 1) >> 1 || dist[w] == d >> 1) && push!(mid, w)
        dist[w] == d >> 1 && break
        dw = dist[w]
        for x in adj[w]
            if dist[x] == dw - 1
                w = x
                break
            end
        end
    end
    return sort!(mid)
end

"""
    shortest_path(g, s, t)

A shortest path from `s` to `t` as a vector of edges, empty if `s == t` or there is none.
"""
function shortest_path(g::Graph{V}, s, t) where {V}
    names, adj = g.names, g.adj
    i, j = vertex_index(g, s), vertex_index(g, t)
    path = Edge{V}[]
    i == j && return path
    # search from t, so that the parents lead from s to t
    parent = zeros(Int, length(adj))
    parent[j] = j
    queue = [j]
    head = 1
    found = false
    @inbounds while head <= length(queue) && !found
        u = queue[head]
        head += 1
        for w in adj[u]
            if parent[w] == 0
                parent[w] = u
                if w == i
                    found = true
                    break
                end
                push!(queue, w)
            end
        end
    end
    found || return path
    u = i
    while u != j
        p = parent[u]
        push!(path, Edge{V}(names[u], names[p]))
        u = p
    end
    return path
end

# Depth-first search from `root`, appending the vertices reached to `order` as they finish.
# `parent` (zero where unvisited) is filled in, and `ptr` and `stack` are returned zeroed/empty.
function _postorder!(order, parent, ptr, stack, adj, root)
    parent[root] = root
    push!(stack, root)
    @inbounds while !isempty(stack)
        u = stack[end]
        a = adj[u]
        k = ptr[u] + 1
        descended = false
        while k <= length(a)
            w = a[k]
            if parent[w] == 0
                parent[w] = u
                ptr[u] = k
                push!(stack, w)
                descended = true
                break
            end
            k += 1
        end
        if !descended
            pop!(stack)
            ptr[u] = 0
            push!(order, u)
        end
    end
    return order
end

function _postorder(g::Graph, root)
    n = nvertices(g)
    order, parent = Int[], zeros(Int, n)
    _postorder!(order, parent, zeros(Int, n), Int[], g.adj, vertex_index(g, root))
    return order, parent
end

"""
    postorder_vertices(g, root)

The vertices reachable from `root` in depth-first post-order: children before parents, `root`
last.
"""
postorder_vertices(g::Graph, root) = g.names[first(_postorder(g, root))]

"""
    postorder_edges(g, root)

The edges of the depth-first tree from `root` in post-order, each pointing towards `root`.
"""
function postorder_edges(g::Graph{V}, root) where {V}
    order, parent = _postorder(g, root)
    names = g.names
    return Edge{V}[Edge{V}(names[order[k]], names[parent[order[k]]]) for k in 1:(length(order) - 1)]
end

"""
    is_chain(g)

Whether `g` is a path: connected, with two ends and every other vertex of degree two. A single
vertex counts.
"""
is_chain(g::Graph) = is_tree(g) && all(a -> length(a) <= 2, g.adj)

"""
    is_ring(g)

Whether `g` is a single cycle.
"""
is_ring(g::Graph) = g.nedges == nvertices(g) && all(a -> length(a) == 2, g.adj) && is_connected(g)
